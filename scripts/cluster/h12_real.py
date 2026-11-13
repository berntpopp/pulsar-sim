#!/usr/bin/env python3
"""H12 real-data check: expression-outlier callers on real cohorts, and overlap with rare variants.

    python3 -I h12_real.py <out_dir> <pulsar bin> <template genes.tsv> <gtf> \
        --gtex <holdout_counts.tsv.gz> --geuvadis <align dir> [--rare <dir with rare.chrN.tsv>]

GTEx: raw counts (unversioned ids) -> genes tables for `pulsar outrider` (template gives names/chrom).
Geuvadis: PULSAR `GEUV_<id>_<run>.genes.tsv` used as is. Both cohorts also go through the h7c_events.py
caller. Rare variants (`rare.chrN.tsv`: chrom pos ref alt AF carriers, 1000G high coverage; reused
read-only from the junction-threshold run) are classed as splice (within 2 bp outside an exon, any
GENCODE transcript) or frameshift (indel in CDS, length change not a multiple of 3). Stop-gain SNVs are
not classed (no codon translation here). Prints JSON; writes <out_dir>/<cohort>.{pulsar,loo}.calls.tsv.
"""
import json
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
import h7c_events as H  # noqa: E402


def arg(flag):
    return sys.argv[sys.argv.index(flag) + 1] if flag in sys.argv else None


def per_sample(calls, samples):
    n = pd.Series([s for s, _ in calls]).value_counts().reindex(samples, fill_value=0)
    return dict(calls=int(n.sum()), samples=len(samples), median=float(n.median()), mean=float(n.mean()),
                zero_frac=float((n == 0).mean()), p90=float(n.quantile(0.9)), max=int(n.max()))


def run_pulsar(binary, tables, out):
    args = [f"{s}={p}" for s, p in tables.items()]
    subprocess.run([binary, "outrider", "-o", str(out), *args], check=True)
    d = H.tsv(out)
    return {(r.sample, r.gene_id): r.padj_fdr for r in d.itertuples()}, d


def gtex_tables(counts, template, work):
    t = H.tsv(template)
    t.index = t.gene_id.str.split(".").str[0]
    t = t[~t.index.duplicated()]
    counts = counts.loc[counts.index.intersection(t.index)]
    work.mkdir(parents=True, exist_ok=True)
    tables = {}
    for s in counts.columns:
        g = t.loc[counts.index, ["gene_name", "chrom", "strand"]].assign(
            raw_fragments=counts[s].astype(int), tpm=0.0, ase_padj_fdr=1.0)
        g.index.name = "gene_id"
        g.reset_index().to_csv(work / f"{s}.genes.tsv", sep="\t", index=False)
        tables[s] = work / f"{s}.genes.tsv"
    return counts, tables


def gtf_features(gtf, chroms):
    """Per chrom: splice-site windows (2 bp outside each exon, internal boundaries) and CDS intervals,
    each tagged with the gene id (unversioned)."""
    exons, cds = defaultdict(list), defaultdict(list)
    with open(gtf) as fh:
        for line in fh:
            f = line.split("\t", 8)
            if len(f) < 9 or f[0] not in chroms or f[2] not in ("exon", "CDS"):
                continue
            gid = f[8].split('gene_id "', 1)[1].split('"', 1)[0].split(".")[0]
            tid = f[8].split('transcript_id "', 1)[1].split('"', 1)[0]
            (exons if f[2] == "exon" else cds)[f[0]].append((int(f[3]), int(f[4]), gid, tid))
    splice = defaultdict(list)
    by_tx = defaultdict(list)
    for c, rows in exons.items():
        for s, e, g, t in rows:
            by_tx[(c, t, g)].append((s, e))
    for (c, _, g), ex in by_tx.items():
        ex.sort()
        for (s1, e1), (s2, _) in zip(ex, ex[1:]):
            splice[c] += [(e1 + 1, e1 + 2, g), (s2 - 2, s2 - 1, g)]
    return splice, cds


def overlaps(rows, pos, end):
    return {g for s, e, g, *_ in rows if s <= end and e >= pos}


def rare_lof(rare_dir, gtf):
    """{(1000G sample, gene)} with a rare splice or frameshift variant, and the chromosomes covered."""
    files = sorted(Path(rare_dir).glob("rare.chr*.tsv"))
    chroms = {f.name.split(".")[1] for f in files}
    splice, cds = gtf_features(gtf, chroms)
    hits = set()
    for f in files:
        c = f.name.split(".")[1]
        sp = sorted(splice[c])
        cd = sorted(cds[c])
        sp_starts = np.array([r[0] for r in sp])
        cd_starts = np.array([r[0] for r in cd])
        for line in open(f):
            chrom, pos, ref, alt, _, carriers = line.rstrip("\n").split("\t")[:6]
            pos = int(pos)
            end = pos + len(ref) - 1
            lo = np.searchsorted(sp_starts, pos - 10)
            genes = overlaps(sp[max(0, lo - 50):lo + 50], pos, end)
            if len(ref) != len(alt) and abs(len(ref) - len(alt)) % 3:
                lo = np.searchsorted(cd_starts, end)
                genes |= {g for s, e, g, _ in cd[max(0, lo - 2000):lo] if s <= end and e >= pos}
            for g in genes:
                hits |= {(s, g) for s in carriers.split(",") if s}
    return hits, chroms


def enrichment(calls, tested, chrom_of, lof, chroms, sample_id):
    keep = [(s, g) for s, g in tested if chrom_of.get(g) in chroms]
    is_call = np.array([k in calls for k in keep])
    has_lof = np.array([(sample_id(s), g.split(".")[0]) in lof for s, g in keep])
    a, b = int((is_call & has_lof).sum()), int((is_call & ~has_lof).sum())
    c, d = int((~is_call & has_lof).sum()), int((~is_call & ~has_lof).sum())
    odds, p = stats.fisher_exact([[a, b], [c, d]], alternative="greater")
    return dict(chroms=sorted(chroms), calls_with_lof=a, calls=a + b, background_lof=c, background=c + d,
                odds_ratio=float(odds), fisher_p_greater=float(p))


def cohort(name, counts, tables, binary, out, extra=None):
    samples = list(counts.columns)
    loo, _ = H.expr_calls(counts, samples)
    pul, d = run_pulsar(binary, tables, out / f"{name}.pulsar.calls.tsv")
    pd.DataFrame(sorted(loo), columns=["sample", "gene_id"]).to_csv(out / f"{name}.loo.calls.tsv", sep="\t", index=False)
    res = dict(genes=int((counts.median(axis=1) >= 10).sum()), loo=per_sample(loo, samples),
               pulsar=per_sample(pul, samples), overlap=len(set(loo) & set(pul)),
               top=d.sort_values("p_value").head(10)[["sample", "gene_id", "log2_fc", "p_value", "padj_fdr"]]
               .to_dict("records"))
    if extra:
        res |= extra(loo, pul, counts)
    return res


def main():
    out, binary, template, gtf = Path(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4]
    out.mkdir(parents=True, exist_ok=True)
    res = {}
    if arg("--gtex"):
        counts = pd.read_csv(arg("--gtex"), sep="\t", index_col=0)
        counts, tables = gtex_tables(counts, template, out / "gtex_tables")
        res["gtex_lcl_holdout"] = cohort("gtex_lcl_holdout", counts, tables, binary, out)
    if arg("--geuvadis"):
        files = sorted(Path(arg("--geuvadis")).glob("GEUV_*.genes.tsv"))
        files = [f for f in files if not f.name.endswith(".vcf.genes.tsv")]
        tables = {f.name.split(".")[0]: f for f in files}
        cols = {}
        for s, f in tables.items():
            g = H.tsv(f).drop_duplicates("gene_id").set_index("gene_id").raw_fragments
            cols[s] = g
        counts = pd.DataFrame(cols).fillna(0).astype(int)  # gene missing in a table = 0 fragments
        chrom_of = H.tsv(files[0]).set_index("gene_id").chrom.to_dict()

        def lof_check(loo, pul, c):
            if not arg("--rare"):
                return {}
            lof, chroms = rare_lof(arg("--rare"), gtf)
            tested = [(s, g) for g in c.index[c.median(axis=1) >= 10] for s in c.columns]
            sid = lambda s: s.split("_")[1]  # noqa: E731  GEUV_HG00096_ERR188040 -> HG00096
            return dict(rare_lof_pairs=len(lof),
                        lof_enrichment_loo=enrichment(set(loo), tested, chrom_of, lof, chroms, sid),
                        lof_enrichment_pulsar=enrichment(set(pul), tested, chrom_of, lof, chroms, sid))

        res["geuvadis"] = cohort("geuvadis", counts, tables, binary, out, lof_check)
    print(json.dumps(res, indent=1, default=float))


if __name__ == "__main__":
    main()
