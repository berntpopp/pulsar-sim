#!/usr/bin/env python3
"""H21 inputs: fit-set split, winner's-curse QTL table, QC annotation.

    python3 -I h21_prep.py <geno dir> <gencode.v46.gtf> <GTEx LCL egenes.txt.gz> <out dir>

fit = 80 of the 371 H16 fit-set Geuvadis individuals (prep/fit.tsv), seed 21; the 80 H16 eval individuals stay held
out. qtl_wc.tsv = H16 prep/qtl.tsv plus, for eQTLs, z = slope / slope_se and z_threshold = Phi^-1(1 - p/2) of the
GTEx gene-level pval_nominal_threshold (columns 6-7 read by `eqtl_winners_curse`; sQTL rows get '.').
QC annotation (h21_qc.py): merged exons, gene spans and nuclear rRNA / rRNA_pseudogene exons per chromosome, and
bias.bed = first / last 20 % of the spliced Ensembl_canonical transcript of the 1,000 highest fit-set TPM
protein-coding genes with a 1.5-10 kb canonical transcript (chrM excluded).
"""
import json
import re
import sys
from collections import defaultdict
from pathlib import Path
from statistics import NormalDist

import numpy as np
import pandas as pd

SEED, N_FIT, N_BIAS, SEG = 21, 80, 1000, 0.2


def attr(a, key):
    m = re.search(key + r' "([^"]+)"', a)
    return m.group(1) if m else None


def read_gtf(path):
    exons, genes, rrna, canon = defaultdict(list), defaultdict(list), defaultdict(list), defaultdict(list)
    ptype = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or line.startswith("#"):
                continue
            c, s, e, a = f[0], int(f[3]) - 1, int(f[4]), f[8]
            if f[2] == "gene":
                genes[c].append((s, e))
                ptype[attr(a, "gene_id")] = attr(a, "gene_type")
            elif f[2] == "exon":
                exons[c].append((s, e))
                if attr(a, "gene_type") in ("rRNA", "rRNA_pseudogene") and c != "chrM":
                    rrna[c].append((s, e))
                if 'tag "Ensembl_canonical"' in a:
                    canon[attr(a, "gene_id")].append((c, s, e, f[6]))
    return exons, genes, rrna, canon, ptype


def merged(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def write_intervals(d, path):
    with open(path, "w") as fh:
        for c in sorted(d):
            for s, e in merged(d[c]):
                fh.write(f"{c}\t{s}\t{e}\n")


def segments(ex, strand):
    """Genomic pieces of the 5' and 3' SEG share of a spliced transcript (exons: (chrom, s, e))."""
    ex = sorted(ex, key=lambda x: x[1], reverse=(strand == "-"))
    length = sum(e - s for _, s, e in ex)
    k = int(length * SEG)
    pos, five, three = 0, [], []
    for c, s, e in ex:  # walk 5' -> 3' in transcript coordinates
        for lo, hi, out in ((0, k, five), (length - k, length, three)):
            a, b = max(lo, pos), min(hi, pos + e - s)
            if a < b:
                off_a, off_b = a - pos, b - pos
                out.append((c, s + off_a, s + off_b) if strand == "+" else (c, e - off_b, e - off_a))
        pos += e - s
    return length, five, three


def main(a):
    g, gtf, egenes, out = Path(a[0]), a[1], a[2], Path(a[3])
    out.mkdir(parents=True, exist_ok=True)
    fit = pd.read_csv(g / "prep/fit.tsv", sep="\t")
    fit = fit.iloc[np.sort(np.random.default_rng(SEED).permutation(len(fit))[:N_FIT])]
    fit.to_csv(out / "fit.tsv", sep="\t", index=False)
    (out / "fit_ids.txt").write_text("\n".join(fit.ind) + "\n")
    e = pd.read_csv(egenes, sep="\t")
    e["base"] = e.gene_id.str.split(".").str[0]
    e["z"] = (e.slope / e.slope_se).round(4)
    e["z_threshold"] = [round(NormalDist().inv_cdf(1 - p / 2), 4) for p in e.pval_nominal_threshold]
    q = pd.read_csv(g / "prep/qtl.tsv", sep="\t")
    q["base"] = q.gene_id.str.split(".").str[0]
    q = q.merge(e[["base", "z", "z_threshold"]], on="base", how="left")
    q.loc[q.kind != "eqtl", ["z", "z_threshold"]] = np.nan
    q = q.drop(columns="base").astype({"z": object, "z_threshold": object}).fillna(".")
    q.to_csv(out / "qtl_wc.tsv", sep="\t", index=False)
    exons, genes, rrna, canon, ptype = read_gtf(gtf)
    write_intervals(exons, out / "exons.tsv")
    write_intervals(genes, out / "genes.tsv")
    write_intervals(rrna, out / "rrna.tsv")
    tpm = pd.read_csv(g / "prep/tpm_fit.tsv", sep="\t").set_index("gene_id").TPM
    rows, picked = [], 0
    for gid in tpm.sort_values(ascending=False).index:
        ex = canon.get(gid)
        if ptype.get(gid) != "protein_coding" or not ex or ex[0][0] == "chrM":
            continue
        length, five, three = segments([(c, s, e) for c, s, e, _ in ex], ex[0][3])
        if not 1500 <= length <= 10000:
            continue
        rows += [(c, s, e, f"{gid}|5") for c, s, e in five] + [(c, s, e, f"{gid}|3") for c, s, e in three]
        picked += 1
        if picked == N_BIAS:
            break
    pd.DataFrame(rows).to_csv(out / "bias.bed", sep="\t", header=False, index=False)
    eq = q[q.kind == "eqtl"]
    info = {"fit": len(fit), "eqtl": len(eq), "eqtl_with_z": int((eq.z != ".").sum()),
            "bias_genes": picked, "rrna_intervals": sum(len(merged(v)) for v in rrna.values())}
    (out / "prep.json").write_text(json.dumps(info, indent=1))
    print(json.dumps(info))


if __name__ == "__main__":
    main(sys.argv[1:])
