#!/usr/bin/env python3
"""H16 inputs: Geuvadis eval/fit split, fit-set baseline TPM, GTEx v8 LCL QTL table, panel regions.

    python3 -I h16_prep.py <samples_1243.tsv> <panel_ids.txt> <align_dir> <gencode.gtf> <egenes.gz> <sgenes.gz> <out>

eval = 80 Geuvadis individuals in the 1000G 30x panel (seed 16); fit = the other Geuvadis individuals, used only
for the baseline TPM (mean PULSAR TPM of the full-depth pulsar-analyses run). QTLs: GTEx v8 Cells - EBV-transformed
lymphocytes eGenes / sGenes at q <= 0.05, gene ids mapped to GENCODE v46 by unversioned id. eQTL effect = GTEx
log2_aFC (capped +-log2 100 estimates dropped). sQTL: the GTEx intron must be an intron of some but not all
GENCODE v46 transcripts of the gene (GTEx intron a:b = last upstream-exon base : first downstream-exon base); target = first transcript containing it; |delta psi| per alt allele drawn
(80 % U(0.05, 0.2), 20 % U(0.2, 0.5); docs/RESEARCH.md), sign of the GTEx slope (GTEx gives normalised slopes).
"""
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

SEED, N_EVAL, AFC_CAP = 16, 80, 6.6


def gtf_models(path):
    """gene base id -> versioned id; gene -> {tx: sorted exons}."""
    base, exons = {}, defaultdict(lambda: defaultdict(list))
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 8)
            if len(f) < 9 or f[2] != "exon":
                continue
            g = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
            t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
            base[g.split(".")[0]] = g
            exons[g][t].append((f[0], int(f[3]), int(f[4])))
    return base, exons


def introns(ex):
    ex = sorted(ex, key=lambda e: e[1])
    return {(a[2] + 1, b[1] - 1) for a, b in zip(ex, ex[1:])}  # 1-based inclusive


def eqtls(path, base):
    e = pd.read_csv(path, sep="\t")
    e = e[(e.qval <= 0.05) & (e.log2_aFC.abs() < AFC_CAP)].copy()
    e["gene"] = e.gene_id.str.split(".").str[0].map(base)
    sign_agree = float((np.sign(e.slope) == np.sign(e.log2_aFC)).mean())
    e = e.dropna(subset=["gene"])
    return pd.DataFrame({"kind": "eqtl", "gene_id": e.gene, "variant_id": e.variant_id.str.replace("_b38", ""),
                         "effect": e.log2_aFC.round(4), "tx_id": "."}), sign_agree


def sqtls(path, base, models, rng):
    s = pd.read_csv(path, sep="\t")
    s = s[s.qval <= 0.05]
    rows, conv = [], {False: 0, True: 0}
    for _, r in s.iterrows():
        chrom, a, b, _, g = r.phenotype_id.split(":")
        gene = base.get(g.split(".")[0])
        if gene is None:
            continue
        txs = models[gene]
        iv = (int(a) + 1, int(b) - 1)  # GTEx/leafcutter: last upstream-exon base, first downstream-exon base
        has = [t for t in sorted(txs) if iv in introns(txs[t])]
        conv[bool(has)] += 1
        if has and len(has) < len(txs):
            d = rng.uniform(0.05, 0.2) if rng.random() < 0.8 else rng.uniform(0.2, 0.5)
            rows.append(("sqtl", gene, r.variant_id.replace("_b38", ""), round(float(np.sign(r.slope) * d), 4),
                         has[0]))
    out = pd.DataFrame(rows, columns=["kind", "gene_id", "variant_id", "effect", "tx_id"])
    return out.drop_duplicates("gene_id"), conv, int(len(s))


def main(a):
    samples, panel, align, gtf, egenes, sgenes, out = a
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    st = pd.read_csv(samples, sep="\t")
    st = st[st.cohort == "Geuvadis"].copy()
    st["ind"] = st.sample_id.str.split("_").str[1]
    ids = set(Path(panel).read_text().split())
    st = st[st.ind.isin(ids)].drop_duplicates("ind").sort_values("ind").reset_index(drop=True)
    order = rng.permutation(len(st))
    ev, fit = st.iloc[np.sort(order[:N_EVAL])], st.iloc[order[N_EVAL:]]
    ev.to_csv(out / "eval.tsv", sep="\t", index=False)
    fit.to_csv(out / "fit.tsv", sep="\t", index=False)
    tpm = None
    for s in fit.sample_id:
        t = pd.read_csv(Path(align) / f"{s}.genes.tsv", sep="\t", usecols=["gene_id", "tpm"]).set_index("gene_id").tpm
        tpm = t if tpm is None else tpm.add(t, fill_value=0)
    (tpm / len(fit)).round(4).to_csv(out / "tpm_fit.tsv", sep="\t", header=["TPM"], index_label="gene_id")
    base, models = gtf_models(gtf)
    eq, agree = eqtls(egenes, base)
    sq, conv, n_sg = sqtls(sgenes, base, models, rng)
    qtl = pd.concat([eq, sq], ignore_index=True)
    qtl.to_csv(out / "qtl.tsv", sep="\t", index=False)
    reg = []
    for g in models.values():
        for ex in g.values():
            reg += ex
    reg = pd.DataFrame(reg, columns=["chrom", "start", "end"])
    pos = qtl.variant_id.str.split("_", expand=True)
    reg = pd.concat([reg, pd.DataFrame({"chrom": pos[0], "start": pos[1].astype(int), "end": pos[1].astype(int)})])
    reg = reg[reg.chrom.isin([f"chr{c}" for c in range(1, 23)])].sort_values(["chrom", "start"])
    merged = []
    for c, d in reg.groupby("chrom", sort=True):
        cs, ce = None, None
        for s0, e0 in zip(d.start, d.end):
            if cs is not None and s0 <= ce + 1:
                ce = max(ce, e0)
            else:
                if cs is not None:
                    merged.append((c, cs, ce))
                cs, ce = s0, e0
        merged.append((c, cs, ce))
    pd.DataFrame(merged).to_csv(out / "regions.tsv", sep="\t", header=False, index=False)
    Path(out / "eval_ids.txt").write_text("\n".join(ev.ind) + "\n")
    info = {"eval": len(ev), "fit": len(fit), "eqtl": len(eq), "eqtl_slope_sign_agrees_with_afc": agree,
            "sgenes_q05": n_sg, "sqtl": len(sq), "sqtl_intron_in_gencode": {str(k): v for k, v in conv.items()},
            "regions": len(merged), "region_bp": int(sum(e - s + 1 for _, s, e in merged)),
            "pops_eval": ev["pop"].value_counts().to_dict()}
    (out / "prep.json").write_text(json.dumps(info, indent=1))
    print(json.dumps(info))


if __name__ == "__main__":
    main(sys.argv[1:])
