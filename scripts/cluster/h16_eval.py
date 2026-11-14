#!/usr/bin/env python3
"""H16 metrics (experiments/HYPOTHESES.md gates 2-6): sim-G / sim-S vs real Geuvadis for the same 80 individuals.

    python3 -I h16_eval.py <geno dir> <gencode.gtf> <pulsar bin> <out.json>

Layout (h16_run.sh): prep/{eval_ids.txt,qtl.tsv}; real/, aln_G/, aln_S/ hold <ind>.{genes,fraser}.tsv;
ase_{real,G}/<ind>.{het,ad}.tsv; sim_G/out/cohort/truth_qtl.tsv gives the panel genotypes at the QTL lead variants.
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
import h14_jcal as jc  # noqa: E402

ARMS = {"real": "real", "G": "aln_G", "S": "aln_S"}
GRID = np.round(np.arange(-6.6, 6.6001, 0.02), 2)


def exon_genes(gtf):
    """chrom -> (starts, ends, gene) of exons, sorted by start."""
    rows = defaultdict(list)
    with open(gtf) as fh:
        for line in fh:
            f = line.split("\t", 8)
            if len(f) == 9 and f[2] == "exon":
                rows[f[0]].append((int(f[3]), int(f[4]), f[8].split('gene_id "', 1)[1].split('"', 1)[0]))
    out = {}
    for c, r in rows.items():
        r.sort()
        out[c] = (np.array([x[0] for x in r]), np.array([x[1] for x in r]), np.array([x[2] for x in r]))
    return out


def snv_gene(ex, chrom, pos):
    """The single gene whose exon holds `pos` (None if none or ambiguous); exons <= 200 kb back are scanned."""
    if chrom not in ex:
        return None
    s, e, g = ex[chrom]
    hi = np.searchsorted(s, pos, side="right")
    lo = np.searchsorted(s, pos - 200_000)
    genes = set(g[lo:hi][e[lo:hi] >= pos])
    return genes.pop() if len(genes) == 1 else None


def allele_counts(d, ind):
    """Per het SNV: chrom, pos, h1, h2 (phased read counts), ref, alt."""
    het = pd.read_csv(d / f"{ind}.het.tsv", sep="\t", header=None, names=["chrom", "pos", "ref", "alt", "gt"])
    ad = pd.read_csv(d / f"{ind}.ad.tsv", sep="\t", header=None, names=["chrom", "pos", "r", "alts", "ad"])
    het = het[het["gt"].isin(["0|1", "1|0"])]
    x = het.merge(ad, on=["chrom", "pos"], how="left")
    n_ref, n_alt = [], []
    for alt, alts, a in zip(x.alt, x.alts.fillna(""), x.ad.fillna("0")):
        c = [int(v) for v in str(a).split(",") if v.isdigit()]
        al = str(alts).split(",")
        n_ref.append(c[0] if c else 0)
        n_alt.append(c[al.index(alt) + 1] if alt in al and al.index(alt) + 1 < len(c) else 0)
    x["nref"], x["nalt"] = n_ref, n_alt
    h1_alt = x["gt"].str[0] == "1"
    x["h1"] = np.where(h1_alt, x.nalt, x.nref)
    x["h2"] = np.where(h1_alt, x.nref, x.nalt)
    return x[["chrom", "pos", "h1", "h2", "nref", "nalt"]]


def ase_metrics(g, inds, ex, qtl):
    snv = {a: {i: allele_counts(g / f"ase_{a}", i) for i in inds} for a in ("real", "G")}
    het10 = {a: np.array([int(((v.nref + v.nalt) >= 10).sum()) for v in snv[a].values()]) for a in snv}
    ratio = {a: np.concatenate([(v.nref / (v.nref + v.nalt))[(v.nref + v.nalt) >= 20].to_numpy()
                                for v in snv[a].values()]) for a in snv}
    gene_lr = {}
    for a in snv:
        rows = []
        for i, v in snv[a].items():
            v = v.assign(gene=[snv_gene(ex, c, p) for c, p in zip(v.chrom, v.pos)]).dropna(subset=["gene"])
            s = v.groupby("gene")[["h1", "h2"]].sum()
            s = s[(s.h1 + s.h2) >= 20]
            rows.append(pd.DataFrame({"ind": i, "gene": s.index, "lr": np.log((s.h1 + 0.5) / (s.h2 + 0.5))}))
        gene_lr[a] = pd.concat(rows).set_index(["ind", "gene"]).lr
    both = pd.concat([gene_lr["real"], gene_lr["G"]], axis=1, join="inner", keys=["real", "G"])
    eq = qtl[qtl.kind == "eqtl"].drop_duplicates("gene_id").set_index("gene_id")
    het_at_lead = {(i, gn) for gn, r in eq.iterrows() for i in inds if r[i] in ("0|1", "1|0")}
    sel = both[[k in het_at_lead for k in both.index]]
    rho = float(stats.spearmanr(sel.real, sel.G)[0]) if len(sel) > 2 else float("nan")
    rng = np.random.default_rng(16)
    real = gene_lr["real"]
    null = []
    for _ in range(200):
        perm = dict(zip(inds, rng.permutation(inds)))
        pr = real.rename(index=perm, level="ind")
        j = pd.concat([pr, gene_lr["G"]], axis=1, join="inner", keys=["real", "G"])
        j = j[[k in het_at_lead for k in j.index]]
        null.append(stats.spearmanr(j.real, j.G)[0])
    r_all = float(stats.spearmanr(both.real, both.G)[0])
    return {
        "het_expressed_snvs": {a: {"median": float(np.median(v)), "mean": float(v.mean())} for a, v in het10.items()},
        "het_ratio_sim_over_real_median": float(np.median(het10["G"] / np.maximum(het10["real"], 1))),
        "het_spearman_across_individuals": float(stats.spearmanr(het10["G"], het10["real"])[0]),
        "ref_ratio": {a: {"sites": int(len(v)), "median": float(np.median(v)), "mean": float(v.mean())}
                      for a, v in ratio.items()},
        "ref_ratio_ks": float(stats.ks_2samp(ratio["G"], ratio["real"]).statistic),
        "ase_pairs_all": int(len(both)), "ase_spearman_all": r_all,
        "ase_pairs_het_lead_eqtl": int(len(sel)), "ase_spearman_het_lead_eqtl": rho,
        "ase_null_p99": float(np.nanpercentile(null, 99)), "ase_null_median": float(np.nanmedian(null)),
    }


def counts(g, arm, inds):
    m = {i: pd.read_csv(g / ARMS[arm] / f"{i}.genes.tsv", sep="\t", usecols=["gene_id", "raw_fragments"])
         .set_index("gene_id").raw_fragments for i in inds}
    return pd.DataFrame(m).fillna(0)


def size_factors(c):
    keep = (c > 0).all(axis=1)
    lg = np.log(c[keep])
    return np.exp((lg.sub(lg.mean(axis=1), axis=0)).median())


def fit_afc(y, h):
    """Grid least squares of y = mu + log((2^(b a1) + 2^(b a2)) / 2) over b (log2 aFC)."""
    a1, a2 = h[:, 0], h[:, 1]
    f = np.log((np.exp2(np.outer(GRID, a1)) + np.exp2(np.outer(GRID, a2))) / 2)
    r = y[None, :] - f
    sse = ((r - r.mean(axis=1, keepdims=True)) ** 2).sum(axis=1)
    return float(GRID[np.argmin(sse)])


def eqtl_metrics(g, inds, qtl, cnt):
    eq = qtl[qtl.kind == "eqtl"].drop_duplicates("gene_id")
    norm = {a: cnt[a] / size_factors(cnt[a]) for a in cnt}
    est = defaultdict(dict)
    for _, r in eq.iterrows():
        gt = np.array([[int(x) for x in r[i].split("|")] for i in inds])
        dose = gt.sum(axis=1)
        if r.gene_id not in cnt["real"].index or (dose > 0).sum() < 5 or (dose == 0).sum() < 5:
            continue
        if cnt["real"].loc[r.gene_id].mean() < 10:
            continue
        est["gtex"][r.gene_id] = r.effect
        for a in cnt:
            if r.gene_id in norm[a].index:
                est[a][r.gene_id] = fit_afc(np.log(norm[a].loc[r.gene_id].to_numpy() + 0.5), gt)
    e = pd.DataFrame(est).dropna()
    sp = lambda x, y: float(stats.spearmanr(e[x], e[y])[0])  # noqa: E731
    return {"egenes_tested": int(len(e)), "spearman_G_real": sp("G", "real"), "spearman_S_real": sp("S", "real"),
            "spearman_gtex_real": sp("gtex", "real"), "spearman_gtex_G": sp("gtex", "G"),
            "spearman_gtex_S": sp("gtex", "S"), "median_abs": {k: float(e[k].abs().median()) for k in e}}


def per_sample(n, inds):
    n = pd.Series(n).reindex(inds, fill_value=0)
    return {"mean": float(n.mean()), "median": float(n.median()), "p90": float(n.quantile(0.9)),
            "max": int(n.max()), "zero_frac": float((n == 0).mean()), "total": int(n.sum())}


def in_spans(junctions, ex, genes):
    """Per junction: inside the exon span of one of `genes`."""
    spans = defaultdict(list)
    for c, (s, e, gn) in ex.items():
        for gid in genes:
            m = gn == gid
            if m.any():
                spans[c].append((s[m].min(), e[m].max()))
    return np.array([any(lo <= a and b <= hi for lo, hi in spans.get(c, []))
                     for c, a, b in zip(junctions.chrom, junctions.a, junctions.b)], bool)


def outlier_metrics(g, inds, qtl, pulsar, work, ex):
    eqg = set(qtl[qtl.kind == "eqtl"].gene_id)
    sqg = set(qtl[qtl.kind == "sqtl"].gene_id)
    ex = {c: v for c, v in ex.items() if c.startswith("chr")}
    res = {}
    for a, d in ARMS.items():
        out = work / f"outrider_{a}.tsv"
        args = [f"{i}={g / d / f'{i}.genes.tsv'}" for i in inds]
        subprocess.run([pulsar, "outrider", "-o", str(out), *args], check=True)
        o = pd.read_csv(out, sep="\t")
        paths = [g / d / f"{i}.fraser.tsv" for i in inds]
        cells, junctions, _ = jc.cohort_cells(paths, threads=8)
        call = cells[jc.call_mask(cells, jc.CHOSEN)]
        in_sq = in_spans(junctions, ex, sqg)
        res[a] = {"outrider": per_sample(o["sample"].value_counts().to_dict(), inds),
                  "outrider_share_in_egenes": float(o.gene_id.isin(eqg).mean()) if len(o) else 0.0,
                  "junction": per_sample(pd.Series([inds[s] for s in call.si]).value_counts().to_dict(), inds),
                  "junction_calls": int(len(call)),
                  "junction_share_in_sgenes": float(in_sq[call.jid.to_numpy()].mean()) if len(call) else 0.0,
                  "junctions_tested": int(len(junctions)), "junction_tested_share_in_sgenes": float(in_sq.mean())}
    return res


def main(a):
    g, gtf, pulsar, out = Path(a[0]), a[1], a[2], Path(a[3])
    inds = (g / "prep/eval_ids.txt").read_text().split()
    qtl = pd.read_csv(g / "sim_G/out/cohort/truth_qtl.tsv", sep="\t")
    qtl = qtl.rename(columns={f"CTRL_{k + 1:02d}": i for k, i in enumerate(inds)})
    ex = exon_genes(gtf)
    res = {"ase": ase_metrics(g, inds, ex, qtl)}
    cnt = {arm: counts(g, arm, inds) for arm in ARMS}
    res["depth_assigned_fragments_median"] = {k: float(v.sum().median()) for k, v in cnt.items()}
    res["eqtl"] = eqtl_metrics(g, inds, qtl, cnt)
    res["outliers"] = outlier_metrics(g, inds, qtl, pulsar, out.parent, ex)
    out.write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main(sys.argv[1:])
