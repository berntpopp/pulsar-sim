#!/usr/bin/env python3
"""Realism of simulated cohort counts against held-out real counts (H12).

    python3 -I scripts/validate_expression.py <real counts.tsv.gz|gct.gz> <sim truth_counts.tsv> [--cols a,b,..]

Both matrices: genes x samples, raw counts. Gene ids are compared without version. Real columns may be
restricted with --cols (comma list, or @file with one id per line). Prints one JSON object with KS and
W1 per metric (W1 on the metric's own scale):
  cv2_bin*      log10 CV^2 of normalised counts per gene, per mean bin (mean-variance relationship)
  dispersion    log10 intercept-only moment dispersion (var - mean) / mean^2, genes with mean >= 10
  zero_bin*     per-gene zero fraction, per mean bin
  sample_corr   off-diagonal Pearson r of gene-centred log(1 + normalised) counts, genes with mean >= 10
  pca           variance share of PC1..10 of the same matrix (L1 distance, max |diff|)
"""
import gzip
import json
import sys

import numpy as np
import pandas as pd
from scipy import stats

BINS = [(0.1, 1), (1, 10), (10, 100), (100, 1000), (1000, np.inf)]


def read(path):
    if path.endswith(".gct.gz"):
        with gzip.open(path, "rt") as fh:
            fh.readline(), fh.readline()
            df = pd.read_csv(fh, sep="\t").drop(columns=["id", "Description"], errors="ignore").set_index("Name")
    else:
        df = pd.read_csv(path, sep="\t", index_col=0)
    df.index = df.index.str.split(".").str[0]
    return df[~df.index.duplicated()]


def norm(k):
    pos = k[(k > 0).all(axis=1)]
    lg = np.log(pos)
    sf = np.exp(np.median(lg - lg.mean(axis=1, keepdims=True), axis=0))
    return k / sf


def features(k):
    n = norm(k)
    m, v = n.mean(axis=1), n.var(axis=1, ddof=1)
    f = {}
    for lo, hi in BINS:
        s = (m >= lo) & (m < hi) & (v > 0)
        f[f"cv2_bin{lo:g}"] = np.log10(v[s] / m[s] ** 2)
        f[f"zero_bin{lo:g}"] = (k[(m >= lo) & (m < hi)] == 0).mean(axis=1)
    hi = m >= 10
    f["dispersion"] = np.log10(np.maximum((v[hi] - m[hi]) / m[hi] ** 2, 1e-6))
    y = np.log1p(n[hi])
    c = np.corrcoef((y - y.mean(axis=1, keepdims=True)).T)  # gene-centred: baseline means would give r ~ 0.95
    f["sample_corr"] = c[np.triu_indices_from(c, 1)]
    s = np.linalg.svd(y - y.mean(axis=1, keepdims=True), compute_uv=False) ** 2
    f["pca"] = s[:10] / s.sum()
    return f


def compare(fa, fb):
    out = {}
    for key in fa:
        a, b = fa[key], fb[key]
        if key == "pca":
            out[key] = dict(l1=float(np.abs(a - b).sum()), max_abs=float(np.abs(a - b).max()),
                            sim=[round(float(x), 4) for x in a], real=[round(float(x), 4) for x in b])
        elif len(a) and len(b):
            out[key] = dict(ks=float(stats.ks_2samp(a, b).statistic), w1=float(stats.wasserstein_distance(a, b)),
                            median_sim=float(np.median(a)), median_real=float(np.median(b)), n_sim=len(a), n_real=len(b))
    return out


def main():
    real, sim = read(sys.argv[1]), read(sys.argv[2])
    if "--cols" in sys.argv:
        spec = sys.argv[sys.argv.index("--cols") + 1]
        cols = open(spec[1:]).read().split() if spec.startswith("@") else spec.split(",")
        real = real[cols]
    genes = real.index.intersection(sim.index)
    res = compare(features(sim.loc[genes].to_numpy(float)), features(real.loc[genes].to_numpy(float)))
    res["genes"], res["n_sim"], res["n_real"] = len(genes), sim.shape[1], real.shape[1]
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
