#!/usr/bin/env python3
"""Fit the pulsar-sim cohort count model to real gene counts (GTEx v8, one tissue).

    python3 -I scripts/fit_expression.py <gene_reads.gct.gz> <SampleAttributesDS.txt> \
        <SubjectPhenotypesDS.txt> <gencode.gtf> <out_dir> [seed]

Samples are split 50/50 (seeded); only the `fit` half is used here, the `holdout` half is written for
`validate_expression.py`. Model (papers only: Love 2014 DESeq2, Robinson 2010 edgeR, Brechtmann 2018):
  K_gi ~ Poisson(lambda_gi), lambda_gi = mu_gi Gamma(1/alpha_g, alpha_g),
  log mu_gi = log s_i + log q_g + delta_g sex_i + c_g sum_k W_gk h_ik,  W_gk ~ N(0, (sd decay^(k-1))^2),
  c_g ~ LogNormal(0, latent_gene_sdlog^2) (gene confounder sensitivity),
  alpha_g = (a0 + a1 / mu_g^power) exp(N(0, scatter^2) + hv_shift Bernoulli(hv_frac))  (power = 1: DESeq2).
Library-size spread and the sex SD are estimated directly. The latent and dispersion parameters are
fitted by the simulated method of moments: a replica of the generator (real size factors and gene means
of the fit half) is tuned until its auxiliary statistics match the real ones -- the top-20 eigenvalues
of centred log(1 + normalised counts) of expressed genes, and per mean bin the median, robust SD and
upper-tail (> 3 robust SD) fraction / excess of log CV^2. Any bias of these statistics (finite n,
Poisson noise, confounders leaking into dispersion) is shared by real and simulated data. Batch
effects (GTEx SMGEBTCH) are low-rank and are absorbed by the latent factors; the one-way batch SD is
reported only.
"""
import gzip
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

EXPRESSED = 30.0  # mean normalised count for the eigen-spectrum (Poisson noise << biology)
Q = 20  # latent factors
CV_BINS = [(1, 10), (10, 100), (100, 1000), (1000, np.inf)]


def read_gct(path):
    with gzip.open(path, "rt") as fh:
        fh.readline(), fh.readline()
        df = pd.read_csv(fh, sep="\t")
    df = df.drop(columns=[c for c in ("id", "Description") if c in df]).set_index("Name")
    df.index = df.index.str.split(".").str[0]
    return df[~df.index.duplicated()]


def gtf_genes(path):
    """Unversioned gene id -> (versioned id, chrom, exonic union length)."""
    exons, meta = {}, {}
    with open(path) as fh:
        for line in fh:
            f = line.split("\t", 8)
            if len(f) < 9 or f[2] != "exon":
                continue
            gid = f[8].split('gene_id "', 1)[1].split('"', 1)[0]
            meta[gid.split(".")[0]] = (gid, f[0])
            exons.setdefault(gid.split(".")[0], []).append((int(f[3]) - 1, int(f[4])))
    out = {}
    for g, iv in exons.items():
        iv.sort()
        total, (cs, ce) = 0, iv[0]
        for s, e in iv[1:]:
            if s > ce:
                total, cs = total + ce - cs, s
            ce = max(ce, e)
        out[g] = (*meta[g], total + ce - cs)
    return out


def size_factors(k):
    """DESeq2 median-of-ratios over genes with no zero."""
    pos = k[(k > 0).all(axis=1)]
    lg = np.log(pos)
    return np.exp(np.median(lg - lg.mean(axis=1, keepdims=True), axis=0))


def ols_resid(y, x):
    beta, *_ = np.linalg.lstsq(x, y.T, rcond=None)
    return y - (x @ beta).T, beta


def batch_sd(r, batch):
    """One-way random-effect variance component by moments, averaged over genes (natural log)."""
    levels, idx = np.unique(batch, return_inverse=True)
    n, b = len(batch), len(levels)
    nb = np.bincount(idx)
    means = np.stack([r[:, idx == j].mean(axis=1) for j in range(b)], axis=1)
    grand = r.mean(axis=1, keepdims=True)
    msb = (nb * (means - grand) ** 2).sum(axis=1) / (b - 1)
    msw = ((r - means[:, idx]) ** 2).sum(axis=1) / (n - b)
    n0 = (n - (nb**2).sum() / n) / (b - 1)
    return float(np.sqrt(max(np.mean(msb - msw) / n0, 0.0))), b


def sex_sd(r, sex, autosomal):
    """SD of per-gene sex effects (autosomal genes), sampling variance removed."""
    x = np.column_stack([np.ones_like(sex), sex])
    res, beta = ols_resid(r[autosomal], x)
    c = np.linalg.inv(x.T @ x)[1, 1]
    s2 = (res**2).sum(axis=1) / (len(sex) - 2)
    return float(np.sqrt(max(np.mean(beta[1] ** 2 - c * s2), 0.0)))


def aux_stats(k):
    """Auxiliary statistics of a count matrix (genes x samples)."""
    norm = k / size_factors(k)
    m, v = norm.mean(axis=1), norm.var(axis=1, ddof=1)
    y = np.log1p(norm[m >= EXPRESSED])
    s = np.linalg.svd(y - y.mean(axis=1, keepdims=True), compute_uv=False)
    out = {"eig": s[:Q] ** 2 / y.shape[0]}
    for lo, hi in CV_BINS:
        sel = (m >= lo) & (m < hi) & (v > 0)
        lc = np.log(v[sel] / m[sel] ** 2)
        med = np.median(lc)
        mad = 1.4826 * np.median(np.abs(lc - med))
        tail = lc > med + 3 * mad
        out[lo] = (med, mad, tail.mean(), np.median(lc[tail] - med) if tail.any() else 0.0)
    return out


def replica(theta, base, sf, sex, rng):
    """Counts from the generative model (pulsar-sim cohort_model.rs), real size factors and gene means."""
    g, n = len(base), len(sf)
    sd = theta["latent_sd"] * theta["latent_decay"] ** np.arange(Q)
    scale = np.exp(rng.normal(0, theta["latent_gene_sdlog"], g))[:, None]  # gene confounder sensitivity
    eta = (rng.normal(size=(g, Q)) * sd * scale) @ rng.normal(size=(Q, n)) + np.outer(
        rng.normal(0, theta["sex_sd"], g), sex)
    hv = np.where(rng.random(g) < theta["dispersion_hv_frac"], theta["dispersion_hv_shift"], 0.0)
    alpha = (theta["dispersion_a0"] + theta["dispersion_a1"] / base ** theta["dispersion_power"]) * np.exp(
        rng.normal(0, theta["dispersion_scatter_sd"], g) + hv)
    mu = np.outer(base, sf) * np.exp(np.minimum(eta, 20.0))
    shape = (1 / alpha)[:, None]
    return rng.poisson(np.minimum(rng.gamma(shape, mu / shape), 1e12)).astype(float)  # overflow guard


KEYS = ["latent_sd", "latent_decay", "latent_gene_sdlog", "dispersion_a0", "dispersion_a1", "dispersion_power", "dispersion_scatter_sd",
        "dispersion_hv_frac", "dispersion_hv_shift"]
WEIGHTS = np.array([1.0, 1.0, 30.0, 0.3])  # median, robust SD, tail fraction, tail excess of log CV^2


def loss(real, sim):
    eig = np.mean(np.log(real["eig"] / sim["eig"]) ** 2)
    bins = sum(np.sum(WEIGHTS * (np.array(real[b]) - np.array(sim[b])) ** 2) for b, _ in CV_BINS)
    return float(eig + bins)


def smm_fit(k, sex, theta, iters=300):
    """Nelder-Mead on log parameters; common random numbers (fixed seed) make the loss smooth."""
    from scipy.optimize import minimize

    sf = size_factors(k)
    base = np.maximum((k / sf).mean(axis=1), 1e-3)
    real = aux_stats(k)

    def f(v):
        t = theta | {key: float(np.exp(x)) for key, x in zip(KEYS, v)}
        if t["latent_decay"] > 1 or t["dispersion_hv_frac"] > 0.5 or t["dispersion_power"] > 2 or t["latent_gene_sdlog"] > 3:
            return 1e6
        try:
            return loss(real, aux_stats(replica(t, base, sf, sex, np.random.default_rng(7))))
        except (ValueError, np.linalg.LinAlgError):  # overflow far outside the plausible region
            return 1e6

    x = np.log([theta[key] for key in KEYS])
    for _ in range(3):  # restarts: Nelder-Mead stalls on a collapsed simplex
        simplex = np.vstack([x, x + 0.4 * np.eye(len(x))])  # 0.4 log units: scipy's default is 5% of x
        res = minimize(f, x, method="Nelder-Mead",
                       options=dict(maxfev=iters, xatol=1e-3, fatol=1e-4, initial_simplex=simplex))
        x = res.x
    best = theta | {key: float(np.exp(x)) for key, x in zip(KEYS, res.x)}
    return float(res.fun), best


def main():
    gct, attrs, subj, gtf, out = sys.argv[1:6]
    seed = int(sys.argv[6]) if len(sys.argv) > 6 else 42
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)
    counts = read_gct(gct)
    genes = gtf_genes(gtf)
    counts = counts[counts.index.isin(genes.keys())]
    a = pd.read_csv(attrs, sep="\t", usecols=["SAMPID", "SMGEBTCH"]).set_index("SAMPID")
    p = pd.read_csv(subj, sep="\t").set_index("SUBJID")
    cols = list(counts.columns)
    order = rng.permutation(len(cols))
    fit = [cols[i] for i in sorted(order[: len(cols) // 2])]
    hold = [cols[i] for i in sorted(order[len(cols) // 2 :])]
    counts[hold].to_csv(out / "holdout_counts.tsv.gz", sep="\t")
    counts[fit].to_csv(out / "fit_counts.tsv.gz", sep="\t")  # real-vs-real floor only

    k = counts[fit].to_numpy(float)
    keep = k.mean(axis=1) >= 1
    k, ids = k[keep], counts.index[keep]
    lib = k.sum(axis=0)
    sf = size_factors(k)
    norm = k / sf
    expr = norm.mean(axis=1) >= EXPRESSED
    autosomal = np.array([genes[g][1] not in ("chrX", "chrY", "chrM") for g in ids[expr]])
    y = np.log(norm[expr] + 1)
    y = y - y.mean(axis=1, keepdims=True)
    sex = np.array([float(p.SEX[c.split("-")[0] + "-" + c.split("-")[1]] == 2) for c in fit])
    batch = a.SMGEBTCH.reindex(fit).fillna("NA").to_numpy()
    s_sd = sex_sd(y, sex, autosomal)
    r_sex, _ = ols_resid(y, np.column_stack([np.ones_like(sex), sex]))
    b_sd, n_batch = batch_sd(r_sex, batch)
    theta0 = dict(latent_sd=0.1, latent_decay=0.9, latent_gene_sdlog=1.0, sex_sd=s_sd, dispersion_a0=0.02, dispersion_a1=2.0, dispersion_power=1.0,
                  dispersion_scatter_sd=0.8, dispersion_hv_frac=0.03, dispersion_hv_shift=3.0)
    lo, theta = smm_fit(k, sex, theta0)
    params = dict(
        source=Path(gct).name, seed=seed, n_fit=len(fit), n_holdout=len(hold), genes_fit=int(len(ids)),
        genes_expressed=int(expr.sum()), median_library=float(np.median(lib)),
        depth_sdlog=float(np.std(np.log(lib), ddof=1)), female_fraction=float(sex.mean()),
        batch_sd_one_way=b_sd, n_batches=int(n_batch), latent_factors=Q, smm_loss=lo,
        **{key: float(v) for key, v in theta.items()}, holdout=hold)
    (out / "params.json").write_text(json.dumps(params, indent=1))
    full = (counts[fit].to_numpy(float) / sf).mean(axis=1)  # all genes, so low bins exist in the sim too
    tpm = full / np.array([max(genes[g][2], 1) for g in counts.index])
    pd.DataFrame({"gene_id": [genes[g][0] for g in counts.index], "TPM": tpm / tpm.sum() * 1e6}).to_csv(
        out / "fit_gene_tpm.tsv", sep="\t", index=False)
    print(json.dumps({key: v for key, v in params.items() if key != "holdout"}, indent=1))


if __name__ == "__main__":
    main()
