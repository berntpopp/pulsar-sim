#!/usr/bin/env python3
"""H7c/H11 event scoring: simple cohort callers on PULSAR outputs vs pulsar-sim truth.

    python3 -I h7c_events.py <setup_dir> <tag> <out_prefix>

Reads `<setup>/sim/` (truth) and `<setup>/align_<tag>/` + `<setup>/analyses_<tag>/outliers.tsv`.
Writes `<out_prefix>.events.tsv` (one row per private case event) and `<out_prefix>.json`.
Callers (pre-registered in experiments/HYPOTHESES.md, H7c):
  junction  FRASER-style: per junction, intron Jaccard (`--out-fraser`, absent = 0) vs cohort median;
            call |delta| >= 0.1, |z| >= 3 (SD = max(1.4826 MAD, 0.05)), up-calls need n_split >= 3.
  ir / dog  log2((mean depth + 0.1) / (gene CPM + 0.1)) per intron / downstream region; call
            delta >= 1, z >= 3 (SD = max(1.4826 MAD, 0.25)), carrier mean depth >= 1.
  expr      log2(CPM + 1) of genes with median count >= 10; per sample, mean + top k PCs (n/5 in [5, 20])
            fitted on the other samples (leave-one-out), moderated deleted-residual t; p from a Student-t
            (scale, df) fitted to all t of the cohort per expression x gene-SD stratum (heavy-tail null),
            per-sample BH FDR < 0.05; also run on truth counts (ceiling). Average precision of |t| over
            all injected outliers is reported as well.
  ase       PULSAR `--vcf` genes.tsv `ase_padj_fdr < 0.05` (cases only).
  pe / es   pulsar-analyses `DeepIntronic_Pseudoexon` (+-10 bp) / `Aberrant_ExonSkip` (+-2 bp).
"""
import bisect
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

BINS = [0, 5, 10, 30, 100, 300]
PRIMARY = {"PE_DONOR": "pe", "PE_ACCEPTOR": "pe", "PE_HOM": "pe", "EXON_SKIP": "junction",
           "A5SS": "junction", "A3SS": "junction", "READTHROUGH_CHIMERA": "junction",
           "INTRON_RETENTION": "ir", "READTHROUGH_DOG": "dog", "MONOALLELIC": "ase",
           "ALLELIC_IMBALANCE": "ase", "PTC_NMD": "ase"}


def tsv(path, **kw):
    return pd.read_csv(path, sep="\t", comment=None, **kw)


def label(event_id):
    return event_id.rsplit("_", 1)[0]


def robust_z(x, floor):
    med = np.median(x, axis=1, keepdims=True)
    sd = np.maximum(1.4826 * np.median(np.abs(x - med), axis=1, keepdims=True), floor)
    return x - med, (x - med) / sd


def gtf_models(gtf, want_tx):
    """Gene spans per chrom and intron sets of the event parent transcripts."""
    spans, exons = defaultdict(list), defaultdict(list)
    gene_span = {}
    with open(gtf) as fh:
        for line in fh:
            f = line.split("\t")
            if len(f) < 9 or f[2] != "exon":
                continue
            g = f[8].split('gene_id "')[1].split('"')[0]
            s, e = int(f[3]) - 1, int(f[4])
            a, b = gene_span.get(g, (s, e))[0:2]
            gene_span[g] = (min(a, s), max(b, e), f[0])
            t = f[8].split('transcript_id "')[1].split('"')[0]
            if t in want_tx:
                exons[t].append((s, e))
    for g, (s, e, c) in gene_span.items():
        spans[c].append((s, e, g))
    for c in spans:
        spans[c].sort()
    introns = {t: {(a[1], b[0]) for a, b in zip(sorted(x), sorted(x)[1:])} for t, x in exons.items()}
    return spans, introns, gene_span


def genes_at(spans, chrom, a, b):
    rows = spans.get(chrom, [])
    i = bisect.bisect_right(rows, (b, float("inf"), ""))
    return {g for s, e, g in rows[max(0, i - 2000):i] if s <= a and e >= b}


def private_events(sim):
    ev = tsv(sim / "cohort/truth_sample_events.tsv")
    out = []
    for r in ev.itertuples():
        te = tsv(sim / r.sample_id / "truth_events.tsv").set_index("event_id").loc[r.event_id]
        out.append(dict(sample=r.sample_id, event_id=r.event_id, label=label(r.event_id), gene=r.gene_id,
                        chrom=r.chrom, start=int(r.start_0b), end=int(r.end_0b), parent=te.tx_id,
                        event_tx=str(te.event_tx_ids).split(","), mols=int(r.obs_mols_h1 + r.obs_mols_h2)))
    return out


def event_junctions(sim, events, introns):
    by_sample = defaultdict(list)
    for e in events:
        by_sample[e["sample"]].append(e)
    for s, evs in by_sample.items():
        tj = tsv(sim / s / "truth_junctions.tsv")
        don = tj.groupby(["chrom", "intron_start_0b"]).read_count.sum()
        acc = tj.groupby(["chrom", "intron_end_0b"]).read_count.sum()
        for e in evs:
            rows = tj[tj.tx_id.isin(e["event_tx"])]
            parent = introns.get(e["parent"], set())
            js = {}
            for r in rows.itertuples():
                key = (int(r.intron_start_0b), int(r.intron_end_0b))
                chim = e["label"] == "READTHROUGH_CHIMERA" and str(r.is_annotated).lower() == "true"
                if key not in parent and not chim:
                    js[key] = js.get(key, 0) + int(r.read_count)
            e["junctions"] = js
            # Truth-count intron Jaccard (split reads only): the effect a junction caller can see at best.
            e["truth_jaccard"] = max((n / max(don.get((e["chrom"], a), 0) + acc.get((e["chrom"], b), 0) - n, 1)
                                      for (a, b), n in js.items()), default=0.0)


def load_matrix(samples, path_of, cols, key_cols):
    frames = []
    for i, s in enumerate(samples):
        p = path_of(s)
        if p.exists():
            d = tsv(p, usecols=key_cols + cols)
            d["si"] = i
            frames.append(d)
    return pd.concat(frames, ignore_index=True)


def junction_calls(align, samples):
    df = load_matrix(samples, lambda s: align / f"{s}.fraser.tsv", ["n_split", "total_denom", "jaccard"],
                     ["chrom", "donor_0b", "acceptor_0b"])
    df["a"] = df[["donor_0b", "acceptor_0b"]].min(axis=1)
    df["b"] = df[["donor_0b", "acceptor_0b"]].max(axis=1)
    keep = df.groupby(["chrom", "a", "b"]).n_split.transform("max") >= 3
    df = df[keep]
    jac = df.pivot_table(index=["chrom", "a", "b"], columns="si", values="jaccard", aggfunc="max")
    nsp = df.pivot_table(index=["chrom", "a", "b"], columns="si", values="n_split", aggfunc="max")
    den = df.pivot_table(index=["chrom", "a", "b"], columns="si", values="total_denom", aggfunc="max")
    jac = jac.reindex(columns=range(len(samples)))
    x = jac.fillna(0).to_numpy()
    n = nsp.reindex(index=jac.index, columns=jac.columns).fillna(0).to_numpy()
    dn = den.reindex(index=jac.index, columns=jac.columns).fillna(0).to_numpy()
    delta, z = robust_z(x, 0.05)
    call = (np.abs(delta) >= 0.1) & (np.abs(z) >= 3) & np.where(delta > 0, n >= 3, dn >= 10)
    r, c = np.nonzero(call)
    return {(samples[j], *jac.index[i]) for i, j in zip(r, c)}


def coverage_calls(align, samples, suffix, cpm):
    df = load_matrix(samples, lambda s: align / f"{s}.{suffix}.tsv", ["mean_depth_all"],
                     ["chrom", "start", "end", "gene_id"])
    m = df.pivot_table(index=["chrom", "start", "end", "gene_id"], columns="si", values="mean_depth_all",
                       aggfunc="max").reindex(columns=range(len(samples))).fillna(0)
    m = m[(m >= 1).any(axis=1)]
    g = cpm.reindex(m.index.get_level_values("gene_id")).fillna(0).to_numpy()  # per-sample gene CPM
    v = np.log2((m.to_numpy() + 0.1) / (g + 0.1))
    delta, z = robust_z(v, 0.25)
    call = (delta >= 1) & (z >= 3) & (m.to_numpy() >= 1)
    r, c = np.nonzero(call)
    return {(samples[j], *m.index[i]) for i, j in zip(r, c)}


def moderate(s2, df, level, bins=20):
    """limma-trend style empirical Bayes (Smyth 2004): prior s0^2 per expression-level bin, prior df d0
    by moments of log s2, robust to hypervariable genes: genes > 3 SD above the prior are left unshrunk
    (flagged) and the prior is re-estimated without them. Returns (posterior s2, total df, flagged)."""
    from scipy.optimize import brentq
    from scipy.special import digamma, polygamma
    e = np.log(s2) - digamma(df / 2) + np.log(df / 2)
    b = np.minimum((stats.rankdata(level) - 1) * bins // len(level), bins - 1).astype(int)
    flag = np.zeros(len(e), bool)
    for _ in range(2):
        ok = ~flag
        prior = (np.bincount(b[ok], e[ok], minlength=bins) / np.maximum(np.bincount(b[ok], minlength=bins), 1))[b]
        v = ((e[ok] - prior[ok]) ** 2).sum() / max(ok.sum() - bins, 1) - polygamma(1, df / 2)
        flag = e - prior > 3 * np.sqrt(polygamma(1, df / 2) + max(v, 0.0))
    if v <= 0:
        return np.where(flag, s2, np.exp(prior)), np.inf, flag
    d0 = 2 * brentq(lambda a: polygamma(1, a) - v, 1e-6, 1e6)
    return np.where(flag, s2, (d0 * np.exp(prior) + df * s2) / (d0 + df)), df + d0, flag


def shrink_dispersion(alpha, df, level, bins=20):
    """Trend-shrunk per-gene NB dispersion (DESeq2-style, Love 2014): log alpha moves toward the
    expression-bin median by prior / (prior + sampling) variance; genes > 3 robust SD above the trend
    (hypervariable) keep their own estimate."""
    from scipy.special import polygamma
    la = np.log(alpha)
    b = np.minimum((stats.rankdata(level) - 1) * bins // len(level), bins - 1).astype(int)
    trend = np.array([np.median(la[b == i]) for i in range(bins)])[b]
    r = la - trend
    mad2 = (1.4826 * np.median(np.abs(r - np.median(r)))) ** 2
    samp = polygamma(1, df / 2)
    prior = max(mad2 - samp, 1e-3)
    post = trend + r * prior / (prior + samp)
    return np.exp(np.where(r > 3 * np.sqrt(mad2), la, post))


def loo_tests(c, k=None, shrink=True):
    """Leave-one-out tests on raw counts c (genes x samples). Per held-out sample: mean + top-k PCs of
    log2(K / s + 1) (median-of-ratios size factors s) fitted on the other samples. Returns (t, p_modt, p_nb):
      t / p_modt  moderated deleted-residual t, per-gene Gaussian-theory reference t(d + d0)
      p_nb        two-sided NB tail of the held-out count at the confounder-adjusted mean with a
                  trend-shrunk per-gene dispersion (OUTRIDER's model, Brechtmann 2018).
    Default k = n/5 clamped to [5, 20] (5 at H11's n = 16, 20 at H7c's n = 100)."""
    pos = np.log(c[(c > 0).all(axis=1)])
    sf = np.exp(np.median(pos - pos.mean(axis=1, keepdims=True), axis=0))  # DESeq2 median of ratios
    lib = sf * 1e6  # so that c / lib * 1e6 = c / sf: robust to a few huge genes, unlike CPM
    x = np.log2(c / lib * 1e6 + 1)
    n = x.shape[1]
    k = min(k or int(np.clip(n // 5, 5, 20)), n - 3)
    df = n - 2 - k
    t, p_t, p_nb = (np.empty_like(x) for _ in range(3))
    for j in range(n):
        o = np.delete(np.arange(n), j)
        m = x[:, o].mean(axis=1)
        u, s, vt = np.linalg.svd(x[:, o] - m[:, None], full_matrices=False)
        u, s, vt = u[:, :k], s[:k], vt[:k]
        fit_o = m[:, None] + (u * s) @ vt
        s2 = np.maximum(((x[:, o] - fit_o) ** 2).sum(axis=1) / df, 1e-12)
        s2, dtot, flag = moderate(s2, df, m) if shrink else (s2, df, np.zeros(len(s2), bool))
        v = u.T @ (x[:, j] - m) / s  # factor scores of the held-out sample
        pred = m + u @ (s * v)
        t[:, j] = (x[:, j] - pred) / np.sqrt(s2 * (1 + 1 / (n - 1) + v @ v))
        ref = stats.norm if np.isinf(dtot) else stats.t(dtot)
        t[flag, j] = ref.isf(stats.t.sf(t[flag, j], df))  # unshrunk genes: t(df) -> t(d + d0) quantile
        p_t[:, j] = 2 * ref.sf(np.abs(t[:, j]))
        mu_o = np.maximum(np.exp2(fit_o) - 1, 1e-3) * lib[o] / 1e6
        ratio = c[:, o].sum(axis=1) / mu_o.sum(axis=1)  # log-scale fit -> arithmetic mean (Jensen)
        mu_o *= ratio[:, None]
        alpha = np.maximum((((c[:, o] - mu_o) ** 2 - mu_o) / mu_o**2).sum(axis=1) / df, 1e-4)
        alpha = shrink_dispersion(alpha, df, m)
        mu = np.maximum(np.exp2(pred) - 1, 1e-3) * lib[j] / 1e6 * ratio
        # uncertainty of the predicted log mean (LOO leverage) adds to the NB dispersion
        alpha = alpha + np.expm1(s2 * np.log(2) ** 2 * (1 / (n - 1) + v @ v))
        nb = stats.nbinom(1 / alpha, 1 / (1 + alpha * mu))
        p_nb[:, j] = np.minimum(1.0, 2 * np.minimum(nb.cdf(c[:, j]), nb.sf(c[:, j] - 1)))
    bad = ~np.isfinite(t)  # degenerate genes (e.g. zero residual variance): untestable, p = 1
    t[bad], p_t[bad] = 0.0, 1.0
    p_nb[~np.isfinite(p_nb)] = 1.0
    return t, p_t, p_nb


def stratified_null_p(t, x):
    """p from Student-t (df, scale) fitted per stratum (expression quintile x gene-MAD tercile) and per
    sign: log-scale NB residuals are skewed (log-Gamma has a heavy lower tail) and their tails depend on
    depth and dispersion, so one symmetric reference over-penalises up-outliers."""
    def q(v, k):
        return np.minimum((stats.rankdata(v) - 1) * k // len(v), k - 1).astype(int)

    mad = np.median(np.abs(x - np.median(x, axis=1, keepdims=True)), axis=1)  # robust to outliers
    strata = q(x.mean(axis=1), 5) * 3 + q(mad, 3)
    p = np.ones_like(t)
    for b in np.unique(strata):
        for sign in (1, -1):
            sel = (strata[:, None] == b) & (np.sign(t) == sign)
            half = np.abs(t[sel])
            sym = np.r_[half, -half][:: max(1, 2 * half.size // 200_000)]
            nu, _, scale = stats.t.fit(sym, floc=0)
            p[sel] = np.minimum(1.0, 2 * stats.t.sf(half / scale, nu))
    return p


def expr_test(counts, method="pooled"):
    """counts: genes x samples DataFrame (raw). Returns (tested gene ids, t, p).
    method: pooled (stratified, sign-specific Student-t null; default) | modt (per-gene t(d + d0)) | nb."""
    c = counts[counts.median(axis=1) >= 10]
    t, p_t, p_nb = loo_tests(c.to_numpy(float))
    if method == "pooled":
        x = np.log2(c.to_numpy(float) + 1)
        return c.index, t, stratified_null_p(t, x)
    return c.index, t, p_nb if method == "nb" else p_t


def bh_calls(genes, p, samples, fdr=0.05):
    out = {}
    for j, sname in enumerate(samples):
        adj = stats.false_discovery_control(p[:, j])
        for g in np.nonzero(adj < fdr)[0]:
            out[(sname, genes[g])] = adj[g]
    return out


def aberrant_samples(calls, samples, n_genes):
    """Samples whose call count exceeds max(0.5 % of tested genes, 5 x the cohort median count):
    whole-sample failures (OUTRIDER / DROP 'aberrant samples'), not gene outliers."""
    n = pd.Series([s for s, _ in calls], dtype=object).value_counts().reindex(samples, fill_value=0)
    cut = max(np.ceil(0.005 * n_genes), 5 * n.median())
    return [s for s in samples if n[s] > cut]


def expr_calls(counts, samples, method="pooled", aberrant_out=None):
    """Per-sample BH FDR < 0.05. Aberrant samples are flagged, dropped from fitting the factors and
    the null, and get no calls; the rest are re-tested. Returns ({(sample, gene): padj}, (genes, t))."""
    genes, t, p = expr_test(counts[samples], method)
    calls = bh_calls(genes, p, samples)
    bad = aberrant_samples(calls, samples, len(genes))
    if aberrant_out is not None:
        aberrant_out[:] = bad
    if not bad:
        return calls, (genes, t)
    keep = [s for s in samples if s not in bad]
    genes, t_keep, p = expr_test(counts[keep], method)
    t = np.zeros((len(genes), len(samples)))
    t[:, [samples.index(s) for s in keep]] = t_keep
    return bh_calls(genes, p, keep), (genes, t)


def average_precision(genes, t, samples, truth):
    """Ranking by |t| over all tested (sample, gene); truth outside the tested genes counts as missed."""
    hit = np.array([[(s, g) in truth for s in samples] for g in genes]).ravel()
    order = np.argsort(-np.abs(t).ravel(), kind="stable")
    h = hit[order]
    return float((np.cumsum(h)[h] / (np.flatnonzero(h) + 1)).sum() / max(len(truth), 1))


def recall_by_effect(eo, calls):
    """Recall per |z_resid| bin and per |log2 FC| tier (all injected outliers, untested genes = missed)."""
    hit = np.array([(r.sample_id, r.gene_id) in calls for r in eo.itertuples()])
    z, l = eo.z_resid.abs().to_numpy(), eo.log2_fc.abs().to_numpy()
    strata = {f"z_{a:g}-{b:g}": (z >= a) & (z < b) for a, b in ((0, 3), (3, 5), (5, 10), (10, 20), (20, np.inf))}
    strata |= {"fc_modest": l < 1, "fc_2-4x": (l >= 1) & (l < 2), "fc_4-10x": l >= 2}
    if "tracer" in eo:  # tracers at fixed |z| (power curves comparable across cohort sizes)
        tr = eo.tracer.astype(str).str.lower().eq("true").to_numpy()
        strata = {k: m & ~tr for k, m in strata.items()}
        strata |= {f"tracer_z{v:g}": tr & np.isclose(z, v) for v in sorted(set(np.round(z[tr], 6)))}
    return {k: dict(n=int(m.sum()), recall=float(hit[m].mean()) if m.any() else None) for k, m in strata.items()}


def outlier_score(calls, truth, associated):
    tp = sum(1 for k in calls if k in truth)
    fp = sum(1 for k in calls if k not in truth and k not in associated)
    return dict(calls=len(calls), tp=tp, fp=fp, precision=tp / max(tp + fp, 1),
                recall=len(truth & set(calls)) / max(len(truth), 1), n_truth=len(truth))


def score_expression(sim, align, samples, assoc, res):
    """Expression outliers: PULSAR counts and truth counts through the same caller. Returns PULSAR genes."""
    truth_c = tsv(sim / "cohort/truth_counts.tsv").set_index("gene_id")[samples]
    pul = {s: tsv(align / f"{s}.genes.tsv").set_index("gene_id") for s in samples}
    pul_c = pd.DataFrame({s: pul[s].raw_fragments for s in samples}).reindex(truth_c.index).fillna(0)
    eo = tsv(sim / "cohort/truth_expression_outliers.tsv")
    expr = {src: expr_calls(mat, samples) for src, mat in (("pulsar", pul_c), ("truth_counts", truth_c))}
    for name, min_med in (("all", 0), ("median_ge_100", 100)):
        t = {(r.sample_id, r.gene_id) for r in eo.itertuples() if r.cohort_median_count >= min_med}
        for src, (calls, (genes, tt)) in expr.items():
            sc = outlier_score(calls, t, assoc)
            if name == "median_ge_100":  # precision is not stratified
                sc = {k: sc[k] for k in ("recall", "n_truth")}
            sc["average_precision"] = average_precision(genes, tt, samples, t)
            res[f"expr_{src}_{name}"] = sc
    if "z_resid" in eo:  # H12 truth: recall by injected effect (residual z and fold-change tier)
        for src, (calls, _) in expr.items():
            res[f"expr_{src}_recall_by_effect"] = recall_by_effect(eo, calls)
    return pul


def score_junction_caller(sim, align, samples, spans, assoc):
    """Splicing: junction caller vs cohort splicing outliers (gene level) and private events."""
    jcalls = junction_calls(align, samples)
    so = tsv(sim / "cohort/truth_splicing_outliers.tsv")
    so_truth = {(r.sample_id, r.gene_id) for r in so.itertuples()}
    per_call = [{(s, g) for g in genes_at(spans, c, a, b)} for s, c, a, b in jcalls]
    flat = set().union(*per_call)
    jprec = [any(k in so_truth or k in assoc for k in ks) for ks in per_call]
    return jcalls, dict(calls=len(jcalls), precision=sum(jprec) / max(len(jprec), 1),
                        cohort_outlier_gene_recall=len(so_truth & flat) / max(len(so_truth), 1),
                        n_cohort_outliers=len(so_truth))


def score_coverage(align, samples, pul, assoc, res):
    """Intron-retention and downstream-of-gene coverage callers."""
    cpm = pd.DataFrame({s: pul[s].cpm for s in samples})[samples]  # genes x samples
    cov = {}
    for suffix in ("ir", "dog"):
        if all((align / f"{s}.{suffix}.tsv").exists() for s in samples):
            calls = coverage_calls(align, samples, suffix, cpm)
            cov[suffix] = calls
            fp = sum(1 for s, c, a, b, g in calls if (s, g) not in assoc)
            res[f"{suffix}_caller"] = dict(calls=len(calls), fp=fp, precision=1 - fp / max(len(calls), 1))
    return cov


def score_ase(sim, align, samples, assoc, res):
    """ASE (cases with --vcf run); recall over skewed genes with >= 20 het reads."""
    ase_calls, ase_truth, ase_all_skewed = set(), set(), set()
    for s in samples:
        p = align / f"{s}.vcf.genes.tsv"
        if p.exists():
            g = tsv(p)
            ase_calls |= {(s, x) for x in g.gene_id[g.ase_padj_fdr < 0.05]}
            ta = tsv(sim / s / "truth_ase.tsv")
            skew = (ta.is_skewed.astype(str).str.lower() == "true") & (ta.h1_reads + ta.h2_reads >= 20)
            ase_truth |= {(s, x) for x in ta.gene_id[skew]}
            ase_all_skewed |= {(s, x) for x in ta.gene_id[ta.is_skewed.astype(str).str.lower() == "true"]}
    if ase_calls:
        tp = len(ase_calls & (ase_all_skewed | assoc))
        res["ase_caller"] = dict(calls=len(ase_calls), precision=tp / len(ase_calls),
                                 skewed_gene_recall=len(ase_calls & ase_truth) / max(len(ase_truth), 1))
    return ase_calls


def pe_match(c, e):
    return (c.carrier_sample.split(",")[0].strip() == e["sample"] and c.chrom == e["chrom"]
            and abs(int(c.pe_start_0b) - e["start"]) <= 10 and abs(int(c.pe_end_0b) - e["end"]) <= 10)


def event_row(e, sim, calls):
    """One events.tsv row: which caller found this private event, and its truth support."""
    jcalls, cov, ase_calls, pe_calls, es_calls = calls
    s, lab = e["sample"], e["label"]
    js = e.get("junctions", {})
    jhit = any((s, e["chrom"], a, b) in jcalls for a, b in js)
    pe_hit = any(pe_match(c, e) for c in pe_calls.itertuples())
    es_hit = any(c.carrier_sample.split(",")[0].strip() == s and c.chrom == e["chrom"]
                 and any(abs(int(c.donor_0b) - a) <= 2 and abs(int(c.acceptor_0b) - b) <= 2 for a, b in js)
                 for c in es_calls.itertuples()) if lab == "EXON_SKIP" else None
    ir_hit = any(x[0] == s and x[1] == e["chrom"] and min(x[3], e["end"]) - max(x[2], e["start"])
                 >= 0.5 * (e["end"] - e["start"]) for x in cov.get("ir", ()))
    dog_hit = any(x[0] == s and x[4] == e["gene"] for x in cov.get("dog", ()))
    ase_hit = (s, e["gene"]) in ase_calls
    ta = tsv(sim / s / "truth_ase.tsv").set_index("gene_id")
    het_reads = int(ta.h1_reads.get(e["gene"], 0) + ta.h2_reads.get(e["gene"], 0))
    method = PRIMARY[lab]
    support = (min(js.values(), default=0) if method == "pe" else sum(js.values()) if method == "junction"
               else e["mols"] if method in ("ir", "dog") else het_reads)
    hits = dict(pe=pe_hit, junction=jhit, ir=ir_hit, dog=dog_hit, ase=ase_hit)
    return dict(sample=s, event_id=e["event_id"], kind=lab, gene=e["gene"], method=method,
                support=support, event_mols=e["mols"], novel_junction_reads=sum(js.values()),
                het_snp_reads=het_reads,
                truth_jaccard=round(e["truth_jaccard"], 4) if method in ("junction", "pe") else None,
                detected=hits[method], junction_caller=jhit,
                pe_screen=pe_hit, exonskip_screen=es_hit, ir_caller=ir_hit, dog_caller=dog_hit,
                ase_caller=ase_hit)


def summarize_events(ev, events, pe_calls, res):
    ev["bin"] = pd.cut(ev.support, BINS + [float("inf")], right=False, labels=[f">={b}" for b in BINS])
    res["recall_by_kind"] = {k: dict(n=len(g), recall=float(g.detected.mean())) for k, g in ev.groupby("kind")}
    res["recall_by_support"] = {str(k): dict(n=len(g), recall=float(g.detected.mean()) if len(g) else None)
                                for k, g in ev.groupby("bin", observed=False)}
    res["pe_screen_calls"] = len(pe_calls)
    res["pe_screen_true_calls"] = int(sum(
        any(pe_match(c, e) for e in events if e["label"].startswith("PE_")) for c in pe_calls.itertuples()))


def main():
    setup, tag, out = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
    sim, align = setup / "sim", setup / f"align_{tag}"
    samples = list(tsv(sim / "cohort/samples.tsv").sample_id)
    events = private_events(sim)
    spans, introns, _ = gtf_models(sim / "cohort/transcripts.gtf", {e["parent"] for e in events})
    event_junctions(sim, events, introns)
    assoc = {(e["sample"], e["gene"]) for e in events}
    res = {"tag": tag, "samples": len(samples)}
    pul = score_expression(sim, align, samples, assoc, res)
    jcalls, res["junction_caller"] = score_junction_caller(sim, align, samples, spans, assoc)
    cov = score_coverage(align, samples, pul, assoc, res)
    ase_calls = score_ase(sim, align, samples, assoc, res)
    di = setup / f"analyses_{tag}/outliers.tsv"
    di = tsv(di) if di.exists() and di.stat().st_size else pd.DataFrame(columns=["event_class"])
    pe_calls = di[di.event_class == "DeepIntronic_Pseudoexon"]
    es_calls = di[di.event_class == "Aberrant_ExonSkip"]
    calls = (jcalls, cov, ase_calls, pe_calls, es_calls)
    ev = pd.DataFrame([event_row(e, sim, calls) for e in events])
    ev.to_csv(f"{out}.events.tsv", sep="\t", index=False)
    summarize_events(ev, events, pe_calls, res)
    Path(f"{out}.json").write_text(json.dumps(res, indent=2, default=float))
    print(json.dumps(res, indent=2, default=float))

if __name__ == "__main__":
    main()
