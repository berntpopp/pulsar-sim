#!/usr/bin/env python3
"""Regression test for the h7c_events.py expression-outlier caller: calibrated under a heavy-tailed null.

    python3 -I scripts/cluster/test_h7c_expr.py

Null cohort like H11 (16 samples, 3 latent factors, batch, Student-t5 log residuals, Poisson counts):
per-sample BH must make (almost) no calls and P(p < a) must not exceed a. With Gaussian log residuals (the
`nb`-like case) injected 8-SD outliers must then be found at the nominal FDR.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import h7c_events as H  # noqa: E402


def cohort(rng, heavy, genes=3000, n=16):
    q = rng.lognormal(4.5, 1.2, genes)
    h, w = rng.normal(size=(3, n)), rng.normal(0, 0.2, (genes, 3))
    batch = rng.normal(0, 0.3, (genes, 2))[:, np.arange(n) % 2]
    sigma = np.sqrt(np.log1p(0.05 + 1.5 / q))[:, None]
    e = np.clip(rng.standard_t(5, (genes, n)), -8, 8) * np.sqrt(3 / 5) if heavy else rng.normal(size=(genes, n))
    lam = q[:, None] * np.exp(w @ h + batch + sigma * e - sigma**2 / 2)
    return lam, sigma


def counts(rng, lam):
    return pd.DataFrame(rng.poisson(lam), index=[f"g{i}" for i in range(lam.shape[0])])


def main():
    rng = np.random.default_rng(42)
    lam, sigma = cohort(rng, heavy=True)
    samples = list(range(lam.shape[1]))
    null = counts(rng, lam)
    _, _, p = H.expr_test(null)
    calls, _ = H.expr_calls(null, samples)
    for a in (1e-2, 1e-3):
        assert (p < a).mean() <= 1.5 * a, f"null P(p < {a}) = {(p < a).mean():.2e}"
    assert len(calls) <= 3, f"{len(calls)} calls on a null cohort"

    lam, sigma = cohort(rng, heavy=False)
    hits = [(int(rng.integers(len(samples))), int(g)) for g in rng.choice(lam.shape[0], 60, replace=False)]
    for s, g in hits:
        lam[g, s] *= np.exp(8 * sigma[g, 0] * (1 if rng.random() < 0.5 else -1))
    calls, _ = H.expr_calls(counts(rng, lam), samples)
    truth = {(s, f"g{g}") for s, g in hits}
    tp = len(truth & set(calls))
    assert tp >= 0.5 * len(truth), f"recall {tp}/{len(truth)}"
    assert len(calls) - tp <= max(3, 0.1 * len(calls)), f"{len(calls) - tp} false of {len(calls)}"
    print(f"ok: null calls 0..3, injected recall {tp}/{len(truth)}, false {len(calls) - tp}")
    parity()


def parity():
    """Same calls as PULSAR `pulsar outrider` (its test reads the same fixture and expected calls)."""
    fx = Path(__file__).resolve().parents[2] / "fixtures" / "outrider_parity"
    counts = pd.read_csv(f"{fx}.counts.tsv", sep="\t", index_col=0)
    ref = pd.read_csv(f"{fx}.calls.tsv", sep="\t")
    want = {(r.sample, r.gene_id) for r in ref.itertuples() if r.padj < 0.05}
    bad = []
    got, _ = H.expr_calls(counts, list(counts.columns), aberrant_out=bad)
    assert set(got) == want, (sorted(got), sorted(want))
    assert bad == list(pd.read_csv(f"{fx}.aberrant.tsv", sep="\t")["sample"]), bad
    print(f"ok: parity fixture, {len(want)} calls, aberrant {bad}")


if __name__ == "__main__":
    main()
