#!/usr/bin/env python3
"""Write the cross-implementation fixture for the expression-outlier caller (h7c_events.py vs PULSAR
`pulsar outrider`): NB counts, 1,500 genes x 16 samples, 3 latent factors, 8 injected 10x outliers, and one aberrant
sample (S15: every gene x LogNormal(0, 1), a failed library).

    python3 -I scripts/cluster/make_outrider_parity_fixture.py fixtures/outrider_parity
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import h7c_events as H  # noqa: E402


def main():
    out = Path(sys.argv[1])
    rng = np.random.default_rng(2026)
    g, n = 1500, 16
    mu = np.exp(rng.normal(5.5, 1.2, g))[:, None] * np.exp(rng.normal(0, 0.2, (g, 3)) @ rng.normal(size=(3, n)))
    alpha = (0.03 + 2.0 / mu.mean(axis=1) ** 0.65) * np.exp(rng.normal(0, 0.8, g))
    shape = (1 / alpha)[:, None]
    lam = rng.gamma(shape, mu / shape)
    hits = [(int(s), int(gene)) for s, gene in zip(rng.integers(0, n, 8), rng.choice(g, 8, replace=False))]
    for k, (s, gene) in enumerate(hits):
        lam[gene, s] *= 10.0 if k % 2 == 0 else 0.1
    lam[:, n - 1] *= np.exp(rng.normal(0, 1.0, g))  # aberrant sample
    samples = [f"S{i:02d}" for i in range(n)]
    counts = pd.DataFrame(rng.poisson(lam), index=[f"G{i:04d}" for i in range(g)], columns=samples)
    counts.index.name = "gene_id"
    counts.to_csv(f"{out}.counts.tsv", sep="\t")
    bad = []
    calls, _ = H.expr_calls(counts, samples, aberrant_out=bad)
    pd.DataFrame({"sample": bad}).to_csv(f"{out}.aberrant.tsv", sep="\t", index=False)
    # Reference p-values differ slightly between implementations (df fit, power iteration), so the
    # parity test needs margins: every pair with padj < 0.2 is listed with its padj.
    keep = [x for x in samples if x not in bad]
    genes, _, p = H.expr_test(counts[keep])
    near = H.bh_calls(genes, p, keep, fdr=0.2)
    rows = sorted((s_, g_, near[(s_, g_)]) for s_, g_ in near)
    pd.DataFrame(rows, columns=["sample", "gene_id", "padj"]).to_csv(f"{out}.calls.tsv", sep="\t", index=False)
    print(f"{len(calls)} calls; aberrant {bad}; injected {sorted((samples[s], f'G{x:04d}') for s, x in hits)}")


if __name__ == "__main__":
    main()
