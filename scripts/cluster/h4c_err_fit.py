#!/usr/bin/env python3
"""H4c: fit the per-read log-normal error-scale SD of mismatches and of indel events (stdlib only).

    python3 -I h4c_err_fit.py a.counts.tsv b.counts.tsv ... > err.json

Input rows `aligned_M  mismatches  indel_events` (one per primary read, training runs only). For each
event type and each sigma on a grid, simulate Poisson counts at the pooled per-base rate times a
mean-one log-normal read scale on the REAL aligned lengths (fixed seed) and keep the sigma that
minimises `D_KS + W_1/IQR` of the per-read rate against the real reads, as `realism` measures it.
"""
import bisect
import json
import math
import random
import sys

GRID = [round(0.2 + 0.05 * i, 2) for i in range(15)]


def poisson(rng, lam):
    if lam > 30:
        return max(0, round(rng.gauss(lam, math.sqrt(lam))))
    limit, k, p = math.exp(-lam), 0, 1.0
    while True:
        p *= rng.random()
        if p < limit:
            return k
        k += 1


def distance(sim, real):
    sim, real = sorted(sim), sorted(real)
    xs = sorted(set(sim) | set(real))
    ks = max(abs(bisect.bisect_right(sim, x) / len(sim) - bisect.bisect_right(real, x) / len(real))
             for x in xs)
    n = 2000
    qa = [sim[int(i / n * (len(sim) - 1))] for i in range(n)]
    qb = [real[int(i / n * (len(real) - 1))] for i in range(n)]
    iqr = real[int(0.75 * (len(real) - 1))] - real[int(0.25 * (len(real) - 1))]
    return ks + sum(abs(a - b) for a, b in zip(qa, qb)) / n / iqr


def fit(rows, k):
    rate = sum(r[k] for r in rows) / sum(r[0] for r in rows)
    real = [r[k] / max(r[0], 1) for r in rows]
    best = None
    for s in GRID:
        rng = random.Random(42)
        sim = [poisson(rng, rate * r[0] * math.exp(s * rng.gauss(0, 1) - s * s / 2)) / max(r[0], 1)
               for r in rows]
        d = distance(sim, real)
        if best is None or d < best[0]:
            best = (d, s)
    return best[1]


def main():
    rows = [tuple(map(int, line.split())) for p in sys.argv[1:] for line in open(p)]
    json.dump({"mismatch": fit(rows, 1), "indel": fit(rows, 2)}, sys.stdout)


if __name__ == "__main__":
    main()
