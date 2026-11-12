#!/usr/bin/env python3
"""H4c leave-one-out tables and gate verdicts (stdlib only).

    python3 -I scripts/cluster/h4c_loo_table.py <h4c raw dir> <h4b raw dir> > results/raw/H4c_loo_table.md

Rows: every `ont-drna` metric of every variant on each held-out run, the mean real-vs-real floor
(training runs vs the held-out run, H4b JSONs) and the H4b floor verdict. Then the pre-registered
H4c gate for each change against its parent, and the diagnostic Spearman correlations.
"""
import json
import os
import sys
from statistics import fmean

CHAIN = [("c2", "base"), ("c3b", "c2"), ("c3a", "c3b"), ("c1", "c3a"), ("c3bonly", "base")]
TARGET = {"c2": ["quality_last_10pct_cycles"], "c3b": ["mismatch_rate_per_read", "indel_rate_per_read"],
          "c3a": ["mismatch_rate_per_read", "indel_rate_per_read"],
          "c3bonly": ["mismatch_rate_per_read", "indel_rate_per_read"], "c1": ["read_length_bp"]}
FOLDS = {"1": ["loo_floor_ont-drna_2_vs_1", "loo_floor_ont-drna_U_vs_1"],
         "2": ["ont-drna_fit_vs_rna004_hg002_rep2", "loo_floor_ont-drna_U_vs_2"],
         "U": ["ont-drna_fit_vs_rna004_uhrr", "ont-drna_rna004_hg002_rep2_vs_rna004_uhrr"]}
NAMES = {"1": "HG002 rep1", "2": "HG002 rep2", "U": "UHRR"}


def rows(path):
    d = json.load(open(path))
    out = {r["id"]: (r["d_ks"], r["w1_iqr"]) for r in d["continuous"]}
    out.update({r["id"]: (r["jsd_bits"],) for r in d["discrete"]})
    return out


def fmt(v):
    return " / ".join(f"{x:.3f}" if len(v) == 2 else f"{x:.4f}" for x in v)


def passes(v, floor):
    lim = (0.10, 0.10) if len(v) == 2 else (0.02,)
    return all(x <= max(t, f) for x, t, f in zip(v, lim, floor))


def gate(res, child, parent):
    tg, why = TARGET[child], []
    mean = {(v, m): [fmean(c) for c in zip(*(res[v][f][m] for f in FOLDS))] for v in (child, parent)
            for m in res[child]["1"]}
    better = [m for m in tg if all(a < b for a, b in zip(mean[(child, m)], mean[(parent, m)]))]
    if not better:
        why.append("no target improves in both components")
    for m in tg:
        if any(a > b + 0.01 for a, b in zip(mean[(child, m)], mean[(parent, m)])) and m not in better:
            why.append(f"{m} worse by > 0.01")
        for f in FOLDS:
            if res[child][f][m][0] > res[parent][f][m][0] + 0.02:
                why.append(f"{m} fold {f} D_KS worse by > 0.02")
    for m in res[child]["1"]:
        tol = 0.02 if len(mean[(child, m)]) == 2 else 0.002
        if m not in tg and any(a > b + tol for a, b in zip(mean[(child, m)], mean[(parent, m)])):
            why.append(f"guard {m} worse")
    return ("ACCEPT" if not why else "REJECT: " + "; ".join(why)), mean


def main():
    raw, h4b = sys.argv[1], sys.argv[2]
    variants = [v for v in ("base", "c2", "c3b", "c3a", "c1", "c3bonly")
                if os.path.exists(os.path.join(raw, f"H4c_{v}_vs_1.json"))]
    res = {v: {f: rows(os.path.join(raw, f"H4c_{v}_vs_{f}.json")) for f in FOLDS} for v in variants}
    floor = {f: {m: [fmean(c) for c in zip(*(rows(os.path.join(h4b, f"H4b_{p}.json"))[m] for p in ps))]
                 for m in res["base"][f]} for f, ps in FOLDS.items()}
    print("| Held-out | Metric | " + " | ".join(variants) + " | Floor |")
    print("|---|---|" + "---:|" * (len(variants) + 1))
    for f in FOLDS:
        for m in res["base"][f]:
            cells = [fmt(res[v][f][m]) + ("" if passes(res[v][f][m], floor[f][m]) else " ✗") for v in variants]
            print(f"| {NAMES[f]} | `{m}` | " + " | ".join(cells) + f" | {fmt(floor[f][m])} |")
    print("\n✗ = outside max(threshold, floor).\n\nGate (3-fold means, child vs parent):\n")
    for child, parent in CHAIN:
        if child in res and parent in res:
            verdict, mean = gate(res, child, parent)
            tg = "; ".join(f"`{m}` {fmt(mean[(parent, m)])} -> {fmt(mean[(child, m)])}" for m in TARGET[child])
            print(f"- `{child}` vs `{parent}`: {tg}. **{verdict}**")
    print("\nPasses vs floor per variant: " + ", ".join(
        f"`{v}` {sum(passes(res[v][f][m], floor[f][m]) for f in FOLDS for m in res[v][f])}/"
        f"{sum(len(res[v][f]) for f in FOLDS)}" for v in variants))
    print("\nSpearman (sim; real rep1/rep2/UHRR in results/H4c_rna004.md):\n")
    for v in variants:
        p = os.path.join(raw, f"H4c_{v}_vs_1.diag.json")
        if os.path.exists(p):
            d = json.load(open(p))
            print(f"- `{v}`: {d['spearman']}, end-Q[0,10,20,30] "
                  f"{[d['mean_q_from_3p_end'][i] for i in (0, 10, 20, 30)]}")


if __name__ == "__main__":
    main()
