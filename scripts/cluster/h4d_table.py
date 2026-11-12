#!/usr/bin/env python3
"""H4d `sr` leave-one-out tables from the `realism` JSONs of h4d_loo.sh (stdlib only).

    python3 -I scripts/cluster/h4d_table.py <h4d_out>/raw > results/raw/H4d_table.md

Per held-out run and metric: each arm's distance (mean over seeds), the floor (mean real-vs-real
distance of the three training runs to the held-out run), and the H4b gate
`d <= max(threshold, floor)` on every component. Then the pre-registered H4d comparisons.
"""
import json
import os
import sys
from statistics import fmean

RUNS = ["ERR188383", "ERR188428", "ERR188454", "ERR204916"]
ARMS = ["base", "expr", "model", "full"]
SEEDS = [42, 43, 44]
METRICS = ["quality_r1", "quality_r2", "quality_first_10pct_cycles", "quality_last_10pct_cycles",
           "read_length_bp", "unspliced_tlen_bp", "indel_length_class", "soft_clipped_read",
           "spliced_read", "junction_motif", "mismatches_per_read"]
# change: (metrics, candidate arm, reference arm)
CHANGES = {
    "C1 per-cycle quality": (METRICS[:4], "model", "base"),
    "C2 homopolymer slippage": (["indel_length_class"], "full", "expr"),
    "C3 LOO expression table": (["spliced_read", "junction_motif", "unspliced_tlen_bp"], "expr", "base"),
}


def metric(raw, tag, mid):
    d = json.load(open(os.path.join(raw, f"{tag}.json")))
    for r in d["continuous"]:
        if r["id"] == mid:
            return (r["d_ks"], r["w1_iqr"])
    return next(((r["jsd_bits"],) for r in d["discrete"] if r["id"] == mid), None)


def mean_vec(vs):
    return tuple(fmean(c) for c in zip(*vs))


def passes(v, floor):
    thr = (0.10, 0.10) if len(v) == 2 else (0.02,)
    return all(x <= max(t, f) for x, t, f in zip(v, thr, floor))


def fmt(v):
    return " / ".join(f"{x:.3f}" if len(v) == 2 else f"{x:.4f}" for x in v)


def main():
    raw = sys.argv[1]
    cell = {}
    print("| Held-out | Metric | " + " | ".join(ARMS) + " | Floor |")
    print("|---|---|" + "---:|" * (len(ARMS) + 1))
    for held in RUNS:
        for mid in METRICS:
            fl = mean_vec([metric(raw, f"floor_{o}_vs_{held}", mid) for o in RUNS if o != held])
            row = []
            for arm in ARMS:
                v = mean_vec([metric(raw, f"{arm}_{held}_{s}", mid) for s in SEEDS])
                cell[(held, mid, arm)] = (v, fl)
                row.append(fmt(v) + (" P" if passes(v, fl) else ""))
            print(f"| {held} | `{mid}` | " + " | ".join(row) + f" | {fmt(fl)} |")
    print("\nH4b-gate passes over the four held-out runs (`P` above):\n")
    for mid in METRICS:
        n = {arm: sum(passes(*cell[(h, mid, arm)]) for h in RUNS) for arm in ARMS}
        print(f"- `{mid}`: " + ", ".join(f"{a} {n[a]}/4" for a in ARMS))
    print("\nPre-registered comparisons (first component; folds won = candidate < reference):\n")
    for name, (mids, cand, ref) in CHANGES.items():
        for mid in mids:
            c = [cell[(h, mid, cand)][0] for h in RUNS]
            r = [cell[(h, mid, ref)][0] for h in RUNS]
            won = sum(a[0] < b[0] for a, b in zip(c, r))
            print(f"- {name}, `{mid}`: {cand} {fmt(mean_vec(c))} vs {ref} {fmt(mean_vec(r))}; "
                  f"folds won {won}/4")


if __name__ == "__main__":
    main()
