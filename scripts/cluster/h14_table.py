#!/usr/bin/env python3
"""H14: markdown tables from h14_sim.py outputs.

    python3 -I h14_table.py <out_prefix> [<out_prefix> ...]

One table per prefix (calls, false calls per control, precision, AP, recall), then, if several prefixes are
given, event recall pooled over them (from the .events.tsv files) by kind and truth-J bin.
"""
import json
import sys

import pandas as pd

JK = {"EXON_SKIP", "A5SS", "A3SS", "READTHROUGH_CHIMERA"}


def frac(d):
    return f"{d['found']}/{d['n']}"


def one(prefix):
    r = json.load(open(f"{prefix}.json"))
    print(f"\n#### `{prefix.rsplit('/', 1)[-1]}` ({r['samples']} samples, {r['events']} events)\n")
    print("| setting | min ΔJ (absent) | calls | false/control mean (max) | precision | AP | recall J>=0.1 (jx kinds) |")
    print("|---|---|---|---|---|---|---|")
    for k, v in r["settings"].items():
        eff = v["eff_min_delta_absent"]
        print(f"| {k} | {'' if eff is None else f'{eff:.3f}'} | {v['calls']} | {v['false_per_control_mean']:.1f} "
              f"({v['false_per_control_max']}) | {v['precision'] or 0:.4f} | {v['ap'] or 0:.4f} | "
              f"{frac(v['recall_junction_kinds_J_ge_0_1'])} |")


def pooled(prefixes):
    ev = pd.concat([pd.read_csv(f"{p}.events.tsv", sep="\t").assign(set=p.rsplit("/", 1)[-1]) for p in prefixes])
    cols = [c for c in ev.columns if c.startswith(("floor_", "bb_", "mle", "rust_"))]
    ev = ev[ev.kind.isin(JK)]
    print(f"\n#### Pooled junction-kind events ({len(ev)}) over {', '.join(sorted(set(ev.set)))}\n")
    groups = [("J>=0.1", ev.truth_j >= 0.1)] + [(f"J {b}", ev.jbin == b) for b in sorted(ev.jbin.unique())] + \
             [(k, ev.kind == k) for k in sorted(JK)]
    print("| setting | " + " | ".join(g for g, _ in groups) + " |")
    print("|---|" + "---|" * len(groups))
    for c in cols:
        print(f"| {c} | " + " | ".join(f"{int(ev[m][c].sum())}/{int(m.sum())}" for _, m in groups) + " |")


if __name__ == "__main__":
    for p in sys.argv[1:]:
        one(p)
    if len(sys.argv) > 2:
        pooled(sys.argv[1:])
