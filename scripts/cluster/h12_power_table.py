#!/usr/bin/env python3
"""Summarise the H12 power study (h12_power.sh JSON) as markdown tables (mean over seeds).

    python3 -I h12_power_table.py <power dir>
"""
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

CALLERS = {"outrider": "PULSAR outrider", "loo": "Python stratified", "loo_modt": "per-gene modt",
           "loo_nb": "per-gene NB"}
TRACERS = ["tracer_z3", "tracer_z5", "tracer_z8", "tracer_z12", "tracer_z20"]


def load(d):
    out = defaultdict(list)
    for f in sorted(Path(d).glob("*_n*_s*.json")):
        if f.name.endswith(".tmp.json"):
            continue
        kind, n, _ = f.stem.split("_")
        out[(kind, int(n[1:]))].append(json.loads(f.read_text()))
    return out


def m(vals, fmt="{:.2f}"):
    v = [x for x in vals if x is not None]
    return fmt.format(np.mean(v)) if v else "-"


def main():
    runs = load(sys.argv[1])
    ns = sorted({n for _, n in runs})
    for key, name in CALLERS.items():
        print(f"\n**{name}** (mean of seeds)\n")
        print("| n | null calls / sample | null P(p<a)/a 1e-2 / 1e-3 / 1e-4 | precision | AP | "
              + " | ".join(t.replace("tracer_", "recall ") for t in TRACERS) + " | wall s | peak GB |")
        print("|" + "---|" * (9 + len(TRACERS) - 2))
        for n in ns:
            null, inj = runs.get(("null", n), []), runs.get(("inj", n), [])
            cal = [m([r[key]["calibration"][a] for r in null]) for a in ("0.01", "0.001", "0.0001")]
            calls = m([r[key]["calls"] / r["samples"] for r in null], "{:.2f}")
            prec = m([r[key]["precision"] if r[key]["calls"] else None for r in inj])
            ap = m([r[key].get("average_precision") for r in inj])
            rec = [m([r[key]["by_effect"].get(t, {}).get("recall") for r in inj]) for t in TRACERS]
            wall = m([r[key].get("wall_s") for r in inj], "{:.0f}")
            rss = m([r[key].get("peak_rss_gb") for r in inj], "{:.1f}")
            print(f"| {n} | {calls} | {' / '.join(cal)} | {prec} | {ap} | " + " | ".join(rec) + f" | {wall} | {rss} |")


if __name__ == "__main__":
    main()
