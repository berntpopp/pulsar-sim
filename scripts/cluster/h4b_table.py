#!/usr/bin/env python3
"""H4b three-way tables from `realism` JSONs written by scripts/cluster/h4_validate.sh (stdlib only).

    python3 -I scripts/cluster/h4b_table.py results/raw > results/raw/H4b_tables.md

For each new sample: d(sim, fit), d(sim, new) and the real-vs-real floor d(fit, new). A metric passes
if d(sim, new) <= max(threshold, d(fit, new)) on every component (KS and W1/IQR 0.10, JSD 0.02 bits).
"""
import glob
import json
import os
import sys

THR = {"d_ks": 0.10, "w1_iqr": 0.10, "jsd_bits": 0.02}


def rows(path):
    d = json.load(open(path))
    out = {r["id"]: (r, ("d_ks", "w1_iqr")) for r in d["continuous"]}
    out.update({r["id"]: (r, ("jsd_bits",)) for r in d["discrete"]})
    return out


def gate(sim_new, fit_new, keys):
    return all(sim_new[k] <= max(THR[k], fit_new[k]) for k in keys)


def fmt(r, keys):
    return " / ".join(f"{r[k]:.3f}" if k != "jsd_bits" else f"{r[k]:.4f}" for k in keys)


def main():
    raw = sys.argv[1]
    flags = {}
    for mode in ("ont-drna", "hifi", "sr"):
        fit_path = os.path.join(raw, f"H4b_{mode}_sim_vs_fit.json")
        if not os.path.exists(fit_path):
            continue
        sim_fit = rows(fit_path)
        news = sorted(p.split(f"H4b_{mode}_sim_vs_")[1][:-5]
                      for p in glob.glob(os.path.join(raw, f"H4b_{mode}_sim_vs_*.json"))
                      if not p.endswith("_sim_vs_fit.json"))
        for new in news:
            sim_new = rows(os.path.join(raw, f"H4b_{mode}_sim_vs_{new}.json"))
            fit_new = rows(os.path.join(raw, f"H4b_{mode}_fit_vs_{new}.json"))
            npass = 0
            print(f"\n### `{mode}` vs `{new}`\n")
            print("| Metric | Median fit / new / sim | d(sim, fit) | d(sim, new) | d(fit, new) floor | Gate |")
            print("|---|---|---:|---:|---:|---|")
            for mid, (sn, keys) in sim_new.items():
                fn, sf = fit_new[mid][0], sim_fit[mid][0]
                ok = gate(sn, fn, keys)
                npass += ok
                in_fit = all(sf[k] <= THR[k] for k in keys)
                flags.setdefault((mode, mid), []).append((in_fit, ok))
                # fit_vs_new JSON: reference = new sample, "sim" side = fit sample
                meds = (f"{fn['sim_median']:.4g} / {sn['ref_median']:.4g} / {sn['sim_median']:.4g}"
                        if "ref_median" in sn else "")
                print(f"| `{mid}` | {meds} | {fmt(sf, keys)} | {fmt(sn, keys)} | {fmt(fn, keys)} | "
                      f"{'`PASS`' if ok else '`FAIL`'} |")
            print(f"\n{npass}/{len(sim_new)} metrics within max(threshold, real-vs-real floor).")
    print("\n### Overfit flags (passes H4 threshold on the fit sample, fails H4b on >= half of new samples)\n")
    for (mode, mid), res in sorted(flags.items()):
        fails = sum(not ok for _, ok in res)
        if res[0][0] and 2 * fails >= len(res):
            print(f"- `{mode}` `{mid}`: fails {fails}/{len(res)} new samples")


if __name__ == "__main__":
    main()
