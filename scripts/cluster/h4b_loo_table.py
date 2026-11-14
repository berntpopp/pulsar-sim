#!/usr/bin/env python3
"""H4b leave-one-out table from the `realism` JSONs of h4_validate.sh and h4b_loo.sh (stdlib only).

    python3 -I scripts/cluster/h4b_loo_table.py results/raw > results/raw/H4b_loo_table.md

Per fold: distance of the CURRENT model (HG002-only fit) and of the LOO model (fitted on the other
runs) to the held-out run, and the real-vs-real floor (mean distance of the training runs to it).
"""
import json
import os
import sys
from statistics import fmean

# fold: (mode, held-out label, baseline JSON, LOO JSON, [floor JSONs: training run vs held-out])
FOLDS = [
    ("hifi", "HG002", "hifi_sim_vs_fit", "loo_B1_hifi_vs_H", ["loo_floor_hifi_S_vs_H", "loo_floor_hifi_U_vs_H"]),
    ("hifi", "SCRI", "hifi_sim_vs_kinnex_scri_heart", "loo_B2_hifi_vs_S",
     ["hifi_fit_vs_kinnex_scri_heart", "loo_floor_hifi_U_vs_S"]),
    ("hifi", "UHRR", "hifi_sim_vs_kinnex_uhrr", "loo_B3_hifi_vs_U",
     ["hifi_fit_vs_kinnex_uhrr", "hifi_kinnex_scri_heart_vs_kinnex_uhrr"]),
    ("hifi", "SCRI (qual: Q40 run only)", "hifi_sim_vs_kinnex_scri_heart", "loo_B4_hifi_vs_S",
     ["hifi_fit_vs_kinnex_scri_heart", "loo_floor_hifi_U_vs_S"]),
    ("hifi", "UHRR (qual: Q40 run only)", "hifi_sim_vs_kinnex_uhrr", "loo_B5_hifi_vs_U",
     ["hifi_fit_vs_kinnex_uhrr", "hifi_kinnex_scri_heart_vs_kinnex_uhrr"]),
    ("ont-drna", "HG002 rep1", "ont-drna_sim_vs_fit", "loo_B1_ont-drna_vs_1",
     ["loo_floor_ont-drna_2_vs_1", "loo_floor_ont-drna_U_vs_1"]),
    ("ont-drna", "HG002 rep2", "ont-drna_sim_vs_rna004_hg002_rep2", "loo_B2_ont-drna_vs_2",
     ["ont-drna_fit_vs_rna004_hg002_rep2", "loo_floor_ont-drna_U_vs_2"]),
    ("ont-drna", "UHRR", "ont-drna_sim_vs_rna004_uhrr", "loo_B3_ont-drna_vs_U",
     ["ont-drna_fit_vs_rna004_uhrr", "ont-drna_rna004_hg002_rep2_vs_rna004_uhrr"]),
]
SR = ["ERR188383", "ERR188428", "ERR188454", "ERR204916"]
for b, held in zip(("B1", "B2", "B3", "B4"), SR):
    base = "sr_sim_vs_fit" if held == SR[0] else f"sr_sim_vs_{held}"
    floors = [f"loo_floor_sr_{o}_vs_{held}" if o != SR[0] else f"sr_fit_vs_{held}"
              for o in SR if o != held]
    FOLDS.append(("sr", held, base, f"loo_{b}_sr_vs_{held}", floors))
METRICS = {
    "hifi": ["quality_r1", "quality_first_10pct_cycles", "quality_last_10pct_cycles",
             "indel_rate_per_read", "indel_length_class"],
    "ont-drna": ["indel_rate_per_read", "indel_length_class"],
    "sr": ["indel_length_class"],
}


def metric(raw, name, mid):
    d = json.load(open(os.path.join(raw, f"H4b_{name}.json")))
    for r in d["continuous"]:
        if r["id"] == mid:
            return (r["d_ks"], r["w1_iqr"])
    return next((r["jsd_bits"],) for r in d["discrete"] if r["id"] == mid)


def fmt(v):
    return " / ".join(f"{x:.3f}" if len(v) == 2 else f"{x:.4f}" for x in v)


def main():
    raw = sys.argv[1]
    agg = {}
    print("| Mode | Held-out run | Metric | Current (HG002-only) | LOO (other runs) | Floor (mean real-vs-real) |")
    print("|---|---|---|---:|---:|---:|")
    for mode, held, base, loo, floors in FOLDS:
        for mid in METRICS[mode]:
            b, l = metric(raw, base, mid), metric(raw, loo, mid)
            fl = [fmean(c) for c in zip(*(metric(raw, f, mid) for f in floors))]
            print(f"| `{mode}` | {held} | `{mid}` | {fmt(b)} | {fmt(l)} | {fmt(fl)} |")
            if "only" not in held:
                agg.setdefault((mode, mid), []).append((b, l, fl))
    print("\nMean over folds (current vs LOO vs floor):\n")
    for (mode, mid), rows in agg.items():
        mean = [tuple(fmean(c) for c in zip(*(r[i] for r in rows))) for i in range(3)]
        print(f"- `{mode}` `{mid}`: {fmt(mean[0])} vs {fmt(mean[1])} (floor {fmt(mean[2])})")


if __name__ == "__main__":
    main()
