#!/usr/bin/env python3
"""Compare realism of variants vs baseline `pulsar` per test run (H4b gate cells, strict cells, extras)."""
# H13b: realism of variant builds vs baseline per held-out run (H4b-gate and no-threshold cells, extras).
#   python3 -I simbench_cmp.py <simbench_dir> <sim,sim,...> <plat,plat,...>
import json, os, sys
sys.path.insert(0, sys.argv[1] + "/scripts")
import simbench_metrics as M
B = sys.argv[1]; sims = sys.argv[2].split(","); plats = sys.argv[3].split(",")
TESTS = {"sr": ("ERR188383", ["ERR188052"]), "cdna": ("cdna_train", ["cdna_test"]), "drna": ("rna004_train", ["rna004_hek", "rna004_uhrr"]), "hifi": ("hifi_train", ["hifi_test"])}
def cells(r):
    o = {}
    for m in r.get("continuous", []): o[m["id"]] = ("c", m["d_ks"], m["w1_iqr"])
    for m in r.get("discrete", []): o[m["id"]] = ("d", m["jsd_bits"], None)
    return o
def ok(c, f, slack):
    t = (0.10 if c[0] == "c" else 0.02) if slack else 0
    return c[1] <= max(t, f[1]) and (c[0] == "d" or c[2] <= max(t, f[2]))
for p in plats:
    train, tests = TESTS[p]
    for t in tests:
        R = f"{B}/realism/{p}"
        fl = cells(json.load(open(f"{R}/real_{train}_vs_{t}.json")))
        real = json.load(open(f"{R}/real_{t}.metrics.json"))
        print(f"\n## {p} vs {t}")
        rows = {}
        for s in sims:
            fn = f"{R}/{s}_vs_{t}.json"
            if not os.path.exists(fn): continue
            c = cells(json.load(open(fn)))
            g = sum(ok(c[m], fl[m], True) for m in fl if m in c); st = sum(ok(c[m], fl[m], False) for m in fl if m in c)
            ex = M.compare(json.load(open(f"{R}/{s}.metrics.json")), real) if os.path.exists(f"{R}/{s}.metrics.json") else {}
            rows[s] = (g, st, len(fl), c, ex)
        print("sim | gate | strict | " + " | ".join(fl))
        for s, (g, st, n, c, ex) in rows.items():
            print(f"{s} | {g}/{n} | {st}/{n} | " + " | ".join((f"{c[m][1]:.3f}/{c[m][2]:.3f}" if c[m][0]=="c" else f"{c[m][1]:.4f}") if m in c else "-" for m in fl))
        keys = ["region_jsd", "jx_annot_jsd", "overhang_jsd", "gc_jsd", "genebody_jsd", "txcov_jsd", "sim_intronic", "sim_unannot_jx", "sim_genebody_3p_5p"]
        print("extras: real intronic %.3f unannot %.3f" % (M.frac(real["region"], "intronic"), M.frac(real["jx_annot"], "unannotated")))
        for s, (g, st, n, c, ex) in rows.items():
            print(s, " ".join(f"{k}={ex.get(k) or 0:.4f}" for k in keys))
