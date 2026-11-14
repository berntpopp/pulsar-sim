#!/usr/bin/env python3
"""H4b leave-one-out: pool per-run fits (equal weight per run) and patch a SCRATCH source copy.

    python3 -I h4b_loo.py <srcdir> [--hifi-err a.json b.json] [--hifi-qual q.json]
                          [--rna004-del a.json b.json] [--sr realism1.json realism2.json ...]

`--hifi-err` / `--rna004-del` take `fit_platform.py` JSONs (insertion rate, deletion-vs-homopolymer
curve), `--hifi-qual` a `fit_platform.py` JSON whose `quality` block was fitted on the pooled reads,
`--sr` `realism` JSONs whose REAL side (`ref_probs` of `indel_length_class`) is a training run.
Prints the pooled parameters as JSON. Experiment builds only: never run on the committed tree.
"""
import json
import re
import sys
from statistics import fmean


def load(paths):
    return [json.load(open(p)) for p in paths]


def hp_curve(fits):
    p = [fmean(f["p_del_by_hp_1_to_6plus"][k] for f in fits) for k in range(6)]
    return p[0], [round(x / p[0], 2) for x in p]


def sub(text, pattern, repl):
    new, n = re.subn(pattern, repl, text, count=1, flags=re.S)
    if n != 1:
        sys.exit(f"patch target not found: {pattern}")
    return new


def arr(xs):
    return "[" + ", ".join(str(x) for x in xs) + "]"


def main():
    src, opts, key = sys.argv[1], {}, None
    for a in sys.argv[2:]:
        if a.startswith("--"):
            key = a[2:]
            opts[key] = []
        else:
            opts[key].append(a)
    cfg, rg, ql = (f"{src}/crates/sim-core/src/{n}.rs" for n in ("config", "read_gen", "quality"))
    files = {p: open(p).read() for p in (cfg, rg, ql)}
    out = {}
    if "hifi-err" in opts:
        fits = load(opts["hifi-err"])
        p1, curve = hp_curve(fits)
        ins = fmean(f["ins_rate"] for f in fits)
        out["hifi"] = {"ins_rate": round(ins, 6), "del_rate_hp1": round(p1, 6), "hp_del": curve}
        files[cfg] = sub(files[cfg], r"cfg\.ins_rate = 0\.000_56;", f"cfg.ins_rate = {ins:.6f};")
        files[cfg] = sub(files[cfg], r"cfg\.del_rate = 0\.000_29;", f"cfg.del_rate = {p1:.6f};")
        files[rg] = sub(files[rg], r"const HIFI_HP_DEL: \[f64; 6\] = \[[^\]]*\];",
                        f"const HIFI_HP_DEL: [f64; 6] = {arr(curve)};")
    if "hifi-qual" in opts:
        q = load(opts["hifi-qual"])[0]["quality"]
        out["hifi_quality"] = q
        body = (f"const HIFI: QualityProfile = QualityProfile {{\n    quantiles: {arr(q['quantiles'])},\n"
                f"    offset: {arr(q['offset'])},\n    read_var: {q['read_var']},\n"
                f"    lag1: {q['lag1']},\n}};")
        files[ql] = sub(files[ql], r"const HIFI: QualityProfile = QualityProfile \{.*?\n\};", body)
    if "rna004-del" in opts:
        p1, curve = hp_curve(load(opts["rna004-del"]))
        out["rna004"] = {"del_rate_hp1": round(p1, 6), "hp_del": curve}
        files[cfg] = sub(files[cfg], r"Self::Rna004 => \[0\.0067, 0\.0031, 0\.0055,",
                         f"Self::Rna004 => [0.0067, 0.0031, {p1:.6f},")
        files[rg] = sub(files[rg], r"const RNA004_HP_DEL: \[f64; 6\] = \[[^\]]*\];",
                        f"const RNA004_HP_DEL: [f64; 6] = {arr(curve)};")
    if "sr" in opts:
        probs = [next(r["ref_probs"] for r in d["discrete"] if r["id"] == "indel_length_class")
                 for d in load(opts["sr"])]
        mean = [fmean(p[k] for p in probs) for k in range(4)]
        cdf = [round(100 * sum(mean[: k + 1])) for k in range(3)]
        out["sr_indel_len_cdf"] = cdf
        files[rg] = sub(files[rg], r"        _ => \[74, 88, 95\],",
                        f"        (ReadMode::Sr, _) => {arr(cdf)},\n        _ => [74, 88, 95],")
    for p, t in files.items():
        open(p, "w").write(t)
    json.dump(out, sys.stdout, indent=1)


if __name__ == "__main__":
    main()
