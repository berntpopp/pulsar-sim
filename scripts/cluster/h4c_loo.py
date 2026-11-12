#!/usr/bin/env python3
"""H4c leave-one-out: patch the RNA004 constants of a SCRATCH source export with a training fit.

    python3 -I h4c_loo.py <srcdir> <fit_platform q.json (edge 40)> <h4c_cov.py --km surv.json> \
                          <h4c_err_fit.py err.json>

Patches whichever of these the export contains (variants differ) and prints what it patched:
the `ONT_DRNA_RNA004` copula + `RNA004_EDGE` (quality.rs), `RNA004_ERR_SIGMA` and `RNA004_ERR_RHO`
(read_gen.rs), `RNA004_SURVIVAL_LN` (long_read.rs). Experiment builds only, never the committed tree.
"""
import json
import re
import sys


def arr(xs):
    return "[" + ", ".join(str(x) for x in xs) + "]"


def main():
    src, qpath, spath, epath = sys.argv[1:5]
    q, surv, sd = (json.load(open(p)) for p in (qpath, spath, epath))
    q = q["quality"]
    rho = max(-0.95, min(0.95, q["err_couple"] / sd["mismatch"]))
    profile = (f"const ONT_DRNA_RNA004: QualityProfile = QualityProfile {{\n    quantiles: "
               f"{arr(q['quantiles'])},\n    offset: {arr(q['offset'])},\n    read_var: {q['read_var']},\n"
               f"    lag1: {q['lag1']},\n    edge: Some(&RNA004_EDGE),\n}};")
    patches = {
        "quality": [
            (r"const ONT_DRNA_RNA004: QualityProfile = QualityProfile \{.*?\n\};", profile),
            (r"const RNA004_EDGE: \[\[f64; EDGE\]; 2\] = \[.*?\];",
             f"const RNA004_EDGE: [[f64; EDGE]; 2] = [{arr(q['head'])}, {arr(q['tail'])}];"),
        ],
        "read_gen": [
            (r"const RNA004_ERR_SIGMA: \(f64, f64\) = \([^)]*\);",
             f"const RNA004_ERR_SIGMA: (f64, f64) = ({sd['mismatch']}, {sd['indel']});"),
            (r"const RNA004_ERR_RHO: f64 = [^;]*;", f"const RNA004_ERR_RHO: f64 = {rho:.3f};"),
        ],
        "long_read": [
            (r"const RNA004_SURVIVAL_LN: \(f64, f64\) = \([^)]*\);",
             f"const RNA004_SURVIVAL_LN: (f64, f64) = ({surv['mu']}, {surv['sigma']});"),
        ],
    }
    done = []
    for name, subs in patches.items():
        path = f"{src}/crates/sim-core/src/{name}.rs"
        text = open(path).read()
        if name == "quality" and "RNA004_EDGE" not in text:
            continue  # pre-C2 copula: keep the committed profile
        for pattern, repl in subs:
            text, n = re.subn(pattern, lambda _: repl, text, count=1, flags=re.S)
            if n:
                done.append(pattern.split(":")[0].replace("const ", ""))
        open(path, "w").write(text)
    if "RNA004_EDGE" in open(f"{src}/crates/sim-core/src/quality.rs").read() and len(done) < 2:
        sys.exit("quality patch incomplete")
    json.dump({"patched": done, "quality": q, "sd": sd, "rho": round(rho, 3), "survival": surv},
              sys.stdout, indent=1)


if __name__ == "__main__":
    main()
