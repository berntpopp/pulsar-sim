#!/usr/bin/env python3
"""H22 metrics and gates 2-5 (experiments/HYPOTHESES.md H22).

    python3 -I h22_eval.py <rrna dir> <confound dir> <geno dir> <out.json>

Single-sample (H20 split): stats/{real,sim}_*.json (h20_libprep.py stats), scans/*.json (h22_loci.py scan),
fit/loci.json (train top-20 bins). Cohort: qc_<arm>/, dups_<arm>/, aln_<arm>/*.fraser.tsv (D, Crep) of this
dir; real eval and arm C from the H21 confound dir (real junction calls only as the stored eval/h21.json summary).
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
import h14_jcal as jc  # noqa: E402
import h20_libprep as h20  # noqa: E402
from h21_eval import compare, summary  # noqa: E402

TRAIN, TEST = ["HG00285", "HG00380", "HG00180", "NA12399"], ["NA20758", "HG00315", "HG00123", "NA19117"]
SEEDS = [42, 43, 44, 45]


def load(p):
    return json.loads(Path(p).read_text())


def single(r):
    top = set(load(r / "fit/loci.json")["top_bins"])

    def top_share(scan):
        s = load(scan)
        return sum(v[2] for b, v in s["bins"].items() if b in top) / max(s["ge5"], 1)

    out = {}
    for j in TEST:
        real = load(r / f"stats/real_{j}.json")
        hr = h20.size_hist(real["dup"])
        row = {"real": {"s2": hr[1], "ge5": sum(hr[4:]), "top20": top_share(r / f"scans/real_{j}.json"),
                        "dup_frac": real["dup"]["dup_frac"]}}
        for arm in ("before", "after"):
            runs = [load(r / f"stats/sim_{arm}_{s}.json") for s in SEEDS]
            hs = [float(np.mean(x)) for x in zip(*(h20.size_hist(x["dup"]) for x in runs))]
            row[arm] = {"s2": hs[1], "ge5": sum(hs[4:]),
                        "top20": float(np.mean([top_share(r / f"scans/sim_{arm}_{s}.json") for s in SEEDS])),
                        "dup_frac": float(np.mean([x["dup"]["dup_frac"] for x in runs])),
                        "set_size_jsd": float(np.mean([h20.compare(x, real)["set_size_jsd"] for x in runs]))}
            a = row[arm]
            a["g2"] = 0.67 <= a["ge5"] / row["real"]["ge5"] <= 1.5 and abs(a["s2"] - row["real"]["s2"]) <= 0.02
            a["g3"] = abs(a["top20"] - row["real"]["top20"]) <= 0.15
        out[j] = row
    return out


def junction_calls(d, ids):
    cells, _, _ = jc.cohort_cells([d / f"{i}.fraser.tsv" for i in ids], threads=8)
    call = cells[jc.call_mask(cells, jc.CHOSEN)]
    return pd.Series([ids[s] for s in call.si]).value_counts().reindex(ids, fill_value=0)


def cohort(r, c, g):
    ids = (g / "prep/eval_ids.txt").read_text().split()
    qc = {a: pd.DataFrame([load(d / f"{i}.json") for i in ids], index=ids)
          for a, d in (("real", c / "qc_eval"), ("C", c / "qc_C"), ("D", r / "qc_D"), ("Crep", r / "qc_Crep"))
          if d.exists()}
    res = {"qc": {a: {m: summary(q[m]) for m in q} for a, q in qc.items()},
           "qc_compare": {m: {a: compare(qc[a][m], qc["real"][m], 1e-4 if m != "n" else 0.0)
                              for a in qc if a != "real"} for m in ("rrna", "n", "mt", "intronic", "bias3")}}
    real_j = load(c / "eval/h21.json")["calls"]["real"]["junction"]
    res["junction"] = {"real": real_j}
    for arm in ("D", "Crep"):
        if not (r / f"aln_{arm}").exists():
            continue
        j = junction_calls(r / f"aln_{arm}", ids)
        tsv = pd.read_csv(r / f"sim_{arm}/out/cohort/samples.tsv", sep="\t").set_index("genotype_sample")
        res["junction"][arm] = summary(j)
        res["junction"][arm]["ratios"] = {k: res["junction"][arm][k] / real_j[k] for k in ("mean", "median", "p90")}
        top = j.sort_values(ascending=False).head(5)
        res["junction"][arm]["top"] = [{"ind": i, "calls": int(v), **{k: tsv.loc[i, k] for k in tsv.columns
                                        if k in ("sample_id", "technical_row", "pre_mrna_fraction", "mt_share")},
                                        **{m: float(qc[arm].loc[i, m]) for m in qc[arm]}} for i, v in top.items()]
        res["junction"][arm]["spearman_qc"] = {m: float(stats.spearmanr(j, qc[arm][m])[0]) for m in qc[arm]}
    dups = {a: pd.DataFrame([load(d / f"{i}.json") for i in ids])
            for a, d in (("real", c / "dups_eval"), ("C", c / "dups_C"), ("D", r / "dups_D")) if d.exists()}
    res["dups_median"] = {a: d[["share_in_sets_2", "share_in_sets_ge5", "ge5_share_on_chrM"]].median().to_dict()
                          for a, d in dups.items()}
    return res


def gates(single_res, coh):
    g2 = sum(single_res[j]["after"]["g2"] for j in TEST) >= 3
    g3 = sum(single_res[j]["after"]["g3"] for j in TEST) >= 3
    qc = coh["qc_compare"]
    ok = lambda m: qc[m]["D"]["ks"] <= 0.25 and all(0.75 <= x <= 1.33 for x in qc[m]["D"]["ratios"])  # noqa: E731
    g4 = ok("rrna") and ok("n") and qc["rrna"]["D"]["ks"] < qc["rrna"]["C"]["ks"]
    jd = coh["junction"].get("D", {})
    g5 = bool(jd) and all(0.67 <= v <= 1.5 for v in jd["ratios"].values()) and jd["max"] <= 2 * coh["junction"]["real"]["max"]
    return {"g2": g2, "g3": g3, "g4_rrna": ok("rrna"), "g4_n": ok("n"), "g4": g4, "g5": g5}


def main(a):
    r, c, g, out = Path(a[0]), Path(a[1]), Path(a[2]), Path(a[3])
    res = {"single": single(r), "cohort": cohort(r, c, g)}
    res["gates"] = gates(res["single"], res["cohort"])
    out.write_text(json.dumps(res, indent=1, default=float))
    print(json.dumps(res, indent=1, default=float))


if __name__ == "__main__":
    main(sys.argv[1:])
