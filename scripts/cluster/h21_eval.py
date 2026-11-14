#!/usr/bin/env python3
"""H21 metrics and gates (experiments/HYPOTHESES.md H21 gates 2-5).

    python3 -I h21_eval.py <confound dir> <geno dir> <gencode.gtf> <pulsar v0.19.0> <out.json>

Arms: real (held-out H16 80, `real_eval/`), fit (real fit set, floor only, `real_fit/`), B (before: H16 sim-G design,
`aln_B/`), C (after: + technical_tsv, fitted depth, eqtl_winners_curse, `aln_C/`). QC from qc_<arm>/<ind>.json.
"""
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
import h14_jcal as jc  # noqa: E402
import h16_eval as h16  # noqa: E402

DIRS = {"real": ("real_eval", "qc_eval"), "fit": ("real_fit", "qc_fit"), "B": ("aln_B", "qc_B"), "C": ("aln_C", "qc_C")}
QC = ["bias3", "rrna", "mt", "intronic", "n"]
PSEUDO = {"rrna": 1e-4, "mt": 1e-4, "intronic": 1e-4, "bias3": 0.0, "n": 0.0}


def compare(x, y, pseudo=0.0):
    """KS D and p10/p50/p90 ratios of x over y (with `pseudo` added to both)."""
    q = [0.1, 0.5, 0.9]
    qx, qy = np.quantile(x, q) + pseudo, np.quantile(y, q) + pseudo
    return {"ks": float(stats.ks_2samp(x, y).statistic), "ratios": [float(v) for v in qx / np.maximum(qy, 1e-300)],
            "mean_ratio": float((np.mean(x) + pseudo) / max(np.mean(y) + pseudo, 1e-300))}


def summary(v):
    v = np.asarray(v, float)
    return {"mean": float(v.mean()), "p10": float(np.quantile(v, 0.1)), "median": float(np.median(v)),
            "p90": float(np.quantile(v, 0.9)), "max": float(v.max())}


def calls(c, ids, arm, pulsar, work):
    d = c / DIRS[arm][0]
    out = work / f"outrider_{arm}.tsv"
    subprocess.run([pulsar, "outrider", "-o", str(out), *[f"{i}={d / f'{i}.genes.tsv'}" for i in ids]], check=True)
    o = pd.read_csv(out, sep="\t")["sample"].value_counts().reindex(ids, fill_value=0)
    cells, _, _ = jc.cohort_cells([d / f"{i}.fraser.tsv" for i in ids], threads=8)
    call = cells[jc.call_mask(cells, jc.CHOSEN)]
    j = pd.Series([ids[s] for s in call.si]).value_counts().reindex(ids, fill_value=0)
    return pd.DataFrame({"outrider": o, "junction": j})


def eqtl(c, g, ids):
    qtl = pd.read_csv(c / "sim_B/out/cohort/truth_qtl.tsv", sep="\t")
    qtl = qtl.rename(columns={f"CTRL_{k + 1:02d}": i for k, i in enumerate(ids)})
    cnt = {}
    for arm in ("real", "B", "C"):
        m = {i: pd.read_csv(c / DIRS[arm][0] / f"{i}.genes.tsv", sep="\t", usecols=["gene_id", "raw_fragments"])
             .set_index("gene_id").raw_fragments for i in ids}
        cnt[arm] = pd.DataFrame(m).fillna(0)
    norm = {a: cnt[a] / h16.size_factors(cnt[a]) for a in cnt}
    est = {a: {} for a in cnt}
    for _, r in qtl[qtl.kind == "eqtl"].drop_duplicates("gene_id").iterrows():
        gt = np.array([[int(x) for x in r[i].split("|")] for i in ids])
        dose = gt.sum(axis=1)
        if r.gene_id not in cnt["real"].index or (dose > 0).sum() < 5 or (dose == 0).sum() < 5:
            continue
        if cnt["real"].loc[r.gene_id].mean() < 10:
            continue
        for a in cnt:
            if r.gene_id in norm[a].index:
                est[a][r.gene_id] = h16.fit_afc(np.log(norm[a].loc[r.gene_id].to_numpy() + 0.5), gt)
    e = pd.DataFrame(est).dropna()
    med = {a: float(e[a].abs().median()) for a in e}
    return {"egenes_tested": int(len(e)), "median_abs": med,
            "ratio_C_real": med["C"] / med["real"], "ratio_B_real": med["B"] / med["real"],
            "spearman_C_real": float(stats.spearmanr(e.C, e.real)[0]),
            "spearman_B_real": float(stats.spearmanr(e.B, e.real)[0])}


def gates(res):
    qc, cl, eq = res["qc_compare"], res["calls_compare"], res["eqtl"]
    inb = lambda v, lo, hi: all(lo <= x <= hi for x in v)  # noqa: E731
    g2 = {m: qc[m]["C"]["ks"] <= 0.25 and inb(qc[m]["C"]["ratios"], 0.75, 1.33)
          and (m == "n" or qc[m]["C"]["ks"] < qc[m]["B"]["ks"]) for m in QC}
    j, o = cl["junction"], cl["outrider"]
    g3 = (inb([j["C"]["mean_ratio"], *j["C"]["ratios"][1:]], 0.67, 1.5) and j["C"]["ks"] <= 0.25
          and j["C"]["ks"] < j["B"]["ks"])
    g4 = inb([o["C"]["mean_ratio"], o["C"]["ratios"][2]], 0.5, 2.0) and o["C"]["ks"] <= o["B"]["ks"] + 0.05
    g5 = 0.8 <= eq["ratio_C_real"] <= 1.25 and eq["spearman_C_real"] >= 0.5
    return {"g2_per_metric": g2, "g2": all(g2.values()), "g3": bool(g3), "g4": bool(g4), "g5": bool(g5)}


def main(a):
    c, g, _gtf, pulsar, out = Path(a[0]), Path(a[1]), a[2], a[3], Path(a[4])
    out.parent.mkdir(parents=True, exist_ok=True)
    ids = {"fit": (c / "prep/fit_ids.txt").read_text().split()}
    ids.update({k: (g / "prep/eval_ids.txt").read_text().split() for k in ("real", "B", "C")})
    qc = {arm: pd.DataFrame([json.loads((c / DIRS[arm][1] / f"{i}.json").read_text()) for i in ids[arm]],
                            index=ids[arm]) for arm in DIRS}
    res = {"qc": {arm: {m: summary(qc[arm][m]) for m in QC} for arm in DIRS}}
    res["qc_compare"] = {m: {arm: compare(qc[arm][m], qc["real"][m], PSEUDO[m]) for arm in ("fit", "B", "C")}
                         for m in QC}
    cl = {arm: calls(c, ids[arm], arm, pulsar, out.parent) for arm in DIRS}
    res["calls"] = {arm: {k: summary(cl[arm][k]) for k in ("outrider", "junction")} for arm in DIRS}
    res["calls_compare"] = {k: {arm: compare(cl[arm][k], cl["real"][k]) for arm in ("fit", "B", "C")}
                            for k in ("outrider", "junction")}
    res["junction_vs_qc_spearman"] = {arm: {m: float(stats.spearmanr(cl[arm].junction, qc[arm][m])[0]) for m in QC}
                                      for arm in DIRS}
    res["eqtl"] = eqtl(c, g, ids["real"])
    res["gates"] = gates(res)
    out.write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main(sys.argv[1:])
