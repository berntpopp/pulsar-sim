#!/usr/bin/env python3
"""H12: expression-outlier callers on one simulated cohort -- null calibration and recall/precision by effect.

    python3 -I h12_expr_eval.py <cohort dir> <counts: truth|<align dir>> [--outrider <pulsar bin> <template genes.tsv> <work dir>]

<cohort dir>/cohort holds the pulsar-sim truth. `truth` scores the truth counts; an align dir scores
PULSAR `<sample>.genes.tsv` raw fragments. Callers: the h7c_events.py LOO caller and, with --outrider,
PULSAR `pulsar outrider` (its own TPM input: truth counts are turned into genes tables with the
template's exonic lengths). Calibration: P(p < a) / a over (sample, gene) pairs without an injected
outlier or private event. Prints JSON.
"""
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import h7c_events as H  # noqa: E402

ALPHAS = (1e-2, 1e-3, 1e-4)


def load(cohort, src):
    samples = list(H.tsv(cohort / "cohort/samples.tsv").sample_id)
    truth = H.tsv(cohort / "cohort/truth_counts.tsv").set_index("gene_id")[samples]
    if src == "truth":
        return samples, truth
    pul = {s: H.tsv(Path(src) / f"{s}.genes.tsv").set_index("gene_id").raw_fragments for s in samples}
    return samples, pd.DataFrame(pul).reindex(truth.index).fillna(0)


def outrider_p(counts, samples, binary, template, work):
    """p-values (genes x samples, NaN = untested) and calls of `pulsar outrider` on TPM from `counts`."""
    work.mkdir(parents=True, exist_ok=True)
    t = H.tsv(template).set_index("gene_id")
    counts = counts.loc[counts.index.intersection(t.index)]
    t = t.loc[counts.index]
    rate = counts.div(t.exonic_length.clip(lower=1), axis=0)
    tpm = rate / rate.sum() * 1e6
    args = []
    for s in samples:
        g = t[["gene_name", "chrom", "strand"]].assign(raw_fragments=counts[s].astype(int), tpm=tpm[s],
                                                        ase_padj_fdr=1.0)
        g.reset_index().to_csv(work / f"{s}.genes.tsv", sep="\t", index=False)
        args.append(f"{s}={work / f'{s}.genes.tsv'}")
    out = {}
    for name, flags in (("all", ["--max-fdr", "1", "--min-abs-log2fc", "0"]), ("calls", [])):
        timer = ["/usr/bin/time", "-v", "-o", str(work / f"{name}.time")] if Path("/usr/bin/time").exists() else []
        subprocess.run([*timer, binary, "outrider", *flags, "-o", str(work / f"{name}.tsv"), *args], check=True)
        out[name] = H.tsv(work / f"{name}.tsv")
    p = out["all"].pivot_table(index="gene_id", columns="sample", values="p_value").reindex(columns=samples)
    calls = {(r.sample, r.gene_id) for r in out["calls"].itertuples()}
    return p, calls


def resources(path):
    """Wall seconds and peak RSS (GB) of one `pulsar outrider` run from `time -v`."""
    if not path.exists():
        return {}
    t = dict(line.strip().rsplit(": ", 1) for line in path.read_text().splitlines() if ": " in line)
    h, m, sec = (["0"] + t["Elapsed (wall clock) time (h:mm:ss or m:ss)"].split(":"))[-3:]
    return {"wall_s": int(h) * 3600 + int(m) * 60 + float(sec),
            "peak_rss_gb": int(t["Maximum resident set size (kbytes)"]) / 1e6}


def calibration(p, genes, samples, excluded):
    null = np.array([[(s, g) not in excluded for s in samples] for g in genes])
    v = p[null & ~np.isnan(p)]
    return {f"{a:g}": round(float((v < a).mean() / a), 3) for a in ALPHAS} | {"n_null": int(v.size)}


def score(calls, eo, events):
    truth = {(r.sample_id, r.gene_id) for r in eo.itertuples()}
    sc = H.outlier_score(calls, truth, events)
    sc["by_effect"] = H.recall_by_effect(eo, calls) if len(eo) else {}
    return sc


def main():
    cohort, src = Path(sys.argv[1]), sys.argv[2]
    samples, counts = load(cohort, src)
    eo = H.tsv(cohort / "cohort/truth_expression_outliers.tsv")
    ev_path = cohort / "cohort/truth_event_expression.tsv"
    events = {(r.sample_id, r.gene_id) for r in H.tsv(ev_path).itertuples()} if ev_path.exists() else set()
    excluded = {(r.sample_id, r.gene_id) for r in eo.itertuples()} | events
    res = {"cohort": str(cohort), "counts": src, "samples": len(samples), "n_injected": len(eo)}
    truth = {(r.sample_id, r.gene_id) for r in eo.itertuples()}
    c = counts[counts.median(axis=1) >= 10]
    t, p_t, p_nb = H.loo_tests(c.to_numpy(float))
    p_pool = H.stratified_null_p(t, np.log2(c.to_numpy(float) + 1))
    for name, p in (("loo", p_pool), ("loo_modt", p_t), ("loo_nb", p_nb)):
        calls = {}
        for j, sname in enumerate(samples):
            adj = H.stats.false_discovery_control(p[:, j])
            calls |= {(sname, c.index[g]): adj[g] for g in np.nonzero(adj < 0.05)[0]}
        score_p = -np.log10(np.maximum(p, 1e-300)) * np.sign(t)  # rank by p, sign irrelevant for AP
        res[name] = score(calls, eo, events) | {
            "calibration": calibration(p, c.index, samples, excluded),
            "average_precision": H.average_precision(c.index, np.abs(score_p), samples, truth)}
    if "--outrider" in sys.argv:
        i = sys.argv.index("--outrider")
        po, ocalls = outrider_p(counts, samples, sys.argv[i + 1], sys.argv[i + 2], Path(sys.argv[i + 3]))
        res["outrider"] = score(ocalls, eo, events) | resources(Path(sys.argv[i + 3]) / "calls.time") | {
            "calibration": calibration(po.to_numpy(), po.index, samples, excluded), "tested_genes": len(po)}
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
