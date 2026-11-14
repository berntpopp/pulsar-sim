#!/usr/bin/env python3
"""H14: score every junction-caller setting (h14_jcal.SETTINGS) on one simulated cohort.

    [H14_RUST=<h14-rust-arm binary>] python3 -I h14_sim.py <setup_dir> <align_dir> <out_prefix> [threads]

Truth from `<setup>/sim/` (pulsar-sim), calls from `<align_dir>/<sample>.fraser.tsv`. Writes
`<out_prefix>.json` (metrics per setting) and `<out_prefix>.events.tsv` (one row per private event,
one 0/1 column per setting) so sets can be pooled. Event found = one of its novel junctions called in
its carrier (as h7c_events.py). A call is truth-associated if it is an event junction in its carrier or
lies in a gene with a truth private event / cohort splicing outlier of that sample; the rest are false.
"""
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import h14_jcal as jc  # noqa: E402
from h7c_events import event_junctions, genes_at, gtf_models, private_events, tsv  # noqa: E402

JBINS = [0.05, 0.1, 0.15, 0.3, np.inf]
SBINS = [0, 5, 10, 30, 100, np.inf]
JUNCTION_KINDS = {"EXON_SKIP", "A5SS", "A3SS", "READTHROUGH_CHIMERA"}
RUST = [(0.1, 0.1), (0.05, 0.1), (0.1, 0.05)]  # (min ΔJ, max FDR); (0.1, 0.1) = PULSAR default


def truth_jaccard(sim, events):
    """Truth-count intron Jaccard (split reads only) of each event's best novel junction."""
    cache = {}
    for e in events:
        if e["sample"] not in cache:
            tj = tsv(sim / e["sample"] / "truth_junctions.tsv")
            cache[e["sample"]] = (tj.groupby(["chrom", "intron_start_0b"]).read_count.sum(),
                                  tj.groupby(["chrom", "intron_end_0b"]).read_count.sum())
        don, acc = cache[e["sample"]]
        e["truth_j"] = max((n / max(don.get((e["chrom"], a), 0) + acc.get((e["chrom"], b), 0) - n, 1)
                            for (a, b), n in e["junctions"].items()), default=0.0)


def label_cells(cells, key, events, spans, assoc_genes):
    """cells.key / .sample, .pos (event novel junction in its carrier) and .assoc (truth-associated)."""
    pos = {(e["sample"], e["chrom"], a, b) for e in events for a, b in e["junctions"]}
    gcache = {}
    assoc = []
    for s, c, a, b in key:
        if (c, a, b) not in gcache:
            gcache[(c, a, b)] = genes_at(spans, c, a, b)
        assoc.append((s, c, a, b) in pos or any((s, g) in assoc_genes for g in gcache[(c, a, b)]))
    cells["key"] = key
    cells["pos"] = [k in pos for k in key]
    cells["assoc"] = assoc
    cells["sample"] = [k[0] for k in key]
    return pos


def average_precision(sc, pos, assoc, n_pos):
    keep = np.isfinite(sc) & (pos | ~assoc)
    order = np.argsort(-sc[keep], kind="stable")
    hit = pos[keep][order]
    if n_pos == 0:
        return None
    prec = np.cumsum(hit) / np.arange(1, len(hit) + 1)
    return float((prec * hit).sum() / n_pos)


def recall_table(ev, col, by):
    return {str(k): dict(n=int(len(g)), found=int(g[col].sum())) for k, g in ev.groupby(by, observed=False)}


def evaluate(cells, ev, samples, n_pos, col, call, sc, eff=None):
    """Metrics of one setting: `call` mask and ranking score `sc` over `cells`."""
    called = set(cells.key[call])
    ev[col] = [int(any((e.sample, e.chrom, a, b) in called for a, b in e.junctions)) for e in ev.itertuples()]
    ctrl = [x for x in samples if x.startswith("CTRL")]
    false = cells[call & ~cells.assoc.to_numpy()].groupby("sample").size().reindex(ctrl, fill_value=0)
    jk = ev[ev.kind.isin(JUNCTION_KINDS)]
    return dict(calls=int(call.sum()), precision=float(cells.assoc[call].mean()) if call.any() else None,
                false_per_control_mean=float(false.mean()), false_per_control_max=int(false.max()),
                eff_min_delta_absent=eff, ap=average_precision(sc, cells.pos.to_numpy(), cells.assoc.to_numpy(), n_pos),
                recall_junction_kinds_J_ge_0_1=dict(n=int((jk.truth_j >= 0.1).sum()),
                                                    found=int(jk[jk.truth_j >= 0.1][col].sum())),
                by_kind=recall_table(ev, col, "kind"), by_truth_j=recall_table(ev, col, "jbin"),
                by_support=recall_table(ev, col, "sbin"))


def rust_arm(binary, paths, samples, out, label):
    """PULSAR splicing::recompute_cohort_beta_binomial (h14-rust-arm), emitted at ΔJ >= 0.05, FDR <= 0.1."""
    lst = Path(f"{out}.rust_paths.txt")
    lst.write_text("".join(f"{p}\n" for p in paths))
    tsv_out = Path(f"{out}.rust.tsv")
    with open(tsv_out, "w") as fh:
        subprocess.run([binary, str(lst), str(min(d for d, _ in RUST)), str(max(q for _, q in RUST))],
                       stdout=fh, check=True)
    r = pd.read_csv(tsv_out, sep="\t", comment="#")
    label(r, list(zip(r.si.map(dict(enumerate(samples))), r.chrom, r.a, r.b)))
    return r


def main(argv):
    setup, align, out = Path(argv[0]), Path(argv[1]), argv[2]
    threads = int(argv[3]) if len(argv) > 3 else 8
    sim = setup / "sim"
    samples = [s for s in tsv(sim / "cohort/samples.tsv").sample_id if (align / f"{s}.fraser.tsv").exists()]
    events = [e for e in private_events(sim) if e["sample"] in samples]
    spans, introns, _ = gtf_models(sim / "cohort/transcripts.gtf", {e["parent"] for e in events})
    event_junctions(sim, events, introns)
    truth_jaccard(sim, events)
    so = tsv(sim / "cohort/truth_splicing_outliers.tsv")
    assoc_genes = {(r.sample_id, r.gene_id) for r in so.itertuples()} | {(e["sample"], e["gene"]) for e in events}
    paths = [align / f"{s}.fraser.tsv" for s in samples]
    cells, junctions, _ = jc.cohort_cells(paths, threads=threads)
    j = junctions.iloc[cells.jid.to_numpy()]
    pos = label_cells(cells, list(zip(cells.si.map(dict(enumerate(samples))), j.chrom, j.a, j.b)),
                      events, spans, assoc_genes)
    ev = pd.DataFrame([dict(sample=e["sample"], event_id=e["event_id"], kind=e["label"], chrom=e["chrom"],
                            junctions=sorted(e["junctions"]), truth_j=round(e["truth_j"], 4),
                            support=sum(e["junctions"].values())) for e in events])
    ev["jbin"] = pd.cut(ev.truth_j, [0] + JBINS, right=False)
    ev["sbin"] = pd.cut(ev.support, SBINS, right=False)
    res = {"setup": str(setup), "align": str(align), "samples": len(samples), "events": len(events),
           "candidate_cells": len(cells), "settings": {}}
    for s in jc.SETTINGS:
        eff = max(jc.MIN_DELTA, s[1] * s[2]) if s[0] == "floor" else None
        res["settings"][jc.name(s)] = evaluate(cells, ev, samples, len(pos), jc.name(s),
                                               jc.call_mask(cells, s).to_numpy(), jc.score(cells, s), eff)
    if os.environ.get("H14_RUST"):  # PULSAR Rust screen arm (AP over its emitted superset only)
        r = rust_arm(os.environ["H14_RUST"], paths, samples, out,
                     lambda df, key: label_cells(df, key, events, spans, assoc_genes))
        for d, q in RUST:
            call = ((r.delta.abs() >= d) & (r.padj <= q)).to_numpy()
            sc = np.where(r.delta.abs() >= d, -np.log10(np.maximum(r.p, 1e-300)), -np.inf)
            res["settings"][f"rust_d{d}_q{q}"] = evaluate(r, ev, samples, len(pos), f"rust_d{d}_q{q}", call, sc)
    ev.drop(columns=["junctions"]).to_csv(f"{out}.events.tsv", sep="\t", index=False)
    Path(f"{out}.json").write_text(json.dumps(res, indent=1, default=float))
    cur = res["settings"][jc.name(jc.CURRENT)]
    print(json.dumps({k: cur[k] for k in ("calls", "precision", "false_per_control_mean", "ap")}, default=float))


if __name__ == "__main__":
    main(sys.argv[1:])
