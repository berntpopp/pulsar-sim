#!/usr/bin/env python3
"""H14 Amendment 4/4b: callers compared at matched operating points on one tested-cell universe U.

    python3 -I h14_matched.py sim  <setup_dir> <align_dir> <out_prefix> <rust_bin> <variants> [threads]
    python3 -I h14_matched.py real <samples.tsv> <align_dir> <rare_dir> <dbscsnv> <rust_dir> <variants> <out> [threads]
    python3 -I h14_matched.py lists <samples.tsv> <align_dir> <out_dir>      # Rust path lists (primary + MAGE swaps)
    python3 -I h14_matched.py selftest

U = Python candidate cells (h14_jcal.cohort_cells). Callers: `bb` (moment BB p), `mle1` (p_mle1), and Rust variants
(`h14-rust-ablate`, switches per variant, see VARIANTS). Each ranks U by its p (ties: larger |ΔJ| first, then input
order); U cells a caller does not emit get p = 1. Simulated: recall at matched false calls per control, AP. Real:
top K per run, cohort-wide top T, RR / replication. See results/H14_junction_threshold.md, Amendment 4/4b.
"""
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import h14_jcal as jc  # noqa: E402

VARIANTS = {  # name -> h14-rust-ablate switches
    "rust": "default", "q0": "q=0", "q2": "q=2", "qN": "q=N", "noloo": "loo=0", "rhoM": "rhoM=1", "cov3": "cov=3",
    "muP": "mu=1", "q0muP": "q=0,mu=1", "H": "rhoM=1,mask=1,q=N", "mle1R": "q=0,loo=0,rhoM=1,cov=3,mu=1",
    "mle1Rb": "q=4,loo=0,rhoM=1,cov=3", "mle1Rmask": "q=0,loo=0,rhoM=1,cov=3,mu=1,mask=1",
    "rhoMmask": "rhoM=1,mask=1",
    "Hg": "rhoM=1,mask=1,q=N,gate=0", "g0nl": "gate=0,loo=0",  # Amendment 4c, exploratory
}
F_GRID = (1, 2, 5, 10, 20)
K_GRID = (5, 10, 20, 50)
R_GRID = (5, 10, 20)
EMIT = {"sim": (0.1, 0.1), "real": (0.1, 0.01)}  # (keep_p, print_p)


# ---------- Rust runs and U mapping ----------

def run_rust(binary, paths_file, switches, out_tsv, mode, basis_paths=None):
    keep_p, print_p = EMIT[mode]
    cmd = [binary, str(paths_file), switches, str(keep_p), str(print_p)] + ([str(basis_paths)] if basis_paths else [])
    with open(out_tsv, "w") as fh:
        subprocess.run(cmd, stdout=fh, check=True)


def read_rust(path):
    with open(path) as fh:
        meta = fh.readline().strip("# \n")
        tps = np.array(fh.readline().split("=", 1)[1].split(","), dtype=np.int64)
    r = pd.read_csv(path, sep="\t", comment="#", dtype={"chrom": str})
    return r, meta, tps


def jkey(chrom, a, b):
    c = pd.Series(chrom).map(jc.CHROMS).fillna(0).to_numpy(np.int64)
    a, b = np.asarray(a, np.int64), np.asarray(b, np.int64)
    return (c << 56) | (np.minimum(a, b) << 28) | np.maximum(a, b)


def junction_keys(junctions):
    return jkey(junctions.chrom, junctions.a, junctions.b)


def rust_on_cells(r, cells, jkeys, si_map):
    """Rust p for every U cell (1.0 if not emitted); strands collapse to the smaller p. si_map: Rust si -> cell si."""
    k = jkey(r.chrom, r.a, r.b)
    pos = np.clip(np.searchsorted(jkeys, k), 0, len(jkeys) - 1)
    ok = jkeys[pos] == k
    d = pd.DataFrame({"jid": pos[ok], "si": si_map[r.si.to_numpy()[ok]], "rp": r.p.to_numpy()[ok]})
    d = d[d.si >= 0].groupby(["jid", "si"]).rp.min()
    idx = pd.MultiIndex.from_arrays([cells.jid.to_numpy(), cells.si.to_numpy()])
    return d.reindex(idx).fillna(1.0).to_numpy()


def rust_default_calls(r, jkeys, si_map, padj="padj"):
    """Rust calls at its own operating point (BH FDR <= 0.1, |ΔJ| >= 0.1) as (jid, si, delta), junctions in U's set."""
    c = r[(r[padj] <= 0.1) & (r.delta.abs() >= 0.1)]
    k = jkey(c.chrom, c.a, c.b)
    pos = np.clip(np.searchsorted(jkeys, k), 0, len(jkeys) - 1)
    ok = (jkeys[pos] == k) & (si_map[c.si.to_numpy()] >= 0)
    out = pd.DataFrame({"jid": pos[ok], "si": si_map[c.si.to_numpy()[ok]], "delta": c.delta.to_numpy()[ok],
                        "p": c.p.to_numpy()[ok]})
    return out.sort_values("p").drop_duplicates(["jid", "si"]), int((~ok).sum())


def rank_order(p, delta):
    """Cell order for one caller: p ascending, then |ΔJ| descending, then input order."""
    return np.lexsort((np.arange(len(p)), -np.abs(delta), p))


# ---------- simulated cohorts ----------

def sim_main(setup, align, out, binary, variants, threads=8):
    import h14_sim as hs  # noqa: PLC0415
    from h7c_events import event_junctions, gtf_models, private_events, tsv  # noqa: PLC0415
    setup, align, sim = Path(setup), Path(align), Path(setup) / "sim"
    samples = [s for s in tsv(sim / "cohort/samples.tsv").sample_id if (align / f"{s}.fraser.tsv").exists()]
    sub = Path(f"{out}.samples.txt")  # optional subset (controls subsampled), one sample id per line
    if sub.exists():
        keep = set(sub.read_text().split())
        samples = [s for s in samples if s in keep]
    events = [e for e in private_events(sim) if e["sample"] in samples]
    spans, introns, _ = gtf_models(sim / "cohort/transcripts.gtf", {e["parent"] for e in events})
    event_junctions(sim, events, introns)
    hs.truth_jaccard(sim, events)
    so = tsv(sim / "cohort/truth_splicing_outliers.tsv")
    assoc_genes = {(r.sample_id, r.gene_id) for r in so.itertuples()} | {(e["sample"], e["gene"]) for e in events}
    paths = [align / f"{s}.fraser.tsv" for s in samples]
    cells, junctions, m_tests = jc.cohort_cells(paths, threads=threads)
    j = junctions.iloc[cells.jid.to_numpy()]
    lab = lambda df, key: hs.label_cells(df, key, events, spans, assoc_genes)  # noqa: E731
    pos = lab(cells, list(zip(cells.si.map(dict(enumerate(samples))), j.chrom, j.a, j.b)))
    ev = pd.DataFrame([dict(sample=e["sample"], event_id=e["event_id"], kind=e["label"], truth_j=round(e["truth_j"], 4),
                            support=sum(e["junctions"].values()),
                            keys=[(e["sample"], e["chrom"], a, b) for a, b in e["junctions"]]) for e in events])
    jkeys = junction_keys(junctions)
    lst = Path(f"{out}.paths.txt")
    lst.write_text("".join(f"{p}\n" for p in paths))
    ps = {"bb": cells.p.to_numpy(), "mle1": cells.p_mle1.to_numpy()}
    res = {"setup": str(setup), "align": str(align), "samples": len(samples), "events": len(events),
           "U_cells": len(cells), "positives": len(pos), "callers": {}}
    rust_calls = {}
    for v in variants:
        tsv_out = Path(f"{out}.{v}.tsv")
        if not tsv_out.exists():
            run_rust(binary, lst, VARIANTS[v], tsv_out, "sim")
        r, meta, _ = read_rust(tsv_out)
        ps[v] = rust_on_cells(r, cells, jkeys, np.arange(len(samples)))
        res.setdefault("rust_meta", {})[v] = meta
        for scope, col in (("", "padj"), ("_bhs", "padj_s")):  # own operating point, all emitted cells
            c = r[(r[col] <= 0.1) & (r.delta.abs() >= 0.1)].sort_values("p").drop_duplicates(["si", "chrom", "a", "b"])
            lab(c, list(zip(c.si.map(dict(enumerate(samples))), c.chrom, c.a, c.b)))
            rust_calls[v + scope] = c
    ctrl = np.array([s.startswith("CTRL") for s in samples])
    is_false = ~cells.assoc.to_numpy() & ctrl[cells.si.to_numpy()]
    n_ctrl = max(int(ctrl.sum()), 1)
    found = {}
    for name, p in ps.items():
        o = rank_order(p, cells.delta.to_numpy())
        cum_f = np.cumsum(is_false[o]) / n_ctrl
        n_test = int((p < 1).sum())
        rk = np.empty(len(o)); rk[o] = np.arange(len(o))  # noqa: E702
        rr = {"ap": hs.average_precision(-rk, cells.pos.to_numpy(), cells.assoc.to_numpy(), len(pos)),
              "tested_in_U": n_test}
        for f in F_GRID:
            n_sel = min(int(np.searchsorted(cum_f, f, side="right")), n_test)
            sel = set(cells.key.to_numpy()[o[:n_sel]])
            found[f"{name}@F{f}"] = [int(any(k in sel for k in ks)) for ks in ev["keys"]]
            rr[f"F{f}"] = dict(calls=n_sel, false_per_control=float(cum_f[n_sel - 1]) if n_sel else 0.0)
        res["callers"][name] = rr
    for name, s in (("bb", jc.CHOSEN), ("mle1", ("mle1", 0.05, None, 3))):
        found[f"{name}@default"] = default_found(cells[jc.call_mask(cells, s).to_numpy()], ev)
        res["callers"][name]["default"] = default_stats(cells[jc.call_mask(cells, s).to_numpy()], samples)
    for name, c in rust_calls.items():
        found[f"{name}@default"] = default_found(c, ev)
        res["callers"].setdefault(name, {})["default"] = default_stats(c, samples)
    evo = pd.concat([ev.drop(columns=["keys"]), pd.DataFrame(found)], axis=1)
    evo.to_csv(f"{out}.events.tsv", sep="\t", index=False)
    jk = evo[evo.kind.isin(hs.JUNCTION_KINDS)]
    for col in found:
        name, op = col.split("@")
        res["callers"].setdefault(name, {}).setdefault(op, {}).update(
            recall_J_ge_0_1=f"{int(jk[jk.truth_j >= 0.1][col].sum())}/{int((jk.truth_j >= 0.1).sum())}",
            recall_J_010_015=f"{int(jk[(jk.truth_j >= 0.1) & (jk.truth_j < 0.15)][col].sum())}/"
                             f"{int(((jk.truth_j >= 0.1) & (jk.truth_j < 0.15)).sum())}")
    Path(f"{out}.json").write_text(json.dumps(res, indent=1, default=float))


def default_found(c, ev):
    called = set(c.key)
    return [int(any(k in called for k in ks)) for ks in ev["keys"]]


def default_stats(c, samples):
    ctrl = [s for s in samples if s.startswith("CTRL")]
    false = c[~c.assoc.to_numpy()].groupby("sample").size().reindex(ctrl, fill_value=0)
    return dict(calls=len(c), false_per_control=float(false.mean()) if len(ctrl) else None)


# ---------- real cohorts ----------

def path_lists(samples, align, out_dir):
    """Rust path lists per study: primary runs (Python reference order) and MAGE swap cohorts 2, 3."""
    import h14_real as hr  # noqa: PLC0415
    s = hr.load_samples(samples)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    for study, st in s.groupby("cohort"):
        st = st.reset_index(drop=True)
        prim = st[st.primary]
        runs = st.groupby("ind").sample_id.apply(list)
        (out_dir / f"{study}_primary.txt").write_text("".join(f"{align}/{x}.fraser.tsv\n" for x in prim.sample_id))
        for r in (2, 3):
            ids = [runs[i][r - 1] if len(runs[i]) >= r else x for i, x in zip(prim.ind, prim.sample_id)]
            if ids != list(prim.sample_id):
                (out_dir / f"{study}_swap{r}.txt").write_text("".join(f"{align}/{x}.fraser.tsv\n" for x in ids))


def run_study_depth(st, align, rare, threads):
    """h14_real.run_study plus junction depth (median denominator over primary runs) and per-run tested counts by
    depth fine bin (for depth-decile strata)."""
    paths = [Path(align) / f"{x}.fraser.tsv" for x in st.sample_id]
    import h14_real as hr  # noqa: PLC0415
    h = {"tested": [], "jmed": [], "fine": np.zeros((len(st), 400), np.int64)}
    prim = st.primary.to_numpy()

    def on_junctions(junctions):
        cp = hr.carrier_pairs(junctions, rare)
        cols = st.reset_index(drop=True).reset_index().rename(columns={"index": "col"})[["col", "ind"]]
        h["cp"] = cp.merge(cols, on="ind")

    def on_chunk(j0, nj, nbb):
        cp = h["cp"]
        sel = cp[(cp.jid >= j0) & (cp.jid < j0 + nj)]
        h["tested"].append(sel[nbb[sel.jid.to_numpy() - j0, sel.col.to_numpy()] >= 3])
        jm = np.median(nbb[:, prim], axis=1)
        h["jmed"].append(jm)
        fb = fine_bin(jm)
        r, c = np.nonzero(nbb >= 3)
        np.add.at(h["fine"], (c, fb[r]), 1)

    cells, junctions, m_tests = jc.cohort_cells(paths, ref=prim, threads=threads, on_chunk=on_chunk,
                                                on_junctions=on_junctions)
    return cells, junctions, m_tests, pd.concat(h["tested"], ignore_index=True), np.concatenate(h["jmed"]), h["fine"]


def fine_bin(x):
    return np.clip((np.log1p(x) * 40).astype(int), 0, 399)


def decile_map(fine):
    """Fine depth bin -> decile of tested cells (primary runs pooled)."""
    tot = fine.sum(0)
    cum = np.cumsum(tot) / max(tot.sum(), 1)
    return np.minimum((cum * 10 - 1e-9).astype(int), 9).clip(0)


def budgets(cells, p, st, k_grid, totals):
    """Selections per budget: {name: DataFrame(jid, si, delta)}. Top K per run (all runs), and cohort-wide top T over
    primary runs (replicate runs use the T-th p as their cut)."""
    o = rank_order(p, cells.delta.to_numpy())
    oc = cells.iloc[o].assign(pp=p[o])
    oc = oc[oc.pp < 1]
    out = {}
    rk = oc.groupby("si").cumcount().to_numpy()
    for k in k_grid:
        out[f"top{k}"] = oc[rk < k][["jid", "si", "delta"]]
    prim = st.primary.to_numpy()
    pc = oc[prim[oc.si.to_numpy()]]
    for name, t in totals.items():
        t = int(t)
        if t <= 0:
            continue
        cut = pc.pp.iloc[min(t, len(pc)) - 1] if len(pc) else 0
        sel_p = pc.iloc[:t]
        rep = oc[~prim[oc.si.to_numpy()] & (oc.pp <= cut)]
        out[name] = pd.concat([sel_p, rep])[["jid", "si", "delta"]]
    return out


def boot_rr(per, inds, rng_seed):
    import h14_real as hr  # noqa: PLC0415
    rng = np.random.default_rng(rng_seed)
    idx = per.ind.map({k: i for i, k in enumerate(inds)}).to_numpy()
    return np.array([hr.mh_rr(per, rng.multinomial(len(inds), np.full(len(inds), 1 / len(inds)))[idx])
                     for _ in range(hr.BOOT)])


def depth_counts(called, tested, m_fine, st, jdec, dmap):
    """Per (primary run, depth decile) counts for the ±20 bp class with strata study x superpop x decile."""
    t = tested
    hit = set(zip(called.jid, called.si))
    t = t.assign(dec=jdec[t.jid.to_numpy()], hit=[k in hit for k in zip(t.jid, t.col)])
    a1 = t[t.hit].groupby(["col", "dec"]).size()
    a_all = t.groupby(["col", "dec"]).size()
    n1 = called.assign(dec=jdec[called.jid.to_numpy()]).groupby(["si", "dec"]).size()
    n1.index.names = ["col", "dec"]
    m = pd.DataFrame(m_fine).T.groupby(dmap).sum().T.stack()  # (col, dec) tested cells
    m.index.names = ["col", "dec"]
    df = pd.DataFrame({"n1": n1, "a1": a1, "a_all": a_all, "m": m}).fillna(0)
    df = df.reset_index()
    df = df[st.primary.to_numpy()[df.col.to_numpy()]]
    df["n0"], df["a0"] = df.m - df.n1, df.a_all - df.a1
    strat = (st.cohort + "_" + st.superpop.fillna("NA")).to_numpy()
    df["stratum"] = strat[df.col.to_numpy()] + "_d" + df.dec.astype(int).astype(str)
    df["ind"] = st.ind.to_numpy()[df.col.to_numpy()]
    return df


def real_main(samples, align, rare_dir, dbsc, rust_dir, variants, out, threads=16):
    import h14_real as hr  # noqa: PLC0415
    s = hr.load_samples(samples)
    rare = hr.load_rare(rare_dir, dbsc)
    pairs = hr.replicate_pairs(s)
    rep_ids = {x for v in pairs.values() for a, b in v for x in [a, *b]}
    per_study, meta = {}, {}
    for study, st in s.groupby("cohort"):
        st = st.reset_index(drop=True)
        cells, junctions, m_tests, tested, jmed, fine = run_study_depth(st, align, rare, threads)
        jkeys = junction_keys(junctions)
        dmap = decile_map(fine[st.primary.to_numpy()])
        jdec = dmap[fine_bin(jmed)]
        ps = {"bb": cells.p.to_numpy(), "mle1": cells.p_mle1.to_numpy()}
        defaults = {"bb": cells[jc.call_mask(cells, jc.CHOSEN).to_numpy()],
                    "mle1": cells[jc.call_mask(cells, ("mle1", 0.05, None, 3)).to_numpy()]}
        prim_idx = np.flatnonzero(st.primary.to_numpy())
        for v in variants:
            pv = np.ones(len(cells))
            for tag in ("primary", "swap2", "swap3"):
                f = Path(rust_dir) / f"{v}_{study}_{tag}.tsv"
                lst = Path(rust_dir) / f"{study}_{tag}.txt"
                if not f.exists() or not lst.exists():
                    continue
                ids = [Path(x).name.removesuffix(".fraser.tsv") for x in lst.read_text().split()]
                col = pd.Series(st.index, index=st.sample_id)[ids].to_numpy()
                si_map = col if tag == "primary" else np.where(st.primary.to_numpy()[col], -1, col)
                r, m_, _ = read_rust(f)
                meta[f"{v}_{study}_{tag}"] = m_
                pr = rust_on_cells(r, cells, jkeys, si_map)
                pv = np.minimum(pv, pr) if tag != "primary" else pr * 1.0
                for scope, padj in (("", "padj"), ("_bhs", "padj_s")):
                    c, dropped = rust_default_calls(r, jkeys, si_map, padj)
                    meta[f"{v}{scope}_{study}_{tag}_calls_outside_U_junctions"] = dropped
                    defaults[v + scope] = pd.concat([defaults.get(v + scope, c.iloc[:0]), c])
            ps[v] = pv
        del prim_idx
        totals = {f"cw{r}": r * int(st.primary.sum()) for r in R_GRID}
        prim = st.primary.to_numpy()
        totals["T_rust"] = int(prim[defaults["rust"].si.to_numpy()].sum()) if "rust" in defaults else 0
        totals["T_mle1"] = int(prim[defaults["mle1"].si.to_numpy()].sum())
        sel = {}
        for name, p in ps.items():
            for b, c in budgets(cells, p, st, K_GRID, totals).items():
                sel[(name, b)] = c
        for name, c in defaults.items():
            sel[(name, "default")] = c
        rep_cols = [i for i, x in enumerate(st.sample_id) if x in rep_ids]
        jk = (junctions.chrom + ":" + junctions.a.astype(str) + "-" + junctions.b.astype(str)).to_numpy()
        summ = {}
        for key, call in sel.items():
            n = call.groupby("si").size().reindex(range(len(st)), fill_value=0).to_numpy()
            summ[key] = dict(n_calls=n[prim], reps=hr.calls_by_sample(call, st, jk, rep_cols),
                             enr={c: hr.per_sample_counts(call, tested, m_tests, st, b) for c, b in hr.CLASSES.items()},
                             depth=depth_counts(call, tested[(tested.bits & 1) > 0], fine, st, jdec, dmap))
        per_study[study] = (st, summ, totals)
        del cells, tested
    inds = sorted(s.ind.unique())
    res = {"meta": meta, "totals": {k: v[2] for k, v in per_study.items()}, "results": {}}
    keys = sorted(set.intersection(*(set(v[1]) for v in per_study.values())))
    boots = {}
    for key in keys:
        r = res["results"][f"{key[0]}|{key[1]}"] = {}
        for study, (st, summ, _) in per_study.items():
            r[f"null_{study}"] = hr.null_stats(summ[key]["n_calls"])
        for c in hr.CLASSES:
            per = pd.concat([v[1][key]["enr"][c] for v in per_study.values()])
            r[f"enr_{c}"] = hr.enrichment(per, inds)
            if c == "pm20":
                boots[key] = boot_rr(per, inds, hr.SEED)
        dep = pd.concat([v[1][key]["depth"] for v in per_study.values()])
        r["enr_pm20_depth"] = hr.enrichment(dep, inds)
        reps = {k: v for _, summ, _ in per_study.values() for k, v in summ[key]["reps"].items()}
        r["replication"] = {k: hr.replication(reps, v, np.random.default_rng(hr.SEED)) for k, v in pairs.items()}
    for key in keys:  # paired bootstrap ratio vs mle1 at the same budget
        ref = boots.get(("mle1", key[1]))
        if ref is not None:
            ratio = boots[key] / ref
            lo, hi = np.nanpercentile(ratio, [2.5, 97.5])
            res["results"][f"{key[0]}|{key[1]}"]["rr_ratio_vs_mle1"] = dict(lo=float(lo), hi=float(hi))
    Path(f"{out}.json").write_text(json.dumps(res, indent=1, default=float))


def selftest():
    cells = pd.DataFrame({"jid": [0, 0, 1, 2], "si": [0, 1, 0, 1], "delta": [0.2, -0.3, 0.15, 0.4]})
    jk = np.array([5, 9, 12], np.int64)
    p = np.array([0.01, 0.01, 1.0, 1e-5])
    o = rank_order(p, cells.delta.to_numpy())
    assert list(o) == [3, 1, 0, 2], o
    st = pd.DataFrame({"primary": [True, True]})
    b = budgets(cells, p, st, (1,), {"cw": 2})
    assert sorted(map(tuple, b["top1"][["jid", "si"]].to_numpy())) == [(0, 0), (2, 1)], b
    assert len(b["cw"]) == 2 and set(b["cw"].jid) == {2, 0}, b
    r = pd.DataFrame({"chrom": ["chr1", "chr1"], "a": [10, 10], "b": [20, 20], "si": [0, 0], "p": [0.5, 0.2]})
    ck = jkey(["chr1"], [10], [20])
    cells2 = pd.DataFrame({"jid": [0, 0], "si": [0, 1]})
    got = rust_on_cells(r, cells2, ck, np.array([0]))
    assert list(got) == [0.2, 1.0], got
    del jk
    print("selftest ok")


if __name__ == "__main__":
    cmd, args = sys.argv[1], sys.argv[2:]
    if cmd == "sim":
        sim_main(*args[:4], args[4].split(","), *(int(x) for x in args[5:6]))
    elif cmd == "real":
        real_main(*args[:5], args[5].split(","), args[6], *(int(x) for x in args[7:8]))
    elif cmd == "lists":
        path_lists(*args)
    else:
        selftest()
