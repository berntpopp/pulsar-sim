#!/usr/bin/env python3
"""H14 Amendment 4b: real-cohort draws — semi-synthetic outlier injection and cohort-size calibration.

    python3 -I h14_inject.py inject <samples.tsv> <align_dir> <design> <N> <seed> <rust_bin> <variants> <out_dir> [threads]
        design: gmulti (Geuvadis, any lab) | glab (Geuvadis, largest lab) | mage
    python3 -I h14_inject.py calib <samples.tsv> <align_dir> <rare_dir> <dbscsnv> <N> <seed> <rust_bin> <variants>
        <out_dir> [threads]
    python3 -I h14_inject.py pool_calib <out_dir> <N>        # pool the calibration draws of one N
    python3 -I h14_inject.py selftest

inject: draws N primary runs, rewrites carriers' fraser.tsv (n_split changed / novel rows added; total_denom =
donor split sum + acceptor split sum − n + u and J = (n + 0.1) / (denom + 0.2) recomputed, the PULSAR formula, checked
exact on the input), calls the draw from scratch with bb, mle1 and the Rust variants, and scores per-carrier recall
at matched cohort-wide call rates (global top-T over U, T = r x N). calib: draws N individuals sequenced in both
studies (the same in both), calls each study's draw, and stores per-run tables for RR / replication pooling.
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import h14_jcal as jc  # noqa: E402
import h14_matched as hm  # noqa: E402

DJ = (0.10, 0.15, 0.20, 0.30)
DEPTH = ((20, 60), (60, 200), (200, 2000))
KINDS = ("novel", "up", "down")
COLS = ["sample_id", "chrom", "donor_0b", "acceptor_0b", "strand", "n_split", "u_nonsplit", "total_denom", "jaccard"]


def recompute(d):
    """total_denom and jaccard from n_split / u_nonsplit (PULSAR intron-Jaccard formula)."""
    ds = d.groupby(["chrom", "donor_0b"]).n_split.transform("sum")
    as_ = d.groupby(["chrom", "acceptor_0b"]).n_split.transform("sum")
    d["total_denom"] = ds + as_ - d.n_split + d.u_nonsplit
    d["jaccard"] = ((d.n_split + 0.1) / (d.total_denom + 0.2)).round(6)
    return d


def draw_samples(s, design, n, seed):
    rng = np.random.default_rng(seed)
    p = s[s.primary]
    pool = {"gmulti": p[p.cohort == "Geuvadis"], "mage": p[p.cohort == "MAGE"]}.get(design)
    if design == "glab":
        g = p[p.cohort == "Geuvadis"]
        pool = g[g.lab == g.lab.value_counts().index[0]]
    return pool.iloc[np.sort(rng.choice(len(pool), n, replace=False))].reset_index(drop=True)


def load_tables(paths):
    return [pd.read_csv(x, sep="\t", usecols=range(9)) for x in paths]


def candidates(tabs):
    """Cohort junction stats: per junction key (chrom, a, b) the fraction of samples with the row present."""
    keys = pd.concat([t[["chrom", "donor_0b", "acceptor_0b", "strand"]] for t in tabs])
    cnt = keys.groupby(["chrom", "donor_0b", "acceptor_0b", "strand"]).size() / len(tabs)
    return cnt.reset_index(name="frac")


def site_sums(t):
    ds = t.groupby(["chrom", "donor_0b"]).n_split.sum()
    as_ = t.groupby(["chrom", "acceptor_0b"]).n_split.sum()
    return ds, as_


def plan(tabs, rng):
    """Injection events: list of dict(kind, dj, k, carriers, junction, partner, depth_bin, reads per carrier)."""
    jx = candidates(tabs)
    common = jx[jx.frac >= 0.8].sort_values(["chrom", "donor_0b", "acceptor_0b"]).reset_index(drop=True)
    present = set(zip(jx.chrom, jx.donor_0b, jx.acceptor_0b))
    # novel: consecutive introns (d1, a1), (d2, a2) on one strand, a1 < d2, exon <= 500 bp, (d1, a2) absent everywhere
    nov = []
    for (c, st), g in common.groupby(["chrom", "strand"]):
        g = g.sort_values("donor_0b")
        d, a = g.donor_0b.to_numpy(), g.acceptor_0b.to_numpy()
        for i in range(len(g) - 1):
            j = i + 1
            if a[i] < d[j] <= a[i] + 500 and (c, d[i], a[j]) not in present:
                nov.append((c, st, d[i], a[i], d[j], a[j]))
    # shift: two common junctions sharing the donor column
    sh = [(c, st, d, g.acceptor_0b.to_numpy()) for (c, st, d), g in common.groupby(["chrom", "strand", "donor_0b"])
          if len(g) >= 2]
    rng.shuffle(nov)
    rng.shuffle(sh)
    return nov, sh


def make_events(tabs, rng):
    nov, sh = plan(tabs, rng)
    n = len(tabs)
    sums = [site_sums(t) for t in tabs]
    idx = [t.set_index(["chrom", "donor_0b", "acceptor_0b"]) for t in tabs]
    used, events = set(), []
    specs = [(k, dj, b, 1) for k in KINDS for dj in DJ for b in range(3) for _ in range(2)]
    specs += [(k, dj, int(rng.integers(3)), kc) for kc in (2, 3) for k in KINDS for dj in DJ for _ in range(2)]
    pools = {"novel": nov, "shift": sh}
    for kind, dj, b, kc in specs:
        pool = pools["novel" if kind == "novel" else "shift"]
        for cand in pool[:4000]:
            carriers = [int(x) for x in rng.choice(n, kc, replace=False)]
            ev = try_event(kind, dj, b, carriers, cand, sums, idx, used, rng)
            if ev:
                events.append(ev)
                pool.remove(cand)
                break
    return events


def try_event(kind, dj, b, carriers, cand, sums, idx, used, rng):
    lo, hi = DEPTH[b]
    if kind == "novel":
        c, st, d1, a1, d2, a2 = cand
        sites = {(c, d1), (c, a1), (c, d2), (c, a2)}
        if sites & used:
            return None
        reads, depth0 = [], None
        for i, s in enumerate(carriers):
            ds, as_ = sums[s]
            depth = ds.get((c, d1), 0) + as_.get((c, a2), 0)
            if (i == 0 and not lo <= depth < hi) or depth < 20:
                return None
            depth0 = depth if depth0 is None else depth0
            k = int(np.ceil((dj * (depth + 0.2) - 0.1) / (1 - dj)))
            reads.append(max(k, 3))
        used |= sites
        return dict(kind=kind, dj=dj, depth_bin=b, k=len(carriers), carriers=carriers, chrom=c, strand=st,
                    a=int(d1), b=int(a2), reads=reads, depth=int(depth0))
    c, st, d, accs = cand
    t_acc, p_acc = rng.choice(accs, 2, replace=False)
    sites = {(c, d), (c, t_acc), (c, p_acc)}
    if sites & used:
        return None
    reads, den0 = [], None
    for i, s in enumerate(carriers):
        try:
            rt, rp = idx[s].loc[(c, d, t_acc)], idx[s].loc[(c, d, p_acc)]
        except KeyError:
            return None
        if isinstance(rt, pd.DataFrame) or isinstance(rp, pd.DataFrame):
            return None
        den = int(rt.total_denom)
        if (i == 0 and not lo <= den < hi) or den < 20:
            return None
        m = int(np.ceil(dj * (den + 0.2)))
        if m > (int(rp.n_split) if kind == "up" else int(rt.n_split)):
            return None
        reads.append(m)
        den0 = den if den0 is None else den0
    used |= sites
    return dict(kind=kind, dj=dj, depth_bin=b, k=len(carriers), carriers=carriers, chrom=c, strand=st, a=int(d),
                b=int(t_acc), partner=int(p_acc), reads=reads, depth=den0)


def apply_events(tabs, events):
    out = {}
    for e in events:
        for s, r in zip(e["carriers"], e["reads"]):
            t = out.get(s, tabs[s].copy())
            if e["kind"] == "novel":
                row = {**t.iloc[0].to_dict(), "chrom": e["chrom"], "donor_0b": e["a"], "acceptor_0b": e["b"],
                       "strand": e["strand"], "n_split": r, "u_nonsplit": 0}
                t = pd.concat([t, pd.DataFrame([row])], ignore_index=True)
            else:
                tm = (t.chrom == e["chrom"]) & (t.donor_0b == e["a"]) & (t.acceptor_0b == e["b"])
                pm = (t.chrom == e["chrom"]) & (t.donor_0b == e["a"]) & (t.acceptor_0b == e["partner"])
                sgn = 1 if e["kind"] == "up" else -1
                t.loc[tm, "n_split"] += sgn * r
                t.loc[pm, "n_split"] -= sgn * r
            out[s] = t
    return {s: recompute(t) for s, t in out.items()}


def inject_main(samples, align, design, n, seed, binary, variants, out_dir, threads=8):
    import h14_real as hr  # noqa: PLC0415
    n, seed = int(n), int(seed)
    s = hr.load_samples(samples)
    st = draw_samples(s, design, n, seed)
    tag = f"{design}_N{n}_s{seed}"
    work = Path(out_dir) / tag
    work.mkdir(parents=True, exist_ok=True)
    paths = [Path(align) / f"{x}.fraser.tsv" for x in st.sample_id]
    tabs = load_tables(paths)
    chk = np.mean([(recompute(t.copy()).total_denom == t.total_denom).mean() for t in tabs[:3]])
    rng = np.random.default_rng(seed)
    events = make_events(tabs, rng)
    mod = apply_events(tabs, events)
    inj_paths = []
    for i, x in enumerate(paths):
        if i in mod:
            q = work / x.name
            mod[i][COLS].to_csv(q, sep="\t", index=False)
            inj_paths.append(q)
        else:
            inj_paths.append(x)
    del tabs, mod
    clean, inj = work / "clean.txt", work / "inj.txt"
    clean.write_text("".join(f"{p}\n" for p in paths))
    inj.write_text("".join(f"{p}\n" for p in inj_paths))
    cells, junctions, _ = jc.cohort_cells(inj_paths, threads=threads)
    jkeys = hm.junction_keys(junctions)
    ps = {"bb": cells.p.to_numpy(), "mle1": cells.p_mle1.to_numpy()}
    defaults = {"bb": cells[jc.call_mask(cells, jc.CHOSEN).to_numpy()][["jid", "si", "delta"]],
                "mle1": cells[jc.call_mask(cells, ("mle1", 0.05, None, 3)).to_numpy()][["jid", "si", "delta"]]}
    meta = {}
    for v in variants:
        f = work / f"{v}.tsv"
        hm.run_rust(binary, inj, hm.VARIANTS[v], f, "sim")
        r, meta[v], _ = hm.read_rust(f)
        ps[v] = hm.rust_on_cells(r, cells, jkeys, np.arange(n))
        defaults[v], _ = hm.rust_default_calls(r, jkeys, np.arange(n))
        if v in ("rust", "H", "qN", "Hg", "g0nl"):  # leakage: basis fitted on the clean draw
            fl = work / f"{v}_cleanbasis.tsv"
            hm.run_rust(binary, inj, hm.VARIANTS[v], fl, "sim", basis_paths=clean)
            rl, meta[f"{v}_cleanbasis"], _ = hm.read_rust(fl)
            ps[f"{v}_cleanbasis"] = hm.rust_on_cells(rl, cells, jkeys, np.arange(n))
    # truth cells
    tk = []
    for ei, e in enumerate(events):
        k = hm.jkey([e["chrom"]], [e["a"]], [e["b"]])[0]
        jid = int(np.searchsorted(jkeys, k))
        ok = jid < len(jkeys) and jkeys[jid] == k
        for s_ in e["carriers"]:
            tk.append(dict(event=ei, si=s_, jid=jid if ok else -1, kind=e["kind"], dj=e["dj"], depth_bin=e["depth_bin"],
                           k=e["k"]))
    truth = pd.DataFrame(tk)
    cell_idx = pd.Series(np.arange(len(cells)), index=pd.MultiIndex.from_arrays([cells.jid, cells.si]))
    truth["cell"] = cell_idx.reindex(pd.MultiIndex.from_arrays([truth.jid, truth.si])).fillna(-1).astype(int).to_numpy()
    res = {"tag": tag, "samples": list(st.sample_id), "events": len(events), "carrier_cells": len(truth),
           "in_U": int((truth.cell >= 0).sum()), "formula_check": float(chk), "meta": meta, "callers": {}}
    for name, p in ps.items():
        o = hm.rank_order(p, cells.delta.to_numpy())
        rank = np.empty(len(o), np.int64)
        rank[o] = np.arange(len(o))
        n_test = int((p < 1).sum())
        rk = np.where(truth.cell >= 0, rank[truth.cell.clip(0)], 1 << 62)
        rk = np.where((truth.cell >= 0) & (p[truth.cell.clip(0)] < 1), rk, 1 << 62)
        for r_ in hm.R_GRID:
            truth[f"{name}@r{r_}"] = (rk < min(r_ * n, n_test)).astype(int)
    for name, c in defaults.items():
        hit = set(zip(c.jid, c.si))
        truth[f"{name}@default"] = [int((j, s_) in hit) for j, s_ in zip(truth.jid, truth.si)]
        cnt = c.groupby("si").size().reindex(range(n), fill_value=0).to_numpy()
        res["callers"].setdefault(name, {})["default_calls"] = dict(
            median=float(np.median(cnt)), p99=float(np.percentile(cnt, 99)), max=int(cnt.max()))
    for col in [c for c in truth.columns if "@" in c]:
        name, op = col.split("@")
        res["callers"].setdefault(name, {})[op] = dict(
            recall=float(truth[col].mean()), single=float(truth[truth.k == 1][col].mean()),
            k2=float(truth[truth.k == 2][col].mean()), k3=float(truth[truth.k == 3][col].mean()),
            all_carriers_k23=float(truth[truth.k > 1].groupby("event")[col].min().mean()))
    truth.assign(tag=tag).to_csv(work.parent / f"{tag}.truth.tsv", sep="\t", index=False)
    Path(work.parent / f"{tag}.json").write_text(json.dumps(res, indent=1, default=float))
    shutil.rmtree(work)


def calib_main(samples, align, rare_dir, dbsc, n, seed, binary, variants, out_dir, threads=8):
    """One calibration draw (both studies, the same individuals), per-run tables pickled for pooling."""
    import h14_real as hr  # noqa: PLC0415
    n, seed = int(n), int(seed)
    s = hr.load_samples(samples)
    rare = hr.load_rare(rare_dir, dbsc)
    p = s[s.primary]
    g, m = p[p.cohort == "Geuvadis"], p[p.cohort == "MAGE"]
    both = sorted(set(g.ind) & set(m.ind))
    rng = np.random.default_rng(seed)
    pick = list(rng.choice(both, min(n, len(both)), replace=False))
    out = {}
    for study, ps_ in (("Geuvadis", g), ("MAGE", m)):
        extra = ps_[~ps_.ind.isin(both)]
        add = list(rng.choice(extra.ind.to_numpy(), n - len(pick), replace=False)) if n > len(pick) else []
        st = ps_[ps_.ind.isin(pick + add)].sort_values("sample_id").reset_index(drop=True)
        work = Path(out_dir) / f"calib_N{n}_s{seed}_{study}"
        work.mkdir(parents=True, exist_ok=True)
        cells, junctions, m_tests, tested = hr.run_study(st, align, rare, threads)
        jkeys = hm.junction_keys(junctions)
        lst = work / "paths.txt"
        lst.write_text("".join(f"{align}/{x}.fraser.tsv\n" for x in st.sample_id))
        sel = {("bb", "default"): cells[jc.call_mask(cells, jc.CHOSEN).to_numpy()],
               ("mle1", "default"): cells[jc.call_mask(cells, ("mle1", 0.05, None, 3)).to_numpy()]}
        ps = {"bb": cells.p.to_numpy(), "mle1": cells.p_mle1.to_numpy()}
        for v in variants:
            f = work / f"{v}.tsv"
            hm.run_rust(binary, lst, hm.VARIANTS[v], f, "real")
            r, _, _ = hm.read_rust(f)
            ps[v] = hm.rust_on_cells(r, cells, jkeys, np.arange(len(st)))
            sel[(v, "default")], _ = hm.rust_default_calls(r, jkeys, np.arange(len(st)))
        for name, pv in ps.items():
            for b, c in hm.budgets(cells, pv, st, (10,), {"cw10": 10 * len(st)}).items():
                sel[(name, b)] = c
        jk = (junctions.chrom + ":" + junctions.a.astype(str) + "-" + junctions.b.astype(str)).to_numpy()
        out[study] = {key: dict(n_calls=c.groupby("si").size().reindex(range(len(st)), fill_value=0).to_numpy(),
                                enr=hr.per_sample_counts(c, tested, m_tests, st, 1),
                                reps=hr.calls_by_sample(c, st, jk, list(range(len(st)))))
                      for key, c in sel.items()}
        out[study]["_st"] = st
        shutil.rmtree(work)
    pd.to_pickle(out, Path(out_dir) / f"calib_N{n}_s{seed}.pkl")


def pool_calib(out_dir, n):
    import h14_real as hr  # noqa: PLC0415
    draws = [pd.read_pickle(f) for f in sorted(Path(out_dir).glob(f"calib_N{n}_s*.pkl"))]
    keys = [k for k in draws[0]["Geuvadis"] if k != "_st"]
    res = {"N": int(n), "draws": len(draws), "results": {}}
    for key in keys:
        r = res["results"][f"{key[0]}|{key[1]}"] = {}
        for study in ("Geuvadis", "MAGE"):
            cnt = np.concatenate([d[study][key]["n_calls"] for d in draws])
            r[f"calls_{study}"] = dict(median=float(np.median(cnt)), p99=float(np.percentile(cnt, 99)),
                                       flagged_per_draw=float(np.mean([hr.null_stats(d[study][key]["n_calls"])["flagged"]
                                                                       for d in draws])))
        per = pd.concat([d[st_][key]["enr"].assign(ind=lambda x, di=di: x.ind + f"_d{di}")
                         for di, d in enumerate(draws) for st_ in ("Geuvadis", "MAGE")])
        r["enr_pm20"] = hr.enrichment(per, sorted(per.ind.unique()))
        tot = rep = ntot = nrep = 0
        for d in draws:
            g, m = d["Geuvadis"], d["MAGE"]
            gi = dict(zip(g["_st"].ind, g["_st"].sample_id))
            mi = dict(zip(m["_st"].ind, m["_st"].sample_id))
            reps = {**g[key]["reps"], **m[key]["reps"]}
            both = sorted(set(gi) & set(mi))
            pairs = [(gi[i], [mi[i]]) for i in both] + [(mi[i], [gi[i]]) for i in both]
            o = hr.replication(reps, pairs, np.random.default_rng(hr.SEED))
            tot += o["observed"]["calls"]
            rep += o["observed"]["replicated"]
            ntot += o["null_other_individual"]["calls"]
            nrep += o["null_other_individual"]["replicated"]
        r["cross_study"] = dict(rate=rep / tot if tot else None, null=nrep / ntot if ntot else None, calls=tot)
    Path(out_dir, f"calib_N{n}.json").write_text(json.dumps(res, indent=1, default=float))


def selftest():
    t = pd.DataFrame({"sample_id": "S", "chrom": "chr1", "donor_0b": [100, 100, 300], "acceptor_0b": [200, 250, 400],
                      "strand": "+", "n_split": [10, 5, 8], "u_nonsplit": [1, 0, 2], "total_denom": 0, "jaccard": 0.0})
    r = recompute(t.copy())
    assert list(r.total_denom) == [16, 15, 10], r  # 15 + 10 - 10 + 1; 15 + 5 - 5 + 0; 8 + 8 - 8 + 2
    ev = [dict(kind="up", carriers=[0], reads=[3], chrom="chr1", a=100, b=200, partner=250)]
    m = apply_events([t], ev)[0]
    assert list(m.n_split[:2]) == [13, 2] and list(m.total_denom[:2]) == [16, 15], m
    ev = [dict(kind="novel", carriers=[0], reads=[4], chrom="chr1", a=100, b=400, strand="+")]
    m = apply_events([t], ev)[0]
    assert m.total_denom.iloc[-1] == 19 + 12 - 4, m  # donor sum 19, acceptor sum 12, minus n 4
    print("selftest ok")


if __name__ == "__main__":
    cmd, a = sys.argv[1], sys.argv[2:]
    if cmd == "inject":
        inject_main(*a[:6], a[6].split(","), a[7], *(int(x) for x in a[8:9]))
    elif cmd == "calib":
        calib_main(*a[:7], a[7].split(","), a[8], *(int(x) for x in a[9:10]))
    elif cmd == "pool_calib":
        pool_calib(*a)
    else:
        selftest()
