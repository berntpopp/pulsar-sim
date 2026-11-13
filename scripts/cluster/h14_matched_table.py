#!/usr/bin/env python3
"""H14 Amendment 4/4b: markdown tables from h14_matched.py / h14_inject.py outputs.

    python3 -I h14_matched_table.py <out3_dir> > tables.md
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

JK = {"EXON_SKIP", "A5SS", "A3SS", "READTHROUGH_CHIMERA"}
HOLDOUT = ("f_se100_fix", "f_pe100u_fix", "f2_se100_fix", "h7c")
MAIN = ["bb", "mle1", "rust"]
ABL = ["q0", "q2", "qN", "noloo", "rhoM", "cov3", "muP", "H", "rhoMmask", "mle1R", "mle1Rmask", "mle1Rb", "Hg", "g0nl"]


def ev(d, name):
    f = d / "sim" / f"{name}.events.tsv"
    return pd.read_csv(f, sep="\t") if f.exists() else None


def sim_tables(d):
    sets = {n: ev(d, n) for n in ("jcal", *HOLDOUT, "h7b", "jcal_c14", "jcal_c6")}
    js = {n: json.loads((d / "sim" / f"{n}.json").read_text()) for n in sets if (d / "sim" / f"{n}.json").exists()}
    callers = [c for c in MAIN + ABL if f"{c}@F5" in sets["jcal"]]
    print("\n#### Simulated: recall (junction kinds, truth J >= 0.1) at matched false calls per control\n")
    hdr = ["caller", "jcal AP"] + [f"jcal F{f}" for f in (1, 2, 5, 10, 20)] + \
          [f"holdout F{f}" for f in (1, 5, 20)] + ["holdout J0.10-0.15 F5", "pooled F5", "H7b F5 / F20",
                                                   "jcal default (false/ctrl)"]
    print("| " + " | ".join(hdr) + " |\n|" + "---|" * len(hdr))
    for c in callers:
        row = [c, f"{js['jcal']['callers'][c]['ap']:.3f}"]
        jc_ = sets["jcal"]
        jk = jc_[jc_.kind.isin(JK) & (jc_.truth_j >= 0.1)]
        row += [f"{int(jk[f'{c}@F{f}'].sum())}/{len(jk)}" for f in (1, 2, 5, 10, 20)]
        ho = pd.concat([sets[n] for n in HOLDOUT if sets[n] is not None])
        hk = ho[ho.kind.isin(JK) & (ho.truth_j >= 0.1)]
        row += [f"{int(hk[f'{c}@F{f}'].sum())}/{len(hk)}" for f in (1, 5, 20)]
        h15 = hk[hk.truth_j < 0.15]
        row.append(f"{int(h15[f'{c}@F5'].sum())}/{len(h15)}")
        row.append(f"{int(jk[f'{c}@F5'].sum() + hk[f'{c}@F5'].sum())}/{len(jk) + len(hk)}")
        h7 = sets["h7b"]
        row.append(f"{int(h7[f'{c}@F5'].sum())} / {int(h7[f'{c}@F20'].sum())} of {len(h7)}" if h7 is not None else "")
        dflt = js["jcal"]["callers"][c].get("default", {})
        row.append(f"{dflt.get('recall_J_ge_0_1', '')} ({dflt.get('false_per_control', 0):.1f})")
        print("| " + " | ".join(row) + " |")
    print("\n#### Simulated cohort size (jcal, all 10 cases; controls 30 / 14 / 6): recall J >= 0.1 at F = 5, AP,"
          " default calls\n")
    print("| caller | 40 samples F5 | 24 F5 | 16 F5 | AP 40 / 24 / 16 | default recall (false/ctrl) 40 / 24 / 16 |")
    print("|---|---|---|---|---|---|")
    for c in callers:
        cells, aps, dfl = [], [], []
        for n in ("jcal", "jcal_c14", "jcal_c6"):
            e = sets[n]
            jk = e[e.kind.isin(JK) & (e.truth_j >= 0.1)]
            cells.append(f"{int(jk[f'{c}@F5'].sum())}/{len(jk)}")
            aps.append(f"{js[n]['callers'][c]['ap']:.3f}")
            dd = js[n]["callers"][c].get("default", {})
            dfl.append(f"{dd.get('recall_J_ge_0_1', '')} ({dd.get('false_per_control', 0):.1f})")
        print(f"| {c} | " + " | ".join(cells) + f" | {' / '.join(aps)} | {' / '.join(dfl)} |")
    bs = [c for c in js["jcal"]["callers"] if c.endswith("_bhs")]
    if bs:
        print("\n#### BH scope (default operating point; global vs per-sample BH, FDR 0.1, |ΔJ| >= 0.1), jcal\n")
        print("| variant | global: recall (false/ctrl) | per-sample: recall (false/ctrl) |\n|---|---|---|")
        for b in bs:
            c = b[:-4]
            g, p = js["jcal"]["callers"][c]["default"], js["jcal"]["callers"][b]["default"]
            print(f"| {c} | {g['recall_J_ge_0_1']} ({g['false_per_control']:.1f}) | {p['recall_J_ge_0_1']} "
                  f"({p['false_per_control']:.1f}) |")


def fmt_rr(e):
    return f"{e['rr']:.1f} [{e['lo']:.1f}-{e['hi']:.1f}]" if e and np.isfinite(e.get("rr", np.nan)) else "–"


def real_tables(d):
    f = d / "real" / "real_matched.json"
    if not f.exists():
        return
    r = json.loads(f.read_text())
    res = r["results"]
    print(f"\n#### Real data at matched budgets (totals per study: {r['totals']})\n")
    budgets = ["top5", "top10", "top20", "top50", "cw5", "cw10", "cw20", "T_rust", "T_mle1", "default"]
    callers = sorted({k.split("|")[0] for k in res}, key=lambda c: (c not in MAIN, MAIN.index(c) if c in MAIN else 0, c))
    print("| caller | budget | calls/run median (p99) G | M | flagged G / M | RR ±20 bp | RR ±20 depth-strat. | "
          "RR/RR_mle1 95% CI | RR ±2 bp | RR dbscSNV | cross-study rep (null) | MAGE rep (null) |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for b in budgets:
        for c in callers:
            v = res.get(f"{c}|{b}")
            if not v:
                continue
            g, m = v["null_Geuvadis"], v["null_MAGE"]
            rep = v["replication"]

            def rr(x):
                o, n = x["observed"], x["null_other_individual"]
                return f"{o['rate'] or 0:.3f} ({n['rate'] or 0:.3f})"
            ratio = v.get("rr_ratio_vs_mle1", {})
            print(f"| {c} | {b} | {g['median']:.0f} ({g['p99']:.0f}) | {m['median']:.0f} ({m['p99']:.0f}) | "
                  f"{g['flagged']} / {m['flagged']} | {fmt_rr(v['enr_pm20'])} | {fmt_rr(v['enr_pm20_depth'])} | "
                  f"{ratio.get('lo', np.nan):.2f}-{ratio.get('hi', np.nan):.2f} | {fmt_rr(v['enr_pm2'])} | "
                  f"{fmt_rr(v['enr_dbscsnv'])} | {rr(rep['cross_study'])} | {rr(rep['mage_replicates'])} |")


def inject_tables(d):
    files = sorted((d / "inject").glob("*.truth.tsv"))
    if not files:
        return
    t = pd.concat([pd.read_csv(f, sep="\t") for f in files], ignore_index=True)
    gfiles = sorted((d / "inject_g").glob("*.truth.tsv"))  # Amendment 4c arms, same draws and injections
    if gfiles:
        g = pd.concat([pd.read_csv(f, sep="\t") for f in gfiles], ignore_index=True)
        print(f"(Amendment 4c arms: {len(gfiles)} draws, {len(g)} of {len(t)} carrier cells)")
        gc = [c for c in g.columns if c.split("@")[0] in ("Hg", "g0nl", "Hg_cleanbasis", "g0nl_cleanbasis")]
        t = t.merge(g[["tag", "event", "si", *gc]], on=["tag", "event", "si"], how="left")
    t["design"] = t.tag.str.split("_").str[0]
    t["N"] = t.tag.str.extract(r"_N(\d+)_").astype(int)
    meta = {f.stem.removesuffix(".truth"): json.loads(f.with_name(f.name.replace(".truth.tsv", ".json")).read_text())
            for f in files}
    for f in gfiles:
        k = f.stem.removesuffix(".truth")
        gm = json.loads(f.with_name(f.name.replace(".truth.tsv", ".json")).read_text())
        for c in ("Hg", "g0nl"):
            if c in gm["callers"]:
                meta[k]["callers"][c] = gm["callers"][c]
                meta[k]["meta"][c] = gm["meta"].get(c, "")
    callers = [c.split("@")[0] for c in t.columns if c.endswith("@r10")]
    print(f"\n#### Injected real draws: per-carrier recall at matched cohort-wide call rates ({len(files)} draws, "
          f"{len(t)} carrier cells, {t.groupby('tag').event.nunique().sum()} events)\n")
    print("| caller | N | r5 | r10 | r20 | r10 k=1 | r10 k=2 | r10 k=3 | r10 all carriers k>1 | default recall | "
          "default calls/run median (p99), MAGE draws | Geuvadis draws |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for c in callers:
        for n in sorted(t.N.unique()):
            x = t[t.N == n]
            allc = x[x.k > 1].groupby(["tag", "event"])[f"{c}@r10"].min().mean()
            dc = {}
            for des in ("mage", "gmulti"):
                vals = [meta[k]["callers"].get(c, {}).get("default_calls") for k in meta
                        if k.startswith(des) and f"_N{n}_" in k]
                vals = [v for v in vals if v]
                dc[des] = f"{np.mean([v['median'] for v in vals]):.0f} ({np.mean([v['p99'] for v in vals]):.0f})" \
                    if vals else "–"
            dflt = f"{x[f'{c}@default'].mean():.3f}" if f"{c}@default" in x else "–"
            print(f"| {c} | {n} | " + " | ".join(f"{x[f'{c}@r{r}'].mean():.3f}" for r in (5, 10, 20)) + " | " +
                  " | ".join(f"{x[x.k == k][f'{c}@r10'].mean():.3f}" for k in (1, 2, 3)) +
                  f" | {allc:.3f} | {dflt} | {dc['mage']} | {dc['gmulti']} |")
    print("\n#### Injected draws N 24-40 (governing rule population), r = 10: by kind, ΔJ, depth bin, design\n")
    x = t[t.N.isin([24, 40]) & (t.k <= 2)]
    for by in ("kind", "dj", "depth_bin", "design"):
        g = x.groupby(by)[[f"{c}@r10" for c in callers]].mean()
        g.columns = callers
        print(f"| {by} | " + " | ".join(callers) + " |\n|" + "---|" * (len(callers) + 1))
        for idx, row in g.iterrows():
            print(f"| {idx} | " + " | ".join(f"{v:.3f}" for v in row) + " |")
        print()
    rule = {c: x[f"{c}@r10"].mean() for c in callers}
    print(f"Governing rule population (N 24/40, k <= 2, {len(x)} carrier cells): " +
          ", ".join(f"{c} {v:.3f}" for c, v in rule.items()))
    for c in ("rust", "H", "qN", "Hg", "g0nl"):
        if f"{c}_cleanbasis@r10" in t:
            ranks = [m["meta"].get(c, "") for m in meta.values()]
            print(f"\nLeakage {c}: basis ranks used {sorted({s.split('basis_rank=')[1].split()[0] for s in ranks if s})}; "
                  f"r10 recall with post-injection basis {t[f'{c}@r10'].mean():.3f} vs clean basis "
                  f"{t[f'{c}_cleanbasis@r10'].mean():.3f}")


def calib_tables(d):
    files = sorted((d / "calib").glob("calib_N*.json"))
    if not files:
        return
    print("\n#### Cohort-size calibration (real draws of individuals in both studies; 5 draws per N)\n")
    print("| caller | budget | N | calls/run median (p99) G | M | flagged/draw G / M | RR ±20 bp | cross-study rep (null) |")
    print("|---|---|---|---|---|---|---|---|")
    rows = []
    for f in files:
        r = json.loads(f.read_text())
        for k, v in r["results"].items():
            c, b = k.split("|")
            rows.append((c, b, r["N"], v))
    for c, b, n, v in sorted(rows, key=lambda x: (x[0], x[1], x[2])):
        g, m = v["calls_Geuvadis"], v["calls_MAGE"]
        cs = v["cross_study"]
        print(f"| {c} | {b} | {n} | {g['median']:.0f} ({g['p99']:.0f}) | {m['median']:.0f} ({m['p99']:.0f}) | "
              f"{g['flagged_per_draw']:.1f} / {m['flagged_per_draw']:.1f} | {fmt_rr(v['enr_pm20'])} | "
              f"{cs['rate'] or 0:.3f} ({cs['null'] or 0:.3f}) |")


if __name__ == "__main__":
    d = Path(sys.argv[1])
    sim_tables(d)
    real_tables(d)
    inject_tables(d)
    calib_tables(d)
