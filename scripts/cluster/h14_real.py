#!/usr/bin/env python3
"""H14 real data: every junction-caller setting on Geuvadis / MAGE PULSAR `fraser.tsv` tables.

    python3 -I h14_real.py <samples.tsv> <align_dir> <rare_dir> <dbscsnv.vcf.gz> <out_prefix> [threads]

samples.tsv: sample_id, cohort (Geuvadis|MAGE), pop [, lab (Geuvadis performer, E-GEUV-1 SDRF)]. Each study is called separately; the null (median/MAD,
BB μ/ρ) comes from one run per individual (first by sample id), extra runs are scored against it.
Rare variants: `<rare_dir>/rare.chr*.tsv` (h14_fetch_1kgp.sh: 1000G 30x, INFO/AF < 0.001, carriers).
Writes `<out_prefix>.json`: calls per sample, Mantel-Haenszel RR of rare variants near the splice sites
(strata study x super-population, 95% CI by bootstrap over individuals), replication across studies and
MAGE replicate runs. See results/H14_junction_threshold.md.
"""
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import h14_jcal as jc  # noqa: E402

SUPER = {**{p: "AFR" for p in "YRI LWK GWD MSL ESN ASW ACB".split()},
         **{p: "EUR" for p in "CEU TSI FIN GBR IBS EUR".split()}, **{p: "EAS" for p in "CHB JPT CHS CDX KHV".split()},
         **{p: "SAS" for p in "GIH PJL BEB STU ITU".split()}, **{p: "AMR" for p in "MXL PUR CLM PEL".split()}}
BCF = "/data/cephfs-1/work/groups/scholl/users/poppb_c/miniforge/envs/bcftools/bin/bcftools"
WIN, CANON, CLASSES = 20, 2, {"pm20": 1, "pm2": 2, "dbscsnv": 4}
RUST = [(0.1, 0.1), (0.05, 0.1), (0.1, 0.05)]  # (min ΔJ, max FDR); (0.1, 0.1) = PULSAR default
BOOT, SEED = 200, 14


def load_samples(path):
    s = pd.read_csv(path, sep="\t")
    s["ind"] = s.sample_id.str.replace(r"^GEUV_([^_]+)_.*", r"\1", regex=True) \
        .str.replace(r"^MAGE_[A-Z]+-([^_]+)_.*", r"\1", regex=True)
    s["superpop"] = s["pop"].map(SUPER)
    s = s.sort_values("sample_id").reset_index(drop=True)
    s["primary"] = ~s.duplicated(["cohort", "ind"])
    return s


def load_rare(rare_dir, dbscsnv):
    """Rare variants: chrom, start0, end0, carriers (list), dbscSNV-high flag (SNVs with ada or rf >= 0.6)."""
    v = pd.concat([pd.read_csv(f, sep="\t", header=None, names=["chrom", "pos", "ref", "alt", "af", "car"])
                   for f in sorted(Path(rare_dir).glob("rare.chr*.tsv"))], ignore_index=True)
    v["start0"] = v.pos - 1
    v["end0"] = v.start0 + v.ref.str.len()
    v["car"] = v.car.str.rstrip(",").str.split(",")
    snv = v[(v.ref.str.len() == 1) & (v.alt.str.len() == 1)]
    reg = Path(tempfile.mkstemp(suffix=".snv_regions.tsv")[1])  # per process: concurrent jobs share rare_dir
    snv[["chrom", "pos"]].drop_duplicates().to_csv(reg, sep="\t", header=False, index=False)
    q = subprocess.run([BCF, "query", "-R", str(reg), "-f",
                        "%CHROM\t%POS\t%REF\t%ALT\t%INFO/dbscSNV_ada_score\t%INFO/dbscSNV_rf_score\n", dbscsnv],
                       capture_output=True, text=True, check=True).stdout
    reg.unlink()
    d = pd.DataFrame([r.split("\t") for r in q.splitlines()], columns=["chrom", "pos", "ref", "alt", "ada", "rf"])
    d["pos"] = d.pos.astype(int)
    hi = (pd.to_numeric(d.ada, errors="coerce") >= 0.6) | (pd.to_numeric(d.rf, errors="coerce") >= 0.6)
    keys = set(zip(d.chrom[hi], d.pos[hi], d.ref[hi], d.alt[hi]))
    v["dbsc"] = [k in keys for k in zip(v.chrom, v.pos, v.ref, v.alt)]
    return v


def carrier_pairs(junctions, rare):
    """(jid, individual, class bits, variant ids) for rare variants within ±WIN of a junction's two sites."""
    out = []
    for chrom, vj in rare.groupby("chrom"):
        vj = vj.sort_values("start0")
        st, en, car = vj.start0.to_numpy(), vj.end0.to_numpy(), vj.car.to_numpy()
        vid = (chrom + ":" + vj.pos.astype(str) + ":" + vj.ref + ":" + vj.alt).to_numpy()
        dbsc = vj.dbsc.to_numpy()
        jj = junctions[junctions.chrom == chrom]
        maxlen = int((en - st).max())
        for site in ("a", "b"):
            x = jj[site].to_numpy()
            lo, hi = np.searchsorted(st, x - WIN - maxlen), np.searchsorted(st, x + WIN)
            for k in np.nonzero(hi > lo)[0]:
                for t in range(lo[k], hi[k]):
                    dist = max(st[t] - x[k], x[k] - en[t] + 1, 0)
                    if dist <= WIN:
                        bits = 1 | (2 if dist <= CANON else 0) | (4 if dbsc[t] else 0)
                        out.extend((jj.index[k], ind, bits, vid[t]) for ind in car[t])
    cp = pd.DataFrame(out, columns=["jid", "ind", "bits", "vid"])
    return cp.groupby(["jid", "ind"]).agg(bits=("bits", lambda b: int(np.bitwise_or.reduce(b.to_numpy()))),
                                          vid=("vid", ",".join)).reset_index()


def run_study(st, align, rare, threads):
    """Cells, junctions, tests per sample and tested carrier pairs (jid, column, bits, vid) for one study."""
    paths = [Path(align) / f"{s}.fraser.tsv" for s in st.sample_id]
    holder = {}

    def on_chunk(j0, nj, nbb):  # tested flag (N >= 3) of every carrier pair in this chunk
        cp = holder["cp"]
        sel = cp[(cp.jid >= j0) & (cp.jid < j0 + nj)]
        holder.setdefault("tested", []).append(sel[nbb[sel.jid.to_numpy() - j0, sel.col.to_numpy()] >= 3])

    def first_pass_hook(junctions):
        cp = carrier_pairs(junctions, rare)
        cols = st.reset_index(drop=True).reset_index().rename(columns={"index": "col"})[["col", "ind"]]
        holder["cp"] = cp.merge(cols, on="ind")

    cells, junctions, m_tests = jc.cohort_cells(paths, ref=st.primary.to_numpy(), threads=threads,
                                                on_chunk=on_chunk, on_junctions=first_pass_hook)
    tested = pd.concat(holder.get("tested", []), ignore_index=True)
    return cells, junctions, m_tests, tested


def mh_rr(df, w=None):
    """Mantel-Haenszel RR over strata; df per sample: stratum, n1 (outliers), a1 (with variant), n0, a0."""
    w = np.ones(len(df)) if w is None else w
    g = df.assign(n1=df.n1 * w, a1=df.a1 * w, n0=df.n0 * w, a0=df.a0 * w).groupby("stratum")[
        ["n1", "a1", "n0", "a0"]].sum()
    t = g.n1 + g.n0
    num, den = (g.a1 * g.n0 / t).sum(), (g.a0 * g.n1 / t).sum()
    return num / den if den > 0 else np.nan


def enrichment(per, inds):
    """MH RR and 95% bootstrap CI (resampling individuals, which links runs of one person)."""
    rr = mh_rr(per)
    rng = np.random.default_rng(SEED)
    idx = per.ind.map({k: i for i, k in enumerate(inds)}).to_numpy()
    boots = [mh_rr(per, rng.multinomial(len(inds), np.full(len(inds), 1 / len(inds)))[idx]) for _ in range(BOOT)]
    lo, hi = np.nanpercentile(boots, [2.5, 97.5])
    return dict(rr=float(rr), lo=float(lo), hi=float(hi), outliers=int(per.n1.sum()),
                outliers_with_variant=int(per.a1.sum()))


def per_sample_counts(called, tested, m_tests, st, bit):
    """Per primary sample: outlier pairs (n1), with a class-`bit` variant (a1), tested non-outliers (n0, a0)."""
    t = tested[(tested.bits & bit) > 0]
    hit = set(zip(called.jid, called.si))
    a1 = t[np.array([k in hit for k in zip(t.jid, t.col)], bool)].groupby("col").size()
    a_all = t.groupby("col").size()
    n1 = called.groupby("si").size()
    df = pd.DataFrame({"n1": n1, "a1": a1, "a_all": a_all}).reindex(range(len(st)), fill_value=0).fillna(0)
    df["n0"], df["a0"] = m_tests - df.n1, df.a_all - df.a1
    df["stratum"] = (st.cohort + "_" + st.superpop.fillna("NA")).to_numpy()
    df["ind"] = st.ind.to_numpy()
    return df[st.primary.to_numpy()]


def null_stats(n_calls):
    q1, q3 = np.percentile(n_calls, [25, 75])
    return dict(median=float(np.median(n_calls)), p90=float(np.percentile(n_calls, 90)),
                p99=float(np.percentile(n_calls, 99)), max=int(n_calls.max()),
                flagged=int((n_calls > q3 + 3 * (q3 - q1)).sum()))


def calls_by_sample(call, st, jkey, keep_samples):
    """{sample_id: {(junction, sign)}} for the samples used in the replication analysis."""
    c = call[call.si.isin(keep_samples)]
    out = {st.sample_id[i]: set() for i in keep_samples}
    for si, jid, d in zip(c.si, c.jid, c.delta):
        out[st.sample_id[si]].add((jkey[jid], d > 0))
    return out


def rust_calls(path, st, jkey):
    """PULSAR Rust screen outliers (h14-rust-arm on the primary runs, ΔJ >= 0.05, FDR <= 0.1) as
    {setting: DataFrame(jid, si, delta)} in this study's junction / column indices; junctions outside
    the floor caller's tested set (n_split < 3 everywhere) are dropped."""
    r = pd.read_csv(path, sep="\t", comment="#")
    prim = st.index[st.primary.to_numpy()]
    jid = pd.Series(np.arange(len(jkey)), index=jkey)
    r["jid"] = jid.reindex(r.chrom + ":" + r.a.astype(str) + "-" + r.b.astype(str)).to_numpy()
    r = r[r.jid.notna()].assign(jid=lambda d: d.jid.astype(np.int64), si=lambda d: prim[d.si.to_numpy()])
    r = r.sort_values("p").drop_duplicates(["jid", "si"])  # one strand per junction
    return {f"rust_d{d}_q{q}": r[(r.delta.abs() >= d) & (r.padj <= q)][["jid", "si", "delta"]]
            for d, q in RUST}


def study_summary(st, cells, junctions, m_tests, tested, rep_cols, rust_path=None):
    """Per setting: per-sample call counts, enrichment tables (per class, all and gained), replicate calls."""
    jkey = (junctions.chrom + ":" + junctions.a.astype(str) + "-" + junctions.b.astype(str)).to_numpy()
    cur = cells[jc.call_mask(cells, jc.CURRENT).to_numpy()]
    cur_keys = set(zip(cur.jid, cur.si))
    out = {}
    calls = {jc.name(x): cells[jc.call_mask(cells, x).to_numpy()] for x in jc.SETTINGS}
    if rust_path and Path(rust_path).exists():
        calls.update(rust_calls(rust_path, st, jkey))
    for setting, call in calls.items():
        gained = call[np.array([k not in cur_keys for k in zip(call.jid, call.si)], bool)]
        n = call.groupby("si").size().reindex(range(len(st)), fill_value=0).to_numpy()
        hits = tested.merge(call[["jid", "si"]].rename(columns={"si": "col"}), on=["jid", "col"])
        hits = hits.assign(sample=st.sample_id.to_numpy()[hits.col], junction=jkey[hits.jid])
        out[setting] = dict(
            n_calls=n, enr={c: per_sample_counts(call, tested, m_tests, st, b) for c, b in CLASSES.items()},
            gained={c: per_sample_counts(gained, tested, m_tests, st, b) for c, b in CLASSES.items()},
            reps=calls_by_sample(call, st, jkey, rep_cols), hits=hits[["sample", "junction", "bits", "vid"]])
    return out


def replication(reps, pairs, rng):
    """Fraction of calls in run x also called (same junction and direction) in the paired runs; and a null."""
    def rate(pp):
        tot = rep = 0
        for x, ys in pp:
            other = set().union(*(reps.get(y, set()) for y in ys))
            tot += len(reps.get(x, ()))
            rep += len(reps.get(x, set()) & other)
        return dict(calls=tot, replicated=rep, rate=rep / tot if tot else None)
    perm = rng.permutation(len(pairs))
    null = [(pairs[i][0], pairs[j][1]) for i, j in zip(range(len(pairs)), perm) if i != j]
    return dict(observed=rate(pairs), null_other_individual=rate(null))


def replicate_pairs(s):
    """(run, [runs of the same individual]) for cross-study individuals and MAGE replicate runs."""
    g = s[(s.cohort == "Geuvadis") & s.primary].set_index("ind").sample_id
    m = s[s.cohort == "MAGE"].groupby("ind").sample_id.apply(list)
    both = sorted(set(g.index) & set(m.index))
    cross = [(g[i], m[i]) for i in both] + [(r, [g[i]]) for i in both for r in m[i][:1]]
    trip = [(r, [o for o in m[i] if o != r]) for i in m.index if len(m[i]) > 1 for r in m[i]]
    return dict(cross_study=cross, mage_replicates=trip)


def main(argv):
    samples, align, rare_dir, dbsc, out = argv[:5]
    threads = int(argv[5]) if len(argv) > 5 else 8
    s = load_samples(samples)
    rare = load_rare(rare_dir, dbsc)
    pairs = replicate_pairs(s)
    rep_ids = {x for v in pairs.values() for a, b in v for x in [a, *b]}
    per_study, res = {}, {"samples": {k: int(v) for k, v in s.cohort.value_counts().items()}, "settings": {}}
    for study, st in s.groupby("cohort"):
        st = st.reset_index(drop=True)
        cells, junctions, m_tests, tested = run_study(st, align, rare, threads)
        res[f"{study}_candidate_cells"], res[f"{study}_junctions"] = len(cells), len(junctions)
        rust = os.environ.get("H14_RUST_PREFIX")  # <prefix>_<study>.tsv from h14-rust-arm
        per_study[study] = (st, study_summary(st, cells, junctions, m_tests, tested,
                                              [i for i, x in enumerate(st.sample_id) if x in rep_ids],
                                              rust and f"{rust}_{study}.tsv"))
        del cells, tested
    inds = sorted(s.ind.unique())
    hits = []
    for setting in next(iter(per_study.values()))[1]:
        r = res["settings"][setting] = {}
        for study, (st, summ) in per_study.items():
            n = summ[setting]["n_calls"][st.primary.to_numpy()]
            r[f"null_{study}"] = null_stats(n)
            for col in ("pop", "lab"):
                if col in st and st[col].notna().any():
                    r[f"median_by_{col}_{study}"] = pd.Series(n, index=st[col][st.primary]).groupby(level=0) \
                        .median().to_dict()
            hits.append(summ[setting]["hits"].assign(setting=setting, study=study))
        for kind in ("enr", "gained"):
            for c in CLASSES:
                per = pd.concat([summ[setting][kind][c] for _, summ in per_study.values()])
                r[f"{kind}_{c}"] = enrichment(per, inds)
        reps = {k: v for _, summ in per_study.values() for k, v in summ[setting]["reps"].items()}
        rng = np.random.default_rng(SEED)
        r["replication"] = {k: replication(reps, v, rng) for k, v in pairs.items()}
        print(setting, json.dumps({k: r[k] for k in ("null_Geuvadis", "null_MAGE", "enr_pm20", "gained_pm20")},
                                  default=float), flush=True)
    pd.concat(hits).to_csv(f"{out}.outlier_variants.tsv", sep="\t", index=False)
    Path(f"{out}.json").write_text(json.dumps(res, indent=1, default=float))


if __name__ == "__main__":
    main(sys.argv[1:])
