#!/usr/bin/env python3
"""H14: junction-outlier caller calibration — floor grid vs beta-binomial on PULSAR `--out-fraser` tables.

    python3 -I h14_jcal.py      # selftest (regression test of the threshold logic)
Library for h14_sim.py (simulated cohorts) and h14_real.py (Geuvadis/MAGE).

Floor caller (`h7c_events.py::junction_calls` generalised): J = intron Jaccard (absent = 0), junction kept
if n_split >= 3 in some sample; call |ΔJ| >= 0.1 (ΔJ = J - cohort median), |ΔJ| / max(1.4826 MAD, f) >= z,
up-calls n_split >= m, down-calls denominator >= 10. Current setting: f 0.05, z 3, m 3.
Beta-binomial (BB): k = n_split, N = total_denom (absent row: the sample's split reads at the two splice
sites); per junction μ, ρ by moments on a trimmed reference set (10% largest |ΔJ| dropped), ρ shrunk on the
logit scale toward a trend in log mean N (weight S / (S + 10)); two-sided p, BH per sample over cells with
N >= 3 (cells outside the candidate set count as p = 1, which is conservative); call padj < α with the same
ΔJ and read filters. See results/H14_junction_threshold.md (pre-registration).
"""
import math
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import expit, logit
from scipy.stats import betabinom

CHROMS = {f"chr{c}": i for i, c in enumerate(list(range(1, 23)) + ["X", "Y"], 1)}
FLOOR = [("floor", f, z, m) for f in (0.01, 0.02, 0.033, 0.05) for z in (2.5, 3.0, 4.0) for m in (3, 5)]
BB = [("bb", a, None, m) for a in (0.05, 0.1) for m in (3, 5)]
SETTINGS = FLOOR + BB
CURRENT = ("floor", 0.05, 3.0, 3)
CHOSEN = ("bb", 0.05, None, 3)  # H14 pre-registered decision rule (results/H14_junction_threshold.md)
MIN_DELTA, MIN_DOWN_DENOM, CHUNK = 0.1, 10, 4000


def name(s):
    kind, a, z, m = s
    return f"floor_f{a}_z{z:g}_m{m}" if kind == "floor" else f"bb_a{a}_m{m}"


def read_one(path):
    d = pd.read_csv(path, sep="\t", usecols=["chrom", "donor_0b", "acceptor_0b", "n_split", "total_denom", "jaccard"])
    c = d.chrom.map(CHROMS)
    d = d[c.notna()]
    lo = np.minimum(d.donor_0b, d.acceptor_0b).to_numpy(np.int64)
    hi = np.maximum(d.donor_0b, d.acceptor_0b).to_numpy(np.int64)
    key = (c[c.notna()].to_numpy(np.int64) << 56) | (lo << 28) | hi
    return pd.DataFrame({"key": key, "n": d.n_split.to_numpy(np.int32), "N": d.total_denom.to_numpy(np.int32),
                         "J": d.jaccard.to_numpy(np.float32)})


def load_rows(paths, threads=8):
    """Long table (si, key, n, N, J) of all samples; duplicate keys keep the row with most split reads."""
    with Pool(threads) as pool:
        frames = pool.map(read_one, paths)
    for i, f in enumerate(frames):
        f["si"] = np.int32(i)
    rows = pd.concat(frames, ignore_index=True)
    rows = rows.sort_values(["si", "key", "n"]).drop_duplicates(["si", "key"], keep="last")
    return rows


def site_sums(rows, jkeys, shift, n_samples):
    """Per junction-site (start if shift=28 else end) x sample split-read sums over all rows."""
    mask = (1 << 28) - 1
    site = lambda k: (k >> 56 << 28) | ((k >> shift) & mask)  # noqa: E731
    uniq, j_idx = np.unique(site(jkeys), return_inverse=True)
    r_site = site(rows.key.to_numpy())
    pos = np.clip(np.searchsorted(uniq, r_site), 0, len(uniq) - 1)
    ok = uniq[pos] == r_site
    sums = np.zeros((len(uniq), n_samples), np.float32)
    np.add.at(sums, (pos[ok], rows.si.to_numpy()[ok]), rows.n.to_numpy()[ok])
    return sums, j_idx


def dense(rows_chunk, j0, nj, n_samples):
    out = {k: np.zeros((nj, n_samples), np.float32) for k in ("J", "n", "N")}
    r, c = rows_chunk.jid.to_numpy() - j0, rows_chunk.si.to_numpy()
    for k in out:
        out[k][r, c] = rows_chunk[k].to_numpy()
    out["present"] = np.zeros((nj, n_samples), bool)
    out["present"][r, c] = True
    return out


def bb_moments(k, N, dev, ref):
    """Per-junction μ, raw ρ, mean N, informative samples, from a trimmed reference set."""
    kr, Nr, dr = k[:, ref], N[:, ref], dev[:, ref]
    t = max(1, math.ceil(0.1 * ref.sum()))
    keep = np.ones(dr.shape, bool)
    np.put_along_axis(keep, np.argpartition(dr, -t, axis=1)[:, -t:], False, axis=1)
    sk, sN = (kr * keep).sum(1), (Nr * keep).sum(1)
    mu = (sk + 0.5) / (sN + 1.0)
    has = keep & (Nr >= 1)
    p = np.divide(kr, Nr, out=np.zeros_like(kr), where=Nr >= 1)
    s = (Nr * (p - mu[:, None]) ** 2 * has).sum(1)
    n_i = has.sum(1)
    denom = ((Nr - 1) * has).sum(1)
    rho = np.divide(s / (mu * (1 - mu)) - n_i, denom, out=np.full_like(mu, np.nan), where=denom > 0)
    info = (keep & (kr > 0)).sum(1) >= 3
    rho = np.where(info, np.clip(rho, 1e-4, 0.5), np.nan)
    mean_n = np.divide(sN, keep.sum(1), out=np.zeros_like(sN), where=keep.sum(1) > 0)
    return mu, rho, mean_n, n_i


def chunk_cells(d, sa, sb, ref, j0):
    """Candidate cells (superset of every setting's calls) and per-junction BB moments for one chunk."""
    J, n, Nrow, present = d["J"], d["n"], d["N"], d["present"]
    med = np.median(J[:, ref], axis=1, keepdims=True)
    sd = 1.4826 * np.median(np.abs(J[:, ref] - med), axis=1, keepdims=True)
    delta = J - med
    nbb = np.where(present, Nrow, sa + sb)
    cand = (np.abs(delta) >= MIN_DELTA) & np.where(delta > 0, n >= 3, Nrow >= MIN_DOWN_DENOM)
    r, c = np.nonzero(cand)
    cells = pd.DataFrame({"jid": (r + j0).astype(np.int64), "si": c.astype(np.int32), "delta": delta[r, c],
                          "sd": np.broadcast_to(sd, J.shape)[r, c], "k": n[r, c], "nbb": nbb[r, c],
                          "dn": Nrow[r, c]})
    mom = bb_moments(n, nbb, np.abs(delta), ref)
    return cells, mom, (nbb >= 3).sum(0), nbb


def shrink_rho(rho, mean_n, n_i):
    info = np.isfinite(rho)
    x, y = np.log1p(mean_n[info]), logit(rho[info])
    edges = np.unique(np.quantile(x, np.linspace(0, 1, 21))) if info.sum() else np.array([0.0, 1.0])
    b_all = np.clip(np.digitize(np.log1p(mean_n), edges[1:-1]), 0, len(edges) - 2)
    b_inf = b_all[info]
    glob = np.median(y) if len(y) else logit(0.01)
    trend = np.array([np.median(y[b_inf == b]) if (b_inf == b).any() else glob for b in range(len(edges) - 1)])
    t = trend[b_all]
    w = np.where(info, n_i / (n_i + 10.0), 0.0)
    return expit(w * np.where(info, logit(np.where(info, rho, 0.5)), 0) + (1 - w) * t)


def bb_pvalues(cells, mu, rho, m_tests):
    m, r = mu[cells.jid.to_numpy()], rho[cells.jid.to_numpy()]
    a, b = m * (1 - r) / r, (1 - m) * (1 - r) / r
    k, N = cells.k.to_numpy(), np.maximum(cells.nbb.to_numpy(), cells.k.to_numpy())
    p = np.minimum(1.0, 2 * np.minimum(betabinom.cdf(k, N, a, b), betabinom.sf(k - 1, N, a, b)))
    cells["p"] = p
    o = cells.sort_values(["si", "p"], kind="stable")
    rank = o.groupby("si").cumcount().to_numpy() + 1
    mt = np.maximum(m_tests[o.si.to_numpy()], o.groupby("si").p.transform("size").to_numpy())
    adj = pd.Series(np.minimum(o.p.to_numpy() * mt / rank, 1.0), index=o.index)
    cells["padj"] = adj[::-1].groupby(o.si[::-1]).cummin()[::-1].reindex(cells.index)
    return cells


def cohort_cells(paths, ref=None, threads=8, on_chunk=None, on_junctions=None):
    """All candidate cells of a cohort with floor and BB statistics. `ref`: samples defining the null."""
    rows = load_rows(paths, threads)
    S = len(paths)
    ref = np.ones(S, bool) if ref is None else np.asarray(ref)
    keep = rows.groupby("key").n.transform("max") >= 3
    jkeys = np.unique(rows.key[keep].to_numpy())
    inv = {v: k for k, v in CHROMS.items()}
    junctions = pd.DataFrame({"chrom": [inv[c] for c in (jkeys >> 56).tolist()],
                              "a": (jkeys >> 28) & ((1 << 28) - 1), "b": jkeys & ((1 << 28) - 1)})
    if on_junctions:
        on_junctions(junctions)
    sa, ia = site_sums(rows, jkeys, 28, S)
    sb, ib = site_sums(rows, jkeys, 0, S)
    rows = rows[keep].copy()
    rows["jid"] = np.searchsorted(jkeys, rows.key.to_numpy())
    rows = rows.sort_values("jid")
    starts = np.searchsorted(rows.jid.to_numpy(), np.arange(0, len(jkeys) + CHUNK, CHUNK))
    out, moms, m_tests = [], [], np.zeros(S, np.int64)
    for ci, j0 in enumerate(range(0, len(jkeys), CHUNK)):
        nj = min(CHUNK, len(jkeys) - j0)
        d = dense(rows.iloc[starts[ci]:starts[ci + 1]], j0, nj, S)
        cells, mom, mt, nbb = chunk_cells(d, sa[ia[j0:j0 + nj]], sb[ib[j0:j0 + nj]], ref, j0)
        out.append(cells)
        moms.append(np.vstack(mom))
        m_tests += mt
        if on_chunk:
            on_chunk(j0, nj, nbb)
    mu, rho, mean_n, n_i = np.hstack(moms)
    cells = bb_pvalues(pd.concat(out, ignore_index=True), mu, shrink_rho(rho, mean_n, n_i), m_tests)
    return cells, junctions, m_tests


def call_mask(cells, s):
    kind, a, z, m = s
    reads = np.where(cells.delta > 0, cells.k >= m, cells.dn >= MIN_DOWN_DENOM)
    base = (np.abs(cells.delta) >= MIN_DELTA) & reads
    if kind == "floor":
        return base & (np.abs(cells.delta) / np.maximum(cells.sd, a) >= z)
    return base & (cells.padj < a)


def score(cells, s):
    """Ranking score for PR curves (higher = more outlying) among cells passing the ΔJ and read filters."""
    kind, a, _, m = s
    reads = np.where(cells.delta > 0, cells.k >= m, cells.dn >= MIN_DOWN_DENOM)
    sc = np.abs(cells.delta) / np.maximum(cells.sd, a) if kind == "floor" else -np.log10(np.maximum(cells.p, 1e-300))
    return np.where(reads, sc, -np.inf)


def selftest():
    """Regression test of the threshold logic: a novel junction at ΔJ 0.12 (truth J 0.12-0.17 misses)."""
    cells = pd.DataFrame({"delta": [0.12, 0.16, 0.12, -0.2, 0.3], "sd": [0.0, 0.0, 0.08, 0.0, 0.0],
                          "k": [6, 6, 6, 0, 2], "dn": [50, 40, 50, 30, 7], "p": [1e-9] * 5, "padj": [1e-6] * 5})
    got = {name(s): call_mask(cells, s).tolist() for s in (CURRENT, ("floor", 0.033, 3.0, 3), ("bb", 0.1, None, 3))}
    assert got["floor_f0.05_z3_m3"] == [False, True, False, True, False], got  # effective ΔJ >= 0.15
    assert got["floor_f0.033_z3_m3"] == [True, True, False, True, False], got  # effective ΔJ >= 0.10
    assert got["bb_a0.1_m3"] == [True, True, True, True, False], got
    k = np.array([[0, 0, 0, 0, 0, 0, 0, 0, 0, 8], [3, 4, 5, 3, 4, 5, 3, 4, 5, 4]], np.float32)
    N = np.full_like(k, 50)
    mu, rho, _, _ = bb_moments(k, N, np.abs(k / N - np.median(k / N, 1, keepdims=True)), np.ones(10, bool))
    assert mu[0] < 0.01 and np.isnan(rho[0]) and abs(mu[1] - 0.08) < 0.01, (mu, rho)
    selftest_cohort()
    print("selftest ok")


def selftest_cohort():
    """End to end on 12 synthetic samples: a junction absent in 11 controls at ΔJ 0.12 in sample 0 is missed by
    the old floor caller and called by CHOSEN; a junction with ordinary spread across samples is called by neither."""
    import tempfile  # noqa: PLC0415

    hdr = "sample_id\tchrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\tu_nonsplit\ttotal_denom\tjaccard\n"
    with tempfile.TemporaryDirectory() as tmp:
        paths = []
        for i in range(12):
            rows = [("chr1", 1000, 2000, 44 + i % 3, 6), ("chr1", 1000, 3000, 6 + i % 4, 2)]
            if i == 0:
                rows.append(("chr1", 1000, 2500, 6, 0))
            p = Path(tmp) / f"s{i}.fraser.tsv"
            d_sum = sum(r[3] for r in rows)
            p.write_text(hdr + "".join(f"S\t{c}\t{a}\t{b}\t+\t{n}\t{u}\t{d_sum + u}\t{n / (d_sum + u):.4f}\n"
                                        for c, a, b, n, u in rows))
            paths.append(p)
        cells, junctions, _ = cohort_cells(paths, threads=1)
    key = lambda s: {(int(cells.si[k]), int(junctions.b[cells.jid[k]])) for k in np.nonzero(call_mask(cells, s))[0]}  # noqa: E731
    assert (0, 2500) in key(CHOSEN) and (0, 2500) not in key(CURRENT), (key(CHOSEN), key(CURRENT))
    assert not any(b == 3000 for _, b in key(CHOSEN)), key(CHOSEN)


if __name__ == "__main__":
    selftest()
