#!/usr/bin/env python3
"""H19: check the SCN1A poison-exon run (simB1) against the model and the psi = 0 baseline (simB0), stdlib only.

    annot_poison_check.py <annot root>    -> JSON on stdout (gates 2-5 of experiments/HYPOTHESES.md H19)
    annot_poison_check.py selftest

Inputs under the root: simB{0,1}/truth_events.tsv, truth_reads.tsv, truth_junctions.tsv and
B/pulsar{0,1}.fraser.tsv, B/pulsar{0,1}.genes.tsv (annot_bench.sh simB / alignB).
"""
import json
import math
import sys

Z99 = 2.5758


def rows(path):
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            yield dict(zip(head, line.rstrip("\n").split("\t")))


def binom_ci(k, n):
    p = k / n if n else 0.0
    h = Z99 * math.sqrt(p * (1 - p) / n) if n else 1.0
    return p, p - h, p + h


def ratio_ci(a, b):
    """a / b with a 99% CI from Poisson counts (delta method on the log ratio)."""
    r = a / b
    h = Z99 * math.sqrt(1 / a + 1 / b)
    return r, r * math.exp(-h), r * math.exp(h)


def params(s):
    return dict(kv.split("=", 1) for kv in s.split(";") if "=" in kv)


def family_psi(reads_path, gene, copies, suffix):
    """Per haplotype (copies, parents) read counts among the target isoform families."""
    parents = {c[: -len(suffix)] for c in copies}
    out = {"1": [0, 0], "2": [0, 0]}
    for r in rows(reads_path):
        if r["gene_id"] != gene or r["haplotype"] not in out:
            continue
        if r["tx_id"] in copies:
            out[r["haplotype"]][0] += 1
        elif r["tx_id"] in parents:
            out[r["haplotype"]][1] += 1
    return out


def event_junctions(jx_path, gene, start0, end0):
    """Most-read inclusion junctions (left, right of the exon) of `gene` and the skip junction they replace.
    Matched by coordinates: a junction row names the first isoform that has it, which may be an annotated one."""
    left, right = {}, {}
    for r in rows(jx_path):
        if r["gene_id"] != gene:
            continue
        s, e = int(r["intron_start_0b"]), int(r["intron_end_0b"])
        if e == start0:
            left[(r["chrom"], s, e)] = int(r["read_count"])
        elif s == end0:
            right[(r["chrom"], s, e)] = int(r["read_count"])
    jl, jr = max(left, key=left.get), max(right, key=right.get)
    return jl, jr, (jl[0], jl[1], jr[2])


def junction_reads(jx_path, keys):
    got = {k: 0 for k in keys}
    for r in rows(jx_path):
        k = (r["chrom"], int(r["intron_start_0b"]), int(r["intron_end_0b"]))
        if k in got:
            got[k] = int(r["read_count"])
    return got


def fraser_reads(path, keys):
    got = {k: 0 for k in keys}
    for r in rows(path):
        k = (r["chrom"], int(r["donor_0b"]), int(r["acceptor_0b"]))
        if k in got:
            got[k] += int(r["n_split"])
    return got


def inclusion(c, jl, jr, js):
    inc = (c[jl] + c[jr]) / 2
    return binom_ci(round(inc), round(inc) + c[js])


def gene_count(path, gene):
    return next(int(r["raw_fragments"]) for r in rows(path) if r["gene_id"] == gene)


def check(root):
    ev = [next(rows(f"{root}/simB{i}/truth_events.tsv")) for i in (0, 1)]
    e1 = ev[1]
    p = params(e1["params"])
    copies = set(e1["event_tx_ids"].split(","))
    suffix = "." + e1["event_id"]
    out = {"nmd_targets": p["nmd_targets"], "gate2": int(p["nmd_targets"].split("/")[0]) >= 1}
    obs = int(e1["obs_mols_h1"]) + int(e1["obs_mols_h2"])
    gene = int(e1["gene_mols_h1"]) + int(e1["gene_mols_h2"])
    share = binom_ci(obs, gene)
    want = float(e1["expected_obs_share"])
    out["obs_share"] = {"observed": share, "expected": want, "pass": share[1] <= want <= share[2]}
    fam = family_psi(f"{root}/simB1/truth_reads.tsv", e1["gene_id"], copies, suffix)
    out["family_psi"], g3 = {}, out["obs_share"]["pass"]
    for h in ("1", "2"):
        o, w = binom_ci(fam[h][0], sum(fam[h])), float(p[f"psi_obs_h{h}"])
        out["family_psi"][f"h{h}"] = {"reads": fam[h], "observed": o, "expected": w, "pass": o[1] <= w <= o[2]}
        g3 &= o[1] <= w <= o[2]
    out["gate3"] = g3
    out["gene_scale"], g4 = {}, True
    for h in ("1", "2"):
        r = ratio_ci(int(e1[f"gene_mols_h{h}"]), int(ev[0][f"gene_mols_h{h}"]))
        w = float(p[f"gene_scale_h{h}"])
        out["gene_scale"][f"h{h}"] = {"observed": r, "expected": w, "pass": r[1] <= w <= r[2]}
        g4 &= r[1] <= w <= r[2]
    out["gate4"] = g4
    jl, jr, js = event_junctions(f"{root}/simB1/truth_junctions.tsv", e1["gene_id"], int(e1["start_0b"]), int(e1["end_0b"]))
    keys = (jl, jr, js)
    truth = [junction_reads(f"{root}/simB{i}/truth_junctions.tsv", keys) for i in (0, 1)]
    calls = [fraser_reads(f"{root}/B/pulsar{i}.fraser.tsv", keys) for i in (0, 1)]
    within = all(abs(calls[1][k] - truth[1][k]) <= 0.1 * truth[1][k] for k in (jl, jr))
    inc = [inclusion(c, jl, jr, js) for c in calls]
    tg = [gene_count(f"{root}/B/pulsar{i}.genes.tsv", e1["gene_id"]) for i in (0, 1)]
    pr, tr = ratio_ci(tg[1], tg[0]), gene / (int(ev[0]["gene_mols_h1"]) + int(ev[0]["gene_mols_h2"]))
    out["pulsar"] = {
        "junctions": {"left": jl, "right": jr, "skip": js},
        "truth_reads": [[t[k] for k in keys] for t in truth], "pulsar_reads": [[c[k] for k in keys] for c in calls],
        "inclusion_baseline": inc[0], "inclusion_event": inc[1],
        "gene_fragments": tg, "gene_ratio": pr, "truth_gene_ratio": tr,
    }
    out["gate5"] = within and inc[1][1] > inc[0][2] and pr[1] <= tr <= pr[2]
    return out


def selftest():
    assert abs(binom_ci(50, 100)[0] - 0.5) < 1e-12 and binom_ci(50, 100)[1] < 0.5 - 0.12
    r, lo, hi = ratio_ci(800, 1000)
    assert abs(r - 0.8) < 1e-12 and lo < 0.8 < hi and hi < 1.0
    assert params("a=1;b=x=2") == {"a": "1", "b": "x=2"}
    c = {"l": 10, "r": 30, "s": 80}
    assert abs(inclusion(c, "l", "r", "s")[0] - 0.2) < 1e-12
    print("selftest ok")


if __name__ == "__main__":
    if sys.argv[1:] == ["selftest"]:
        selftest()
    else:
        print(json.dumps(check(sys.argv[1]), indent=1))
