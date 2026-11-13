#!/usr/bin/env python3
"""H13 report: realism, speed and aligner-by-simulator tables from a simbench run (stdlib).

    simbench_table.py <simbench_dir>   -> <dir>/report/tables.md + all.json

Realism cell = distance to the held-out real run (D_KS / W_1/IQR, or JSD bits). `floor` = the training
run vs the same held-out run (real-vs-real). A cell passes (P) when d <= max(threshold, floor) on every
component (H4b gate: 0.10 for D_KS and W_1/IQR, 0.02 bits for JSD). Quality metrics of FASTA-only
simulators (constant quality) are shown but marked `fa`.
"""
import glob
import json
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import simbench_metrics  # noqa: E402

PLATS = {"sr": ["ERR188383", ["ERR188052"]], "cdna": ["cdna_train", ["cdna_test"]],
         "drna": ["rna004_train", ["rna004_hek", "rna004_uhrr"]], "hifi": ["hifi_train", ["hifi_test"]]}
FASTA_ONLY = {"polyester", "isoseqsim"}
SR_ALN, LR_ALN = ["pulsar", "star", "hisat2", "minimap2"], ["pulsar", "minimap2"]


def load(p):
    try:
        with open(p) as fh:
            return json.load(fh)
    except (OSError, ValueError):
        return None


def realism_cells(rep):
    out = {}
    for m in rep.get("continuous", []):
        out[m["id"]] = ("c", m["d_ks"], m["w1_iqr"])
    for m in rep.get("discrete", []):
        out[m["id"]] = ("d", m["jsd_bits"], None)
    return out


def passes(c, floor):
    if c[0] == "c":
        f = floor or ("c", 0, 0)
        return c[1] <= max(0.10, f[1]) and c[2] <= max(0.10, f[2])
    f = floor or ("d", 0, None)
    return c[1] <= max(0.02, f[1])


def passes_strict(c, floor):
    """No threshold slack: every component <= the real-vs-real floor."""
    if floor is None:
        return False
    return c[1] <= floor[1] and (c[0] == "d" or c[2] <= floor[2])


def fmt(c):
    if c is None:
        return "—"
    return f"{c[1]:.3f} / {c[2]:.3f}" if c[0] == "c" else f"{c[1]:.4f}"


def parse_time(p):
    t = {}
    if not os.path.exists(p):
        return None
    for line in open(p):
        if "Elapsed (wall clock)" in line:
            v = line.rsplit(" ", 1)[1].strip().split(":")
            t["wall_s"] = sum(float(x) * 60 ** i for i, x in enumerate(reversed(v)))
        elif "Maximum resident set size" in line:
            t["rss_gib"] = int(line.split(":")[1]) / 1024 ** 2
        elif "Percent of CPU" in line:
            t["cpu_pct"] = line.split(":")[1].strip()
        elif "Exit status" in line:
            t["exit"] = int(line.split(":")[1])
    return t


def sims_of(b, plat):
    return sorted(os.path.basename(d) for d in glob.glob(f"{b}/norm/{plat}/*") if os.path.isdir(d))


def realism_tables(b, md, allj):
    for plat, (train, tests) in PLATS.items():
        R = f"{b}/realism/{plat}"
        sims = sims_of(b, plat)
        for test in tests:
            floor = load(f"{R}/real_{train}_vs_{test}.json")
            fc = realism_cells(floor) if floor else {}
            reps = {s: load(f"{R}/{s}_vs_{test}.json") for s in sims}
            reps = {s: realism_cells(r) for s, r in reps.items() if r}
            if not reps:
                continue
            metrics = list(fc) or list(next(iter(reps.values())))
            md.append(f"\n### Realism `{plat}` vs held-out `{test}` (floor = `{train}` vs `{test}`)\n")
            md.append("| metric | floor | " + " | ".join(reps) + " |")
            md.append("|---|---|" + "---|" * len(reps))
            npass, nstrict = defaultdict(int), defaultdict(int)
            for m in metrics:
                row = [m, fmt(fc.get(m))]
                for s, cells in reps.items():
                    c = cells.get(m)
                    ok = c is not None and passes(c, fc.get(m))
                    npass[s] += ok
                    nstrict[s] += c is not None and passes_strict(c, fc.get(m))
                    tag = " fa" if s in FASTA_ONLY and m.startswith("quality") else ""
                    row.append(f"{fmt(c)}{' P' if ok else ''}{tag}")
                md.append("| " + " | ".join(row) + " |")
            md.append("| **cells within floor** (H4b gate) | | " + " | ".join(f"{npass[s]}/{len(metrics)}" for s in reps) + " |")
            md.append("| cells <= floor, no threshold | | " + " | ".join(f"{nstrict[s]}/{len(metrics)}" for s in reps) + " |")
            allj.setdefault("realism", {})[f"{plat}:{test}"] = {"floor": fc, "sims": reps, "pass": dict(npass), "strict": dict(nstrict)}
            extras(b, plat, train, test, sims, md, allj)


def extras(b, plat, train, test, sims, md, allj):
    R = f"{b}/realism/{plat}"
    real = load(f"{R}/real_{test}.metrics.json")
    if not real:
        return
    rows = {}
    tr = load(f"{R}/real_{train}.metrics.json")
    if tr:
        rows["train(real)"] = simbench_metrics.compare(tr, real)
    for s in sims:
        m = load(f"{R}/{s}.metrics.json")
        if m:
            rows[s] = simbench_metrics.compare(m, real)
    keys = ["region_jsd", "jx_annot_jsd", "overhang_jsd", "gc_jsd", "genebody_jsd", "txcov_jsd"]
    md.append(f"\nExtra metrics `{plat}` vs `{test}` (JSD bits; last rows: values, real = "
              f"intronic {real_frac(real, 'intronic')}, unannotated jx {real_frac(real, 'unannotated')})\n")
    md.append("| metric | " + " | ".join(rows) + " |")
    md.append("|---|" + "---|" * len(rows))
    for k in keys:
        md.append(f"| {k} | " + " | ".join(f"{r[k]:.4f}" if r[k] is not None else "—" for r in rows.values()) + " |")
    for k in ("sim_intronic", "sim_intergenic", "sim_unannot_jx", "sim_genebody_3p_5p"):
        md.append(f"| {k[4:]} | " + " | ".join(f"{r[k]:.3f}" if r[k] is not None else "—" for r in rows.values()) + " |")
    allj.setdefault("extras", {})[f"{plat}:{test}"] = rows


def real_frac(d, k):
    reg = d["region"] if k == "intronic" else d["jx_annot"]
    t = sum(reg.values())
    return f"{reg.get(k, 0) / t:.3f}" if t else "—"


def speed_table(b, md, allj):
    md.append("\n### Simulation speed and memory (`/usr/bin/time -v`)\n")
    md.append("| platform | simulator | reads | wall s | peak RSS GiB | CPU % | exit |")
    md.append("|---|---|---|---|---|---|---|")
    for plat in PLATS:
        for p in sorted(glob.glob(f"{b}/sim/{plat}/*.time")):
            s = os.path.basename(p)[:-5]
            t = parse_time(p)
            if not t:
                continue
            n = "2M pairs" if plat == "sr" else "100k"
            md.append(f"| {plat} | {s} | {n} | {t.get('wall_s', 0):.0f} | {t.get('rss_gib', 0):.2f} | "
                      f"{t.get('cpu_pct', '?')} | {t.get('exit', '?')} |")
            allj.setdefault("speed", {})[f"{plat}:{s}"] = t


def aligner_tables(b, md, allj):
    keys = [("map_f1", "map F1"), ("map_recall", "map recall"), ("read_jx_recall", "read jx recall"),
            ("read_jx_precision", "read jx prec."), ("jxset_f1", "jx-set F1")]
    for plat in PLATS:
        alns = SR_ALN if plat == "sr" else LR_ALN
        sims = sims_of(b, plat)
        if not sims:
            continue
        md.append(f"\n### Aligners on each simulator's truth: `{plat}` (rank of PULSAR in brackets)\n")
        md.append("| simulator | metric | " + " | ".join(alns) + " | PULSAR rank |")
        md.append("|---|---|" + "---|" * (len(alns) + 1))
        for s in sims:
            sc = {a: load(f"{b}/scores/{plat}/{s}/{a}.json") for a in alns}
            for k, name in keys:
                vals = {a: (sc[a] or {}).get(k) for a in alns}
                have = {a: v for a, v in vals.items() if v is not None}
                if not have:
                    continue
                order = sorted(have, key=lambda a: -have[a])
                rank = order.index("pulsar") + 1 if "pulsar" in have else None
                cells = [f"**{v:.4f}**" if a == order[0] else f"{v:.4f}" if v is not None else "—" for a, v in vals.items()]
                md.append(f"| {s} | {name} | " + " | ".join(cells) + f" | {rank}/{len(have)} |")
                allj.setdefault("aligners", {}).setdefault(f"{plat}:{s}", {})[k] = vals


def novel_table(b, md, allj):
    """Junctions of SQANTI-SIM's hidden transcripts, aligners given the reduced GTF (stage `novel`)."""
    rows = sorted(glob.glob(f"{b}/scores_novel/*/*/*.json"))
    if not rows:
        return
    md.append("\n### Novel junctions (aligners given the SQANTI-SIM reduced GTF)\n")
    md.append("| platform | simulator | aligner | novel truth jx | novel read jx recall | novel jx-set recall | "
              "false novel jx | map F1 | read jx prec. |")
    md.append("|---|---|---|---|---|---|---|---|---|")
    for p in rows:
        d = load(p)
        if not d:
            continue
        plat, sim, aln = p.split("/")[-3], p.split("/")[-2], os.path.basename(p)[:-5]
        md.append(f"| {plat} | {sim} | {aln} | {d.get('novel_truth_junctions')} | {d.get('novel_read_jx_recall', 0):.4f} | "
                  f"{d.get('novel_jxset_recall', 0):.4f} | {d.get('novel_aln_junctions_false')} | {d['map_f1']:.4f} | "
                  f"{d['read_jx_precision']:.4f} |")
        allj.setdefault("novel", {})[f"{plat}:{sim}:{aln}"] = d


def main():
    b = sys.argv[1]
    md, allj = ["# H13 tables (generated by simbench_table.py)"], {}
    realism_tables(b, md, allj)
    speed_table(b, md, allj)
    aligner_tables(b, md, allj)
    novel_table(b, md, allj)
    os.makedirs(f"{b}/report", exist_ok=True)
    with open(f"{b}/report/tables.md", "w") as fh:
        fh.write("\n".join(md) + "\n")
    with open(f"{b}/report/all.json", "w") as fh:
        json.dump(allj, fh, indent=1, sort_keys=True)
    print("\n".join(md))


if __name__ == "__main__":
    main()
