#!/usr/bin/env python3
"""H7d arm-by-arm table for H7b (outputs of h7d_score_h7b.sh).

    python3 -I h7d_table.py <twopass_dir> <learnjx_dir>
Native rows: PULSAR's own --out-fraser/--out-counts over 24 samples (median / min).
BAM rows: one counter for every arm (H10 junction counter, featureCounts) on CTRL_01 + CASE_01..04.
"""
import json
import statistics as st
import sys
from pathlib import Path

T, L = Path(sys.argv[1]), Path(sys.argv[2])
ARMS = ("pulsar_op", "pulsar_tp", "star2", "star1", "hisat2", "hisat2_2p")
FIVE = ("CTRL_01", "CASE_01", "CASE_02", "CASE_03", "CASE_04")


def load(p):
    return json.loads(p.read_text()) if p.exists() else None


def mm(v):
    return f"{st.median(v):.4f} / {min(v):.4f}" if v else "-"


def native(d):
    jx = [load(p) for p in sorted(d.glob("*.junctions.json"))]
    cn = [load(p) for p in sorted(d.glob("*.counts.json"))]
    aln = {s: load(d / f"{s}.alignment.json") for s in ("CASE_01", "CTRL_01")}
    return {
        "n": len(jx),
        "ann_recall": mm([j["annotated"]["recall"] for j in jx]),
        "precision": mm([j["precision"] for j in jx]),
        "split_pearson": mm([j["annotated"]["split"]["pearson_log1p"] for j in jx]),
        "gene_pearson": mm([c["genes"]["pearson_log1p"] for c in cn]),
        "mapping_f1 CASE_01/CTRL_01": " / ".join(f"{a['mapping_f1']:.4f}" if a else "-" for a in aln.values()),
        "deep_intronic": load(d / "deep_intronic.json"),
    }


print("## native (24 samples)")
for name, d in (("pulsar_op", L / "h7bA/scores"), ("pulsar_tp", T / "h7b_tp/scores")):
    print(name, json.dumps(native(d)))
print((T / "h7b_tp/scores/fpj.txt").read_text().splitlines()[-4:])
print("\n## BAM-based (CTRL_01 + CASE_01..04)")
print("arm\tann_recall\tprecision\tsplit_pearson\tgene_pearson_fc\tfalse_jx>=3 all/nc (sum of 5)\tmapping_f1 CASE_01/CTRL_01")
for a in ARMS:
    B = T / "h7b_bam"
    jx = [load(B / f"{s}.{a}.junctions.json") for s in FIVE]
    cn = [load(B / f"{s}.{a}.counts_fc.json") for s in FIVE]
    fj = [tuple(map(int, (B / f"{s}.{a}.fjx").read_text().split())) for s in FIVE if (B / f"{s}.{a}.fjx").exists()]
    al = [load(B / f"{s}.{a}.alignment.json") for s in ("CASE_01", "CTRL_01")]
    jx, cn = [j for j in jx if j], [c for c in cn if c]
    print(a, mm([j["annotated"]["recall"] for j in jx]), mm([j["precision"] for j in jx]),
          mm([j["annotated"]["split"]["pearson_log1p"] for j in jx]), mm([c["genes"]["pearson_log1p"] for c in cn]),
          f"{sum(x[0] for x in fj)}/{sum(x[1] for x in fj)}",
          " / ".join(f"{x['mapping_f1']:.4f}" if x else "-" for x in al), sep="\t")
print("\n## pseudoexon fragments")
print((T / "h7b_all/pseudoexon_junction_counts.tsv").read_text())
