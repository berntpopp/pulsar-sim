#!/usr/bin/env python3
"""H15: novel-junction table by novelty class and source, stdlib only.

    annot_novel_table.py <simA dir> <scores dir> <aligner>=<bam> ...   -> JSON on stdout
    annot_novel_table.py selftest

Truth junctions with >= 1 read are split by truth_junction_novelty.tsv class (nic / nnc) and source
(`isoform` = a junction of an annotated isoform hidden from aligner.gtf, `noise` = splicing noise).
Gate 3: the scorer's class (simbench_score.novelty on aligner.gtf alone) equals the simulator's for every
such junction. Set recall per cell from each BAM's primary spliced alignments; read-level metrics and false
novel junctions come from simbench_score.py's JSON (<scores dir>/<aligner>.json).
"""
import json
import os
import re
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from simbench_score import gtf_introns, novelty  # noqa: E402

CIG = re.compile(r"(\d+)([MIDNSHP=X])")
SHORT = {"annotated": "annotated", "novel_in_catalog": "nic", "novel_not_in_catalog": "nnc"}


def tsv(path):
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(head, line.rstrip("\n").split("\t"))) for line in fh]


def bam_junctions(bam):
    st = os.environ.get("SAMTOOLS", "samtools")
    p = subprocess.Popen([st, "view", "-F", "0x904", bam], stdout=subprocess.PIPE, text=True)
    out = set()
    for line in p.stdout:
        f = line.split("\t", 6)
        if "N" not in f[5]:
            continue
        r = int(f[3]) - 1
        for n, op in CIG.findall(f[5]):
            n = int(n)
            if op == "N":
                out.add((f[2], r, r + n))
            if op in "MDN=X":
                r += n
    p.wait()
    return out


def truth_cells(sim):
    cls = {r["junction_id"]: SHORT[r["novelty"]] for r in tsv(f"{sim}/truth_junction_novelty.tsv")}
    known = gtf_introns(f"{sim}/aligner.gtf")
    starts, ends = {(c, a) for c, a, _ in known}, {(c, b) for c, _, b in known}
    cells, disagree = {}, 0
    for r in tsv(f"{sim}/truth_junctions.tsv"):
        if int(r["read_count"]) == 0:
            continue
        j = (r["chrom"], int(r["intron_start_0b"]), int(r["intron_end_0b"]))
        k = cls[r["junction_id"]]
        disagree += novelty(j, known, starts, ends) != k
        if k != "annotated":
            src = "noise" if r["event_kind"] == "splicing_noise" else "isoform"
            cells.setdefault((k, src), set()).add(j)
    return cells, disagree


def table(sim, scores, bams):
    cells, disagree = truth_cells(sim)
    out = {"gate3_disagreements": disagree, "truth": {f"{k}/{s}": len(v) for (k, s), v in sorted(cells.items())}}
    for a, bam in bams:
        found = bam_junctions(bam)
        sc = json.load(open(f"{scores}/{a}.json"))
        row = {f"set_recall_{k}/{s}": len(v & found) / max(1, len(v)) for (k, s), v in sorted(cells.items())}
        for key in ("novel_read_jx_recall", "nic_read_jx_recall", "nnc_read_jx_recall", "novel_jxset_recall",
                    "nic_false_junctions", "nnc_false_junctions", "novel_aln_junctions_false",
                    "read_jx_recall", "map_f1"):
            row[key] = sc.get(key)
        out[a] = row
    return out


def selftest():
    import tempfile
    d = tempfile.mkdtemp()
    with open(f"{d}/aligner.gtf", "w") as fh:
        for s, e in ((1, 10), (51, 60), (101, 110)):
            fh.write(f'c\tx\texon\t{s}\t{e}\t.\t+\t.\tgene_id "G"; transcript_id "T";\n')
    with open(f"{d}/truth_junctions.tsv", "w") as fh:
        fh.write("junction_id\tchrom\tintron_start_0b\tintron_end_0b\tevent_kind\tread_count\n")
        fh.write("j1\tc\t10\t50\tannotated\t3\nj2\tc\t10\t100\tannotated\t2\nj3\tc\t12\t100\tsplicing_noise\t1\n")
    with open(f"{d}/truth_junction_novelty.tsv", "w") as fh:
        fh.write("junction_id\tnovelty\nj1\tannotated\nj2\tnovel_in_catalog\nj3\tnovel_not_in_catalog\n")
    cells, bad = truth_cells(d)
    assert bad == 0 and cells == {("nic", "isoform"): {("c", 10, 100)}, ("nnc", "noise"): {("c", 12, 100)}}, cells
    print("selftest ok")


if __name__ == "__main__":
    if sys.argv[1:] == ["selftest"]:
        selftest()
    else:
        pairs = [tuple(x.split("=", 1)) for x in sys.argv[3:]]
        print(json.dumps(table(sys.argv[1], sys.argv[2], pairs), indent=1))
