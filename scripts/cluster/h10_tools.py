#!/usr/bin/env python3
"""H10 helpers for scripts/cluster/competitor_bench.sh (stdlib only).

  samtools view -F 0x904 x.bam | h10_tools.py junctions <sample>   > fraser-style junction TSV
  h10_tools.py salmon2gene quant.sf tx2gene.tsv                     > gene_id<TAB>count
  h10_tools.py report <bench_dir> <truth_sample_events.tsv> <ref.fa> > writes <bench_dir>/report/
  h10_tools.py selftest
"""
import json
import os
import re
import sys
from collections import defaultdict

CIG = re.compile(r"(\d+)([MIDNSHP=X])")


def introns(pos1, cigar):
    """0-based half-open introns (start, end) of one alignment."""
    r, out = pos1 - 1, []
    for n, op in CIG.findall(cigar):
        n = int(n)
        if op == "N":
            out.append((r, r + n))
        if op in "MDN=X":
            r += n
    return out


def count_junctions(lines):
    """Fragments per (chrom, start, end): a pair counts once even if both mates span the intron."""
    counts, pending = defaultdict(int), {}
    for line in lines:
        f = line.split("\t", 6)
        flag = int(f[1])
        js = {(f[2], s, e) for s, e in introns(int(f[3]), f[5])} if "N" in f[5] else set()
        if not flag & 1 or flag & 8:  # single-end, or mate unmapped: nothing to wait for
            for j in js:
                counts[j] += 1
            continue
        other = pending.pop(f[0], None)
        if other is None:
            pending[f[0]] = js
        else:
            for j in js | other:
                counts[j] += 1
    for js in pending.values():  # mate filtered (secondary-only / missing)
        for j in js:
            counts[j] += 1
    return counts


def cmd_junctions(sample):
    out = sys.stdout
    out.write("sample_id\tchrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\tu_nonsplit\n")
    for (c, s, e), n in sorted(count_junctions(sys.stdin).items()):
        out.write(f"{sample}\t{c}\t{s}\t{e}\t.\t{n}\t0\n")


def cmd_salmon2gene(quant, tx2gene):
    t2g = dict(line.rstrip("\n").split("\t")[:2] for line in open(tx2gene))
    genes = defaultdict(float)
    with open(quant) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            genes[t2g.get(f[0], f[0])] += float(f[4])
    print("gene_id\tcount")
    for g in sorted(genes):
        print(f"{g}\t{genes[g]:.3f}")


# ---------------------------------------------------------------- report
def load(path):
    try:
        return json.load(open(path))
    except (OSError, ValueError):
        return None


def parse_time(path):
    """GNU time -v log -> wall s, peak RSS GiB, CPU h, host."""
    try:
        txt = open(path).read()
    except OSError:
        return None
    g = lambda k: re.search(re.escape(k) + r": (.+)", txt)
    if not g("Exit status"):
        return None  # still running / killed before time(1) wrote its report
    if g("Exit status").group(1).strip() != "0":
        return {"failed": True}
    w = [float(x) for x in g("Elapsed (wall clock) time (h:mm:ss or m:ss)").group(1).split(":")]
    wall = w[-1] + 60 * w[-2] + (3600 * w[-3] if len(w) == 3 else 0)
    cpu = float(g("User time (seconds)").group(1)) + float(g("System time (seconds)").group(1))
    return {"wall_s": wall, "rss_gib": int(g("Maximum resident set size (kbytes)").group(1)) / 2**20,
            "cpu_h": cpu / 3600, "host": txt.split("\n", 1)[0]}


class Fasta:
    def __init__(self, path):
        self.fh, self.idx = open(path, "rb"), {}
        for line in open(path + ".fai"):
            n, ln, off, lb, lw = line.split("\t")[:5]
            self.idx[n] = (int(ln), int(off), int(lb), int(lw))

    def fetch(self, chrom, s, e):
        _, off, lb, lw = self.idx[chrom]
        a, b = off + (s // lb) * lw + s % lb, off + (e // lb) * lw + e % lb
        self.fh.seek(a)
        return self.fh.read(b - a).decode().replace("\n", "").upper()


RC = str.maketrans("ACGT", "TGCA")


def motif(fa, chrom, s, e, strand):
    m = fa.fetch(chrom, s, s + 2) + "-" + fa.fetch(chrom, e - 2, e)
    return m if strand == "+" else m.translate(RC)[::-1]


def read_tsv_junctions(path):
    out = {}
    try:
        fh = open(path)
    except OSError:
        return None
    next(fh)
    for line in fh:
        f = line.split("\t")
        out[(f[1], int(f[2]), int(f[3]))] = int(f[5])
    return out


def gene_strands(bench):
    strands = {}
    for line in open(os.path.join(bench, "aln", "CASE_01", "pulsar_main.genes.tsv")):
        f = line.split("\t")
        strands[f[0]] = f[3]
    return strands


def pseudoexon_rows(bench, events, fa, tools):
    strands, rows = gene_strands(bench), []
    for line in open(events):
        f = line.rstrip("\n").split("\t")
        if f[2] != "pseudoexon":
            continue
        sample, chrom, ps, pe, strand = f[0], f[4], int(f[5]), int(f[6]), strands.get(f[3], "?")
        truth = read_tsv_junctions(os.path.join(bench, "aln", sample, "truth.junctions.tsv")) or {}
        called = {t: read_tsv_junctions(os.path.join(bench, "aln", sample, f"{t}.junctions.tsv")) for t in tools}
        for (c, s, e), n in sorted(truth.items()):
            if c != chrom or not (e == ps or s == pe):
                continue
            mo = motif(fa, c, s, e, strand)
            # H7 truth model is donor-gain: the causal SNV creates the pseudoexon's donor
            created = (e == ps) == (strand == "-")
            row = {"sample": sample, "gene": f[3], "strand": strand, "junction": f"{c}:{s}-{e}",
                   "side": "upstream intron" if e == ps else "downstream intron", "ref_motif": mo,
                   "variant_created": created, "truth": n}
            row.update({t: None if called[t] is None else called[t].get((c, s, e), 0) for t in tools})
            rows.append(row)
    return rows


def indel_strata(diag):
    """recall per length bin (germline + seq. error); 'corrected' adds same-event repeat shifts (H8)."""
    tot, hit = defaultdict(int), defaultdict(int)
    for k, (n, h) in diag["by_stratum"].items():
        b = k.split("|")[0]
        tot[b] += n
        hit[b] += h
        shift = diag["misses"].get(f"c_repeat_shift|{k}", 0)
        hit[b + "+shift"] += h + shift
    return {b: {"n": tot[b], "recall": hit[b] / tot[b], "recall_shift_ok": hit[b + "+shift"] / tot[b]}
            for b in ("1", "2-5", "6-15", ">15") if tot[b]}


def fmt(v, d=4):
    if v is None:
        return "–"
    if isinstance(v, float):
        return f"{v:.{d}f}"
    return str(v)


def cmd_report(bench, events, fasta):
    fa, res = Fasta(fasta), {"datasets": {}}
    aln = os.path.join(bench, "aln")
    for ds in sorted(os.listdir(aln)):
        d = res["datasets"][ds] = {}
        tools = sorted({x.split(".")[0] for x in os.listdir(os.path.join(aln, ds)) if x.endswith(".time")})
        for t in tools:
            sc = os.path.join(bench, "scores", ds, t)
            d[t] = {"time": parse_time(os.path.join(aln, ds, t + ".time")),
                    "alignment": load(sc + ".alignment.json"), "junctions": load(sc + ".junctions.json"),
                    "counts_fc": load(sc + ".counts_fc.json"), "counts_native": load(sc + ".counts_native.json"),
                    "indel": (lambda j: j and indel_strata(j))(load(sc + ".indel_diag.json"))}
    tools_pe = [t for t in res["datasets"].get("CASE_01", {}) if t != "salmon"]
    res["pseudoexon"] = pseudoexon_rows(bench, events, fa, tools_pe)
    res["index_time"] = {x[:-5]: parse_time(os.path.join(bench, "index", x))
                         for x in sorted(os.listdir(os.path.join(bench, "index"))) if x.endswith(".time")}
    os.makedirs(os.path.join(bench, "report"), exist_ok=True)
    json.dump(res, open(os.path.join(bench, "report", "H10_all.json"), "w"), indent=1, sort_keys=True)
    open(os.path.join(bench, "report", "H10_tables.md"), "w").write(tables(res))
    print(tables(res))


def tables(res):
    out = []
    a_cols = [("mapping_f1", "mapping F1"), ("base_cigar_accuracy", "CIGAR acc."),
              ("read_junction_recall_0bp", "read jx recall"), ("read_junction_precision_0bp", "read jx prec."),
              ("junction_f1_0bp", "jx-set F1"), ("cigar_indel_recall", "indel recall")]
    for ds, tools in res["datasets"].items():
        out += [f"\n### {ds}\n", "| tool | " + " | ".join(c[1] for c in a_cols) + " | wall | peak RSS GiB | CPU-h |",
                "|---" * (len(a_cols) + 4) + "|"]
        for t, v in tools.items():
            a, tm = v["alignment"] or {}, v["time"] or {}
            if tm.get("failed"):
                out.append(f"| {t} | **failed** |" + " |" * (len(a_cols) + 2))
                continue
            out.append(f"| {t} | " + " | ".join(fmt(a.get(c)) for c, _ in a_cols)
                       + f" | {fmt(tm.get('wall_s'), 0)} s | {fmt(tm.get('rss_gib'), 1)} | {fmt(tm.get('cpu_h'), 3)} |")
        if any(v["junctions"] or v["counts_fc"] for v in tools.values()):
            out += ["", "| tool | jx recall (all) | jx precision | split Pearson log1p | novel jx recall | outlier jx recall "
                        "| gene Pearson (featureCounts/salmon) | gene Spearman | gene Pearson (native) |",
                    "|---" * 9 + "|"]
            for t, v in tools.items():
                j, c, n = v["junctions"] or {}, (v["counts_fc"] or {}).get("genes", {}), (v["counts_native"] or {}).get("genes", {})
                al = j.get("all", {})
                out.append(f"| {t} | {fmt(al.get('recall'))} | {fmt(j.get('precision'))} | "
                           f"{fmt(al.get('split', {}).get('pearson_log1p'))} | {fmt((j.get('novel') or {}).get('recall'))} | "
                           f"{fmt((j.get('outlier') or {}).get('recall'))} | {fmt(c.get('pearson_log1p'))} | "
                           f"{fmt(c.get('spearman_log1p'))} | {fmt(n.get('pearson_log1p'))} |")
    rows = res["pseudoexon"]
    if rows:
        tools = [k for k in rows[0] if k not in ("sample", "gene", "strand", "junction", "side", "ref_motif",
                                                   "variant_created", "truth")]
        out += ["\n### Private pseudoexon junctions (fragments)\n",
                "| case | junction | ref motif | variant-created | truth | " + " | ".join(tools) + " |",
                "|---" * (5 + len(tools)) + "|"]
        for r in rows:
            out.append(f"| {r['sample']} | {r['junction']} ({r['side']}) | {r['ref_motif']} | "
                       f"{'yes' if r['variant_created'] else 'no'} | {r['truth']} | "
                       + " | ".join(fmt(r[t]) for t in tools) + " |")
    ind = {t: v["indel"] for t, v in res["datasets"].get("CTRL_01", {}).items() if v.get("indel")}
    if ind:
        out += ["\n### CTRL_01 subsample indel recall by length (recall / with repeat-shift equivalence)\n",
                "| tool | 1 bp | 2-5 bp | 6-15 bp | >15 bp |", "|---|---|---|---|---|"]
        for t, s in ind.items():
            out.append(f"| {t} | " + " | ".join(
                f"{s[b]['recall']:.3f} / {s[b]['recall_shift_ok']:.3f}" if b in s else "–"
                for b in ("1", "2-5", "6-15", ">15")) + " |")
        n = next(iter(ind.values()))
        out.append("\nn = " + ", ".join(f"{b}: {n[b]['n']}" for b in n))
    out += ["\n### Index build\n", "| index | wall | peak RSS GiB | CPU-h |", "|---|---|---|---|"]
    for k, tm in res["index_time"].items():
        tm = tm or {}
        out.append(f"| {k} | {fmt(tm.get('wall_s'), 0)} s | {fmt(tm.get('rss_gib'), 1)} | {fmt(tm.get('cpu_h'), 3)} |")
    return "\n".join(out) + "\n"


def selftest():
    assert introns(101, "10M100N5M2D3M50N10M") == [(110, 210), (220, 270)]
    sam = ["q1\t99\tc\t101\t60\t10M100N10M", "q1\t147\tc\t105\t60\t6M100N14M",  # pair, same intron: 1
           "q2\t0\tc\t101\t60\t10M100N10M",  # single-end: 1
           "q3\t65\tc\t101\t60\t10M50N10M"]  # mate never seen: flushed: 1
    c = count_junctions(sam)
    assert c[("c", 110, 210)] == 2 and c[("c", 110, 160)] == 1, c
    d = {"by_stratum": {"1|germline": [10, 5], "1|seq_error": [10, 10]},
         "misses": {"c_repeat_shift|1|germline": 3}}
    s = indel_strata(d)["1"]
    assert s["n"] == 20 and s["recall"] == 0.75 and s["recall_shift_ok"] == 0.9, s
    print("selftest ok")


if __name__ == "__main__":
    cmd, args = sys.argv[1], sys.argv[2:]
    {"junctions": cmd_junctions, "salmon2gene": cmd_salmon2gene, "report": cmd_report,
     "selftest": selftest}[cmd](*args)
