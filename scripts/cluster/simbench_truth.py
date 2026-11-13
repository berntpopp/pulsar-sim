#!/usr/bin/env python3
"""H13 cross-simulator benchmark: normalise every simulator's output to one FASTQ + truth format (stdlib).

    simbench_truth.py <sim> <gtf> <out_dir> <inputs...>    -> out_dir/R1.fq.gz [R2.fq.gz] truth.tsv
    simbench_truth.py check <out_dir> <genome.fa> [n]      -> k-mer self-check of the projected truth
    simbench_truth.py selftest

Reads are renamed r0, r1, ... in a seeded shuffle (Random(42)) so that aligners never see simulator
names and every "first N reads" subset is a random sample. truth.tsv columns:
    qname  mate(0|1|2)  chrom  strand  blocks  introns  exact
blocks/introns are 0-based half-open genomic intervals "s-e;s-e". exact=0 means the simulator gives
only the source transcript (IsoSeqSim): blocks are the whole transcript and junction recall is not
scored. Simulator noise reads (RSEM theta0, NanoSim unaligned) are written to FASTQ but not to truth.

<sim> and inputs:
  pulsar   <sim_dir> <pe|se|long>          truth.bam (samtools view) + R1.fq[.gz] [R2.fq[.gz]]
  rsem     <ref.transcripts.fa> <prefix>   <prefix>_1.fq [<prefix>_2.fq]; names rid_dir_sid_pos_insertL
  polyester <R1.fasta> <R2.fasta>          names readN/TX;mate1:s-e;mate2:s-e (1-based, transcript)
  art      <prefix>                        <prefix>1.fq <prefix>2.fq <prefix>.sam (transcript coords)
  nanosim  <reads.fastq>                   names TX_start_aligned_idx_F|R_head_middle_tail
  pbsim    <reads.fastq> <maf[.gz]>...     MAF ref = transcript; CCS names S1/<n>/ccs -> S1_<n>
  isoseqsim <reads.fa>                     names ">readID TX"
  flux     <reads.fastq> <reads.bed>       BED12 genomic blocks per read (name = read name)
  beers    <truth.sam> <R1.fastq> [<R2.fastq>]  genome-coordinate truth SAM
"""
import gzip
import os
import random
import re
import subprocess
import sys
from collections import defaultdict

CIG = re.compile(r"(\d+)([MIDNSHP=X])")
RC = str.maketrans("ACGTNacgtnUu", "TGCANtgcanAa")


def opener(path, mode="rt"):
    return gzip.open(path, mode) if path.endswith(".gz") else open(path, mode)


def load_gtf(path):
    """transcript_id -> (chrom, strand, exons sorted ascending as [(s0, e)])."""
    ex, meta = defaultdict(list), {}
    with opener(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t")
            if len(f) < 9 or f[2] != "exon":
                continue
            m = re.search(r'transcript_id "([^"]+)"', f[8])
            if not m:
                continue
            t = m.group(1)
            ex[t].append((int(f[3]) - 1, int(f[4])))
            meta[t] = (f[0], f[6])
    return {t: (meta[t][0], meta[t][1], sorted(es)) for t, es in ex.items()}


def tx_len(tx):
    return sum(e - s for s, e in tx[2])


def project(tx, t0, t1):
    """Transcript interval [t0, t1) (5'->3', 0-based) -> (chrom, strand, blocks, introns)."""
    chrom, strand, exons = tx
    order = exons if strand == "+" else exons[::-1]
    blocks, off = [], 0
    for s, e in order:
        n = e - s
        a, b = max(t0, off), min(t1, off + n)
        if a < b:
            if strand == "+":
                blocks.append((s + a - off, s + b - off))
            else:
                blocks.append((e - (b - off), e - (a - off)))
        off += n
    blocks.sort()
    introns = [(blocks[i][1], blocks[i + 1][0]) for i in range(len(blocks) - 1)]
    return chrom, strand, blocks, introns


def ref_consumed(cigar):
    return sum(int(n) for n, op in CIG.findall(cigar) if op in "MDN=X")


def genome_blocks(pos1, cigar):
    """SAM POS + CIGAR -> merged reference blocks (D merged, N splits) and introns."""
    r, blocks, introns, cur = pos1 - 1, [], [], None
    for n, op in CIG.findall(cigar):
        n = int(n)
        if op in "M=XD":
            cur = (cur[0], r + n) if cur else (r, r + n)
            r += n
        elif op == "N":
            if cur:
                blocks.append(cur)
            introns.append((r, r + n))
            cur = None
            r += n
    if cur:
        blocks.append(cur)
    return blocks, introns


def fmt(iv):
    return ";".join(f"{s}-{e}" for s, e in iv) or "."


def read_fastx(path):
    """Yield (name, seq, qual or None) from FASTQ or FASTA (multi-line FASTA allowed)."""
    with opener(path) as fh:
        h = fh.readline()
        if not h:
            return
        if h[0] == "@":
            while h:
                s, _, q = fh.readline().rstrip(), fh.readline(), fh.readline().rstrip()
                yield h.rstrip()[1:], s, q
                h = fh.readline()
            return
        name, seq = h.rstrip()[1:], []
        for line in fh:
            if line.startswith(">"):
                yield name, "".join(seq), None
                name, seq = line.rstrip()[1:], []
            else:
                seq.append(line.strip())
        yield name, "".join(seq), None


class Out:
    """Collect records, then write shuffled FASTQ + truth (deterministic)."""

    def __init__(self, gtf, paired):
        self.gtf, self.paired, self.recs, self.missing = gtf, paired, [], 0

    def add(self, reads, truths):
        """reads: [(seq, qual)] (1 or 2); truths: [(chrom, strand, blocks, introns, exact)] or None."""
        self.recs.append((reads, truths))

    def tx(self, t):
        x = self.gtf.get(t)
        if x is None and "." not in t:  # NanoSim strips transcript versions
            x = self.gtf.get(self.unversioned().get(t, ""))
        if x is None:
            self.missing += 1
        return x

    def unversioned(self):
        if not hasattr(self, "_unv"):
            self._unv = {k.split(".")[0]: k for k in self.gtf}
        return self._unv

    def write(self, out_dir):
        os.makedirs(out_dir, exist_ok=True)
        random.Random(42).shuffle(self.recs)
        fqs = [gzip.open(os.path.join(out_dir, f"R{m}.fq.gz"), "wt", compresslevel=1)
               for m in ((1, 2) if self.paired else (1,))]
        n_truth = 0
        with open(os.path.join(out_dir, "truth.tsv"), "w") as tr:
            tr.write("qname\tmate\tchrom\tstrand\tblocks\tintrons\texact\n")
            for i, (reads, truths) in enumerate(self.recs):
                q = f"r{i}"
                for m, (seq, qual) in enumerate(reads):
                    qual = qual or "I" * len(seq)  # FASTA-only simulators: constant Q40
                    fqs[m].write(f"@{q}\n{seq.upper()}\n+\n{qual}\n")  # Flux marks errors in lower case
                if truths is None:
                    continue
                for m, t in enumerate(truths):
                    if t is None:
                        continue
                    chrom, strand, blocks, introns, exact = t
                    mate = m + 1 if self.paired else 0
                    tr.write(f"{q}\t{mate}\t{chrom}\t{strand}\t{fmt(blocks)}\t{fmt(introns)}\t{exact}\n")
                    n_truth += 1
        for f in fqs:
            f.close()
        sys.stderr.write(f"records {len(self.recs)} truth rows {n_truth} unknown transcripts {self.missing}\n")


def tproj(tx, t0, t1, exact=1):
    c, s, b, i = project(tx, t0, t1)
    return (c, s, b, i, exact) if b else None


# ---------------------------------------------------------------- per-simulator parsers
def sim_pulsar(o, sim_dir, kind):
    st = os.environ.get("SAMTOOLS", "samtools")
    truth = {}
    p = subprocess.Popen([st, "view", "-F", "0x904", os.path.join(sim_dir, "truth.bam")],
                         stdout=subprocess.PIPE, text=True)
    for line in p.stdout:
        f = line.split("\t", 10)
        flag = int(f[1])
        if flag & 4:
            continue
        mate = 1 if flag & 0x40 else 2 if flag & 0x80 else 0
        blocks, introns = genome_blocks(int(f[3]), f[5])
        truth[(f[0], mate)] = (f[2], "-" if flag & 16 else "+", blocks, introns, 1)
    p.wait()

    def fq(name):
        for ext in ("", ".gz"):
            if os.path.exists(os.path.join(sim_dir, name + ext)):
                return os.path.join(sim_dir, name + ext)
        raise FileNotFoundError(name)

    strip = lambda n: n.split()[0].removesuffix("/1").removesuffix("/2")
    if kind == "pe":
        for (n1, s1, q1), (_, s2, q2) in zip(read_fastx(fq("R1.fq")), read_fastx(fq("R2.fq"))):
            n = strip(n1)
            o.add([(s1, q1), (s2, q2)], [truth.get((n, 1)), truth.get((n, 2))])
    else:
        for n1, s1, q1 in read_fastx(fq("R1.fq")):
            o.add([(s1, q1)], [truth.get((strip(n1), 0))])


def sim_rsem(o, tx_fa, prefix):
    ids = [n.split()[0] for n, _, _ in read_fastx(tx_fa)]
    files = [prefix + "_1.fq", prefix + "_2.fq"] if o.paired else [prefix + ".fq"]
    its = [read_fastx(f) for f in files]
    for recs in zip(*its):
        rid, d, sid, pos, ins = recs[0][0].split()[0].split("/")[0].split("_")[:5]
        sid, pos, ins = int(sid), int(pos), int(ins)
        reads = [(r[1], r[2]) for r in recs]
        tx = o.tx(ids[sid - 1]) if sid > 0 else None
        if tx is None:  # sid 0 = RSEM noise read
            o.add(reads, None)
            continue
        # dir 0: fragment = [pos, pos + insertL) on the transcript, R1 at its 5' end. dir 1: pos counts on the
        # reverse strand, so the fragment is [L - pos - insertL, L - pos) and R1 is its 3' end (verified on reads)
        rl = [len(r[1]) for r in recs]
        if d == "1":
            pos = tx_len(tx) - pos - ins
        left, right = (pos, pos + rl[0]), (pos + ins - rl[0], pos + ins)
        if o.paired:
            spans = [left, (pos + ins - rl[1], pos + ins)] if d == "0" else [right, (pos, pos + rl[1])]
        else:
            spans = [left] if d == "0" else [right]
        o.add(reads, [tproj(tx, a, b) for a, b in spans])


def hamming(a, b):
    return sum(x != y for x, y in zip(a, b)) + abs(len(a) - len(b))


def sim_polyester(o, fa1, fa2, txfa):
    """Polyester names give mate coordinates of the fragment as drawn, but unstranded mode reverse-complements
    half of the fragments afterwards without renaming them: the read sequence decides which span is R1."""
    seqs = {n.split()[0]: s for n, s, _ in read_fastx(txfa)}
    pat = re.compile(r"mate1:(-?\d+)-(-?\d+);mate2:(-?\d+)-(-?\d+)")
    for (n1, s1, _), (_, s2, _) in zip(read_fastx(fa1), read_fastx(fa2)):
        if not s1 or not s2:  # zero-length fragment drawn: nothing to align
            continue
        f = n1.split("/", 1)[1].split(";")
        tx = o.tx(f[0])
        if tx and f[1].startswith("mate1Start"):  # fragment = whole transcript (Polyester: fraglen >= length)
            ln = tx_len(tx)
            sp = [(1, min(ln, len(s1))), (max(1, ln - len(s2) + 1), ln)]
        else:  # fragments shorter than the read: mate2 start < mate1 start, both reads = whole fragment
            a1, e1, a2, e2 = map(int, pat.match(";".join(f[1:3])).groups())
            sp = [(a1, min(e1, e2)), (max(a1, a2), e2)]
        t = seqs.get(f[0], "")
        fwd = t[sp[0][0] - 1:sp[0][1]].upper()
        if fwd and hamming(s1.upper(), fwd) > hamming(s1.upper(), t[sp[1][0] - 1:sp[1][1]].upper().translate(RC)[::-1]):
            sp = sp[::-1]  # flipped fragment: R1 is the 3' read
        tr = [tproj(tx, a - 1, b) for a, b in sp] if tx else None
        o.add([(s1, None), (s2, None)], tr)


def sim_art(o, prefix):
    sam = {}
    with open(prefix + ".sam") as fh:
        for line in fh:
            if line[0] == "@":
                continue
            f = line.split("\t", 10)
            flag = int(f[1])
            mate = 1 if flag & 0x40 else 2 if flag & 0x80 else 0
            t0 = int(f[3]) - 1
            sam[(f[0].removesuffix("/1").removesuffix("/2"), mate)] = (f[2], t0, t0 + ref_consumed(f[5]))
    files = [prefix + "1.fq", prefix + "2.fq"] if o.paired else [prefix + ".fq"]
    for recs in zip(*[read_fastx(f) for f in files]):
        n = recs[0][0].split()[0].removesuffix("/1").removesuffix("/2")
        tr = []
        for m in range(len(recs)):
            hit = sam.get((n, m + 1 if o.paired else 0))
            tx = o.tx(hit[0]) if hit else None
            tr.append(tproj(tx, hit[1], hit[2]) if tx else None)
        o.add([(r[1], r[2]) for r in recs], tr)


def nanosim_name(name):
    """TX_start_aligned|unaligned_idx_F|R_head_middle_tail -> (tx, start, middle) or None."""
    f = name.split()[0].split("_")
    if len(f) < 8 or f[-6] != "aligned":
        return None
    return "_".join(f[:-7]), int(f[-7]), int(f[-2])


def sim_nanosim(o, fq):
    for n, s, q in read_fastx(fq):
        hit = nanosim_name(n)
        tx = o.tx(hit[0]) if hit else None
        # start is 0-based on the transcript forward strand; middle = aligned read bases (span approx.)
        o.add([(s, q)], [tproj(tx, hit[1], min(hit[1] + hit[2], tx_len(tx)))] if tx else None)


def parse_maf(paths):
    """PBSIM3 MAF: pairs of 's' lines (ref, read) -> read -> (tx, start, end). A gzip stream cut short (run
    stopped early) ends the parse instead of failing."""
    out = {}
    for p in paths:
        try:
            parse_maf_stream(p, out)
        except EOFError:
            sys.stderr.write(f"{p}: truncated, kept {len(out)} reads\n")
    return out


def parse_maf_stream(p, out):
    with opener(p) as fh:
        ref = None
        for line in fh:
            if not line.startswith("s "):
                continue
            f = line.split()
            if ref is None:
                ref = (f[1], int(f[2]), int(f[3]), f[4], int(f[5]))
                continue
            tx, st, size, strand, src = ref
            ref = None
            if "/" in f[1] and not f[1].endswith("/0"):  # multi-pass: keep the first subread per ZMW
                continue
            if strand == "-":  # MAF '-' coordinates are on the reverse strand
                st = src - st - size
            out[f[1]] = (tx, st, st + size)


def sim_pbsim(o, fq, *mafs):
    m = parse_maf(mafs)
    for n, s, q in read_fastx(fq):
        n0 = n.split()[0]
        if n0.endswith("/ccs"):  # CCS read movie/zmw/ccs: truth of its first subread movie/zmw/0
            hit = m.get(n0[:-4] + "/0")
        else:
            hit = m.get(n0)
        tx = o.tx(hit[0]) if hit else None
        o.add([(s, q)], [tproj(tx, hit[1], hit[2])] if tx else None)


def sim_isoseqsim(o, fa):
    for n, s, _ in read_fastx(fa):
        tx = o.tx(n.split()[1]) if len(n.split()) > 1 else None
        o.add([(s, None)], [tproj(tx, 0, tx_len(tx), exact=0)] if tx else None)


def sim_flux(o, fq, bed):
    truth = {}
    with open(bed) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] == "polyA":  # read entirely in the simulated poly(A) tail: no genomic truth
                continue
            st, sizes, starts = int(f[1]), f[10].strip(",").split(","), f[11].strip(",").split(",")
            blocks = [(st + int(a), st + int(a) + int(b)) for a, b in zip(starts, sizes)]
            introns = [(blocks[i][1], blocks[i + 1][0]) for i in range(len(blocks) - 1)]
            truth[f[3]] = (f[0], f[5], blocks, introns, 1)
    recs = list(read_fastx(fq))
    if o.paired:  # Flux writes mates as consecutive records named .../1 and .../2
        for a, b in zip(recs[0::2], recs[1::2]):
            o.add([(a[1], a[2]), (b[1], b[2])], [truth.get(a[0].split()[0]), truth.get(b[0].split()[0])])
    else:
        for n, s, q in recs:
            o.add([(s, q)], [truth.get(n.split()[0])])


def sim_beers(o, sam, fq1, fq2=None):
    truth = {}
    with open(sam) as fh:
        for line in fh:
            if line[0] == "@":
                continue
            f = line.split("\t", 10)
            flag = int(f[1])
            if flag & 0x904 or flag & 4:
                continue
            mate = 1 if flag & 0x40 else 2 if flag & 0x80 else 0
            blocks, introns = genome_blocks(int(f[3]), f[5])
            truth[(f[0], mate)] = (f[2], "-" if flag & 16 else "+", blocks, introns, 1)
    key = lambda n: n.split()[0].removesuffix("/1").removesuffix("/2")
    if fq2:
        for (n1, s1, q1), (_, s2, q2) in zip(read_fastx(fq1), read_fastx(fq2)):
            o.add([(s1, q1), (s2, q2)], [truth.get((key(n1), 1)), truth.get((key(n1), 2))])
    else:
        for n1, s1, q1 in read_fastx(fq1):
            o.add([(s1, q1)], [truth.get((key(n1), 0))])


SIMS = {"pulsar": sim_pulsar, "rsem": sim_rsem, "polyester": sim_polyester, "art": sim_art,
        "nanosim": sim_nanosim, "pbsim": sim_pbsim, "isoseqsim": sim_isoseqsim, "flux": sim_flux,
        "beers": sim_beers}
PAIRED = {"polyester": True, "art": True}


# ---------------------------------------------------------------- check
def load_fai(fa):
    idx = {}
    with open(fa + ".fai") as fh:
        for line in fh:
            n, ln, off, lb, lbytes = line.split("\t")[:5]
            idx[n] = (int(ln), int(off), int(lb), int(lbytes))
    return idx


def fetch(fh, idx, chrom, s, e):
    ln, off, lb, lbytes = idx[chrom]
    out, pos = [], s
    while pos < e:
        row, col = divmod(pos, lb)
        n = min(e - pos, lb - col)
        fh.seek(off + row * lbytes + col)
        out.append(fh.read(n))
        pos += n
    return "".join(out).upper()


def cmd_check(out_dir, fa, n=500):
    """Fraction of truth reads whose 15-mers are mostly found in the projected genomic sequence."""
    idx = load_fai(fa)
    want = {}
    with open(os.path.join(out_dir, "truth.tsv")) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(want) < int(n) and f[1] in ("0", "1"):
                want[f[0]] = f
    seqs = {}
    with gzip.open(os.path.join(out_dir, "R1.fq.gz"), "rt") as fh:
        for i, line in enumerate(fh):
            if i % 4 == 0:
                q = line[1:].strip()
            elif i % 4 == 1 and q in want:
                seqs[q] = line.strip().upper().replace("U", "T")
                if len(seqs) == len(want):
                    break
    good, scores = 0, []
    k = 11 if sum(map(len, seqs.values())) > 300 * max(1, len(seqs)) else 15  # noisy long reads: shorter k
    with open(fa) as g:
        for q, f in want.items():
            blocks = [tuple(map(int, b.split("-"))) for b in f[4].split(";")]
            ref = "".join(fetch(g, idx, f[2], s, e) for s, e in blocks)
            kmers = {ref[i:i + k] for i in range(len(ref) - k + 1)}
            r = seqs.get(q, "")
            best = 0.0
            for s in (r, r.translate(RC)[::-1]):
                tot = max(1, len(s) - k + 1)
                best = max(best, sum(s[i:i + k] in kmers for i in range(len(s) - k + 1)) / tot)
            scores.append(best)
            good += best >= 0.3
    scores.sort()
    med = scores[len(scores) // 2] if scores else 0
    print(f"check {out_dir}: {good}/{len(want)} reads with >=30% {k}-mers in projected truth; median {med:.3f}")


def selftest():
    tx = ("chr1", "-", [(100, 110), (200, 220)])  # transcript 5' end = 220
    c, s, b, i = project(tx, 5, 25)
    assert b == [(105, 110), (200, 215)] and i == [(110, 200)], b
    c, s, b, i = project(("chr1", "+", [(100, 110), (200, 220)]), 5, 25)
    assert b == [(105, 110), (200, 215)], b
    assert genome_blocks(101, "5M2D3M10N4M1S") == ([(100, 110), (120, 124)], [(110, 120)])
    m = re.match(r"mate1:(-?\d+)-(-?\d+);mate2:(-?\d+)-(-?\d+)", "mate1:2-76;mate2:-6-67")
    assert tuple(map(int, m.groups())) == (2, 76, -6, 67)
    assert nanosim_name("ENST1.2_15_aligned_3_R_0_900_7") == ("ENST1.2", 15, 900)
    assert nanosim_name("ENST1.2_15_unaligned_3_R_0_900_7") is None
    print("selftest ok")


def main():
    a = sys.argv[1:]
    if not a or a[0] == "selftest":
        return selftest()
    if a[0] == "check":
        return cmd_check(*a[1:])
    sim, gtf, out_dir, rest = a[0], a[1], a[2], a[3:]
    paired = PAIRED.get(sim, False)
    if sim == "pulsar":
        paired = rest[1] == "pe"
    elif sim == "rsem":
        paired = os.path.exists(rest[1] + "_2.fq")
    elif sim == "flux":
        paired = os.environ.get("FLUX_PAIRED", "1") == "1"
    elif sim == "beers":
        paired = len(rest) == 3
    elif sim == "art":
        paired = os.path.exists(rest[0] + "2.fq")
    o = Out(load_gtf(gtf), paired)
    SIMS[sim](o, *rest)
    o.write(out_dir)


if __name__ == "__main__":
    main()
