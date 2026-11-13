#!/usr/bin/env python3
"""H13: one abundance profile per platform, written in each simulator's input format (stdlib).

    simbench_expr.py <expr_dir> <txome.fa.fai> <n_short_pairs> <n_long_reads> [rsem_isoforms.results]

Short reads (<expr_dir>/sr/quant.sf, Salmon on the TEST run):
  counts.tsv            transcript<TAB>fragments  (round(N * TPM * EffLen / sum), Polyester / ART)
  rsem.isoforms.results RSEM training-run table with its TPM column replaced by the Salmon TPM
  (pulsar-sim reads quant.sf itself.)
Long reads (<expr_dir>/<plat>/quant.quant, oarfish on the TEST run; molecules, not length-scaled):
  tpm.tsv       id<TAB>TPM (molecule fraction x 1e6; pulsar-sim allocates long-read molecules by TPM)
  nanosim.tsv   target_id est_counts tpm (Trans-NanoSim expression profile)
  counts.tsv    transcript<TAB>molecules (round(N * fraction))
  pbsim.tsv     id sense antisense sequence (PBSIM3 transcript file; cDNA split 50/50, else sense)
"""
import os
import sys

STRAND = {"cdna": "both", "drna": "sense", "hifi": "sense"}


def round_counts(weights, n):
    """Largest-remainder rounding of n items over weights (deterministic)."""
    tot = sum(weights.values())
    raw = {k: n * w / tot for k, w in weights.items() if w > 0}
    out = {k: int(v) for k, v in raw.items()}
    rest = n - sum(out.values())
    for k in sorted(raw, key=lambda k: (-(raw[k] - out[k]), k))[:rest]:
        out[k] += 1
    return {k: v for k, v in out.items() if v > 0}


def short(d, n, rsem_res):
    tpm, w = {}, {}
    with open(os.path.join(d, "quant.sf")) as fh:
        next(fh)
        for line in fh:
            name, ln, eff, t, _ = line.rstrip("\n").split("\t")
            tpm[name] = float(t)
            w[name] = float(t) * float(eff)
    counts = round_counts(w, n)
    with open(os.path.join(d, "counts.tsv"), "w") as out:
        for k in sorted(counts):
            out.write(f"{k}\t{counts[k]}\n")
    if rsem_res and os.path.exists(rsem_res):
        with open(rsem_res) as fh, open(os.path.join(d, "rsem.isoforms.results"), "w") as out:
            hdr = fh.readline().rstrip("\n").split("\t")
            ti = hdr.index("TPM")
            out.write("\t".join(hdr) + "\n")
            for line in fh:
                f = line.rstrip("\n").split("\t")
                f[ti] = f"{tpm.get(f[0], 0.0):.4f}"
                out.write("\t".join(f) + "\n")
    print(f"sr: {len(counts)} transcripts, {sum(counts.values())} fragments")


def load_fa_seqs(fa, want):
    seqs, name, buf = {}, None, []
    with open(fa) as fh:
        for line in fh:
            if line[0] == ">":
                if name in want:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name in want:
        seqs[name] = "".join(buf)
    return seqs


def long(d, plat, n, fa):
    reads = {}
    with open(os.path.join(d, "quant.quant")) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ci = hdr.index("num_reads")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if float(f[ci]) > 0:
                reads[f[0]] = float(f[ci])
    tot = sum(reads.values())
    with open(os.path.join(d, "tpm.tsv"), "w") as a, open(os.path.join(d, "nanosim.tsv"), "w") as b:
        b.write("target_id\test_counts\ttpm\n")
        for k in sorted(reads):
            a.write(f"{k}\t{reads[k] / tot * 1e6:.4f}\n")
            b.write(f"{k}\t{reads[k]:.2f}\t{reads[k] / tot * 1e6:.4f}\n")
    counts = round_counts(reads, n)
    seqs = load_fa_seqs(fa, set(counts))
    with open(os.path.join(d, "counts.tsv"), "w") as c, open(os.path.join(d, "pbsim.tsv"), "w") as p:
        for i, k in enumerate(sorted(counts)):
            m = counts[k]
            c.write(f"{k}\t{m}\n")
            if STRAND[plat] == "both":
                s = m // 2 + (m % 2 if i % 2 == 0 else 0)
                p.write(f"{k}\t{s}\t{m - s}\t{seqs[k]}\n")
            else:
                p.write(f"{k}\t{m}\t0\t{seqs[k]}\n")
    print(f"{plat}: {len(counts)} transcripts, {sum(counts.values())} molecules")


def main():
    d, fai, nsr, nlr = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    rsem = sys.argv[5] if len(sys.argv) > 5 else None
    fa = fai[:-4]
    short(os.path.join(d, "sr"), nsr, rsem)
    for plat in ("cdna", "drna", "hifi"):
        if os.path.exists(os.path.join(d, plat, "quant.quant")):
            long(os.path.join(d, plat), plat, nlr, fa)


if __name__ == "__main__":
    assert sum(round_counts({"a": 1, "b": 1, "c": 1}, 5).values()) == 5
    main()
