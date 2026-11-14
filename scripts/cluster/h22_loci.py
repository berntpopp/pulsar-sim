#!/usr/bin/env python3
"""H22 locus fit and metrics (experiments/HYPOTHESES.md H22).

    python3 -I h22_loci.py scan <bam> <out.json>
    python3 -I h22_loci.py fit <gencode.gtf> <preset.toml> <base_scan.json> <base_dpcr> <qc_fit dir> <out.toml> <train scans...>
    python3 -I h22_loci.py dpcr <truth.bam>                  # PCR duplicate fraction (0x400) of a simulated truth BAM
    python3 -I h22_loci.py top <fit.json> <scans...>         # share of pairs in sets >= 5 inside the train top-20 bins

scan: primary, properly paired pairs, one record per pair (the leftmost mate, tlen > 0). Duplicate sets use the
h20_libprep.py key (chrom, start - leading clip, tlen, flag & 0xD0); fragments use (chrom, start - clip, tlen).
Per 100-kb bin: pairs, distinct fragments, pairs in sets >= 5; per 1-kb window (>= 20 pairs): pairs, fragments.
"""
import json
import math
import re
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

CIG = re.compile(r"(\d+)([MIDNSHP=X])")
BIN, WIN = 100_000, 1_000
RRNA_TYPES = ('gene_type "rRNA"', 'gene_type "rRNA_pseudogene"', 'gene_type "Mt_rRNA"')


def scan(bam, out):
    sets, frags = Counter(), Counter()
    p = subprocess.Popen(["samtools", "view", "-F", "0x904", "-f", "0x2", bam], stdout=subprocess.PIPE, text=True,
                         bufsize=1 << 20)
    for line in p.stdout:
        f = line.split("\t", 9)
        flag, tlen = int(f[1]), int(f[8])
        if flag & 0x8 or tlen <= 0:
            continue
        cig = CIG.findall(f[5])
        start = int(f[3]) - 1 - (int(cig[0][0]) if cig and cig[0][1] in "SH" else 0)
        sets[(f[2], start, tlen, flag & 0xD0)] += 1
        frags[(f[2], start, tlen)] += 1
    p.wait()
    bins, wins = defaultdict(lambda: [0, 0, 0]), defaultdict(lambda: [0, 0])
    for (c, s, _), v in frags.items():
        b, w = bins[f"{c}:{s // BIN}"], wins[f"{c}:{s // WIN}"]
        b[0] += v
        b[1] += 1
        w[0] += v
        w[1] += 1
    for (c, s, _, _), v in sets.items():
        if v >= 5:
            bins[f"{c}:{s // BIN}"][2] += v
    n = sum(frags.values())
    res = {"pairs": n, "ge5": sum(v for v in sets.values() if v >= 5), "bins": bins,
           "windows": {k: v for k, v in wins.items() if v[0] >= 20}}
    Path(out).write_text(json.dumps(res))


def solve_theta(n, k):
    """theta with theta ln(1 + n / theta) = k (Ewens / Antoniak expected distinct count); 0 if k >= n."""
    if n <= 0 or k >= n:
        return 0.0
    lo, hi = 1e-6, 1e12
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if mid * math.log1p(n / mid) < k:
            lo = mid
        else:
            hi = mid
    return math.sqrt(lo * hi)


def rrna_bins(gtf):
    out = set()
    for line in open(gtf):
        f = line.split("\t", 9)
        if len(f) > 8 and f[2] == "gene" and any(t in f[8] for t in RRNA_TYPES):
            for b in range((int(f[3]) - 1) // BIN, (int(f[4]) - 1) // BIN + 1):
                out.add(f"{f[0]}:{b}")
    return out


def top_bins(train, k=20):
    score = Counter()
    for s in train:
        for b, (_, _, g) in s["bins"].items():
            score[b] += g / max(s["ge5"], 1) / len(train)
    return [b for b, _ in score.most_common(k)]


def theta_of(train, get, dpcr):
    """Geometric mean over train runs of the theta solving the observed (pairs, fragments) of `get(scan)`."""
    th = [solve_theta(n * (1 - dpcr), kk) for n, kk in (get(s) for s in train)]
    th = [t for t in th if t > 0]
    return math.exp(sum(map(math.log, th)) / len(th)) if len(th) == len(train) else 0.0


def contamination(b, train, base, dpcr, min_excess=2e-5):
    """Merged 1-kb windows of bin `b` whose mean train share exceeds the baseline sim's."""
    chrom, idx = b.rsplit(":", 1)
    keys = [f"{chrom}:{w}" for w in range(int(idx) * BIN // WIN, (int(idx) + 1) * BIN // WIN)]
    share = lambda s, w: s["windows"].get(w, [0, 0])[0] / s["pairs"]  # noqa: E731
    keep = [w for w in keys if sum(share(s, w) for s in train) / len(train) - share(base, w) >= min_excess]
    runs, loci = [], []
    for w in keep:
        pos = int(w.rsplit(":", 1)[1])
        if runs and runs[-1][-1] == pos - 1:
            runs[-1].append(pos)
        else:
            runs.append([pos])
    for r in runs:
        ws = [f"{chrom}:{p}" for p in r]
        excess = sum(sum(share(s, w) for s in train) / len(train) - share(base, w) for w in ws)
        get = lambda s: (sum(s["windows"].get(w, [0, 0])[0] for w in ws),  # noqa: E731
                         sum(s["windows"].get(w, [0, 0])[1] for w in ws))
        loci.append({"chrom": chrom, "start": r[0] * WIN, "end": (r[-1] + 1) * WIN, "share": round(excess, 7),
                     "theta": round(theta_of(train, get, dpcr), 2)})
    return loci


def robust_sd(v):
    v = sorted(v)
    med = v[len(v) // 2]
    return 1.4826 * sorted(abs(x - med) for x in v)[len(v) // 2]


def fit(a):
    gtf, preset, base, dpcr, qc_dir, out = a[0], a[1], json.loads(Path(a[2]).read_text()), float(a[3]), a[4], a[5]
    train = [json.loads(Path(p).read_text()) for p in a[6:]]
    top, rr = top_bins(train), rrna_bins(gtf)
    loci = []
    for b in top:
        if b in rr:
            loci += contamination(b, train, base, dpcr)
        else:
            chrom, idx = b.rsplit(":", 1)
            th = theta_of(train, lambda s: s["bins"].get(b, [0, 0, 0])[:2], dpcr)
            if th > 0:
                loci.append({"chrom": chrom, "start": int(idx) * BIN, "end": (int(idx) + 1) * BIN, "share": 0.0,
                             "theta": round(th, 2)})
    rrna = [json.loads(p.read_text())["rrna"] for p in sorted(Path(qc_dir).glob("*.json"))]
    sdlog = robust_sd([math.log(x) for x in rrna if x > 0])
    rows = [f'\n[[loci]]\nchrom = "{x["chrom"]}"\nstart = {x["start"]}\nend = {x["end"]}\nshare = {x["share"]}\n'
            f'theta = {x["theta"]}\n' for x in loci]
    head = (f"# H22 loci (h22_loci.py fit; train runs only, top-20 bins {top}): contamination = rRNA-gene bins, "
            f"excess over the baseline sim; theta from train (pairs, fragments), PCR fraction {dpcr:.4f} removed.\n"
            f"loci_share_sdlog = {sdlog:.4f}\n")
    text = Path(preset).read_text().rstrip("\n") + "\n" + head + "".join(rows)
    Path(out).write_text(text)
    Path(out).with_suffix(".json").write_text(json.dumps({"top_bins": top, "loci": loci, "loci_share_sdlog": sdlog,
                                                          "dpcr": dpcr}, indent=1))
    print(text)


def dpcr(bam):
    out = subprocess.run(["samtools", "flagstat", "-O", "json", bam], check=True, capture_output=True, text=True)
    d = json.loads(out.stdout)["QC-passed reads"]
    print(d["duplicates"] / max(d["primary"], 1))


def top(a):
    bins = set(json.loads(Path(a[0]).read_text())["top_bins"])
    for p in a[1:]:
        s = json.loads(Path(p).read_text())
        inside = sum(v[2] for b, v in s["bins"].items() if b in bins)
        print(json.dumps({"scan": p, "ge5_share": s["ge5"] / s["pairs"], "top20_share": inside / max(s["ge5"], 1)}))


def selftest():
    th = solve_theta(10000, 3000)
    assert abs(th * math.log1p(10000 / th) - 3000) < 1e-6 * 3000, th
    assert solve_theta(100, 100) == 0.0
    assert abs(robust_sd([1, 2, 3, 4, 100]) - 1.4826) < 1e-9


if __name__ == "__main__":
    cmd, rest = sys.argv[1], sys.argv[2:]
    {"scan": lambda r: scan(*r), "fit": fit, "dpcr": lambda r: dpcr(*r), "top": top,
     "selftest": lambda r: selftest()}[cmd](rest)
