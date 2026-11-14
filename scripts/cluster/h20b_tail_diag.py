"""H20b diagnostic: where do pairs in duplicate sets >= 5 lie? (chrM share, top 100 kb bins)"""
import re, subprocess, sys
from collections import Counter
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
for bam in sys.argv[1:]:
    keys = Counter()
    p = subprocess.Popen(["samtools", "view", "-F", "0x904", bam], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    for line in p.stdout:
        f = line.split("\t", 9)
        flag, tlen = int(f[1]), int(f[8])
        if not (flag & 1 and flag & 2) or flag & 8 or tlen <= 0:
            continue
        cig = CIG.findall(f[5]); lead = int(cig[0][0]) if cig and cig[0][1] in "SH" else 0
        keys[(f[2], int(f[3]) - 1 - lead, tlen, flag & 0xD0)] += 1
    big = {k: v for k, v in keys.items() if v >= 5}
    nb = sum(big.values())
    chrm = sum(v for k, v in big.items() if k[0] == "chrM")
    bins = Counter()
    for k, v in big.items():
        bins[(k[0], k[1] // 100000)] += v
    top = bins.most_common(20)
    print(bam, "pairs_in_sets>=5", nb, "chrM_share %.3f" % (chrm / nb), "top20_bins_share %.3f" % (sum(v for _, v in top) / nb), "n_bins", len(bins))
    print("  ", [(c, b * 100000, v) for (c, b), v in top[:8]])
