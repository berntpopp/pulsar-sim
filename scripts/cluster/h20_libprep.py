#!/usr/bin/env python3
"""H20 library-prep metrics and fits (stdlib + samtools only).

    h20_libprep.py regions <gtf> > regions.bed            merged exonic intervals >= 1 kb (any strand)
    h20_libprep.py stats <bam> <regions.fa> > s.json      one pass over primary mapped records
    h20_libprep.py compare <a.json> <b.json>              distances (a = sim or real, b = real)
    h20_libprep.py fit <cur.toml|-> <out.toml> --real r.json... [--sim s.json...] [--pcr C E L]
    h20_libprep.py table <stats dir> <train.txt> <test.txt> [arm ...]   markdown gate table (default arms base libprep)
    h20_libprep.py tailfit <pairs> <real train json ...>   (H20b) grid over mean efficiency x Beta concentration
    h20_libprep.py tailgates <stats dir> <train.txt> <test.txt>    (H20b) gates 2-4 + start-spread report
    h20_libprep.py selftest

stats:
- `start`: base composition of read positions 1-12 per mate (read orientation; R1 = 0x40) and of
  positions 31-60 (`bg`), all primary mapped records.
- `dup`: proper pairs keyed by (chrom, unclipped 5' start of the leftmost mate, TLEN, orientation
  and mate number of the leftmost record); duplicate-set size histogram (pairs per key), duplicate
  fraction and Picard's Lander-Waterman library size estimate.
- `gc`: alpine-style fragment GC curve: proper unspliced pairs whose fragment lies inside one merged
  exon >= 1 kb; observed fragment GC vs the GC of two fragments of the same length placed uniformly
  in the same exon (expected). Curve = observed share / expected share per 5% GC bin.
fit: without `--sim`, the start weights are real composition / real `bg` and the GC curve is the mean
real curve (max 1); with `--sim`, the current weights are multiplied by real / sim (one iterative
proportional fitting step). `--pcr cycles efficiency library_size` sets the duplicate model.
"""
import json
import math
import random
import re
import subprocess
import sys
from collections import Counter, defaultdict

CIG = re.compile(r"(\d+)([MIDNSHP=X])")
NPOS = 12
BG = range(30, 60)
NBIN = 20
BASES = "ACGT"
SIZE_CLASSES = [(1, 1), (2, 2), (3, 3), (4, 4), (5, 8), (9, 16), (17, 10**12)]
COMP = str.maketrans("ACGTN", "TGCAN")


def regions(gtf):
    iv = defaultdict(list)
    with open(gtf) as fh:
        for line in fh:
            f = line.split("\t", 8)
            if len(f) > 4 and f[2] == "exon":
                iv[f[0]].append((int(f[3]) - 1, int(f[4])))
    for c in sorted(iv):
        cur = None
        for s, e in sorted(iv[c]) + [(None, None)]:
            if cur and (s is None or s > cur[1]):
                if cur[1] - cur[0] >= 1000:
                    print(f"{c}\t{cur[0]}\t{cur[1]}")
                cur = None
            if s is not None:
                cur = (s, e) if cur is None else (cur[0], max(cur[1], e))


def load_fa(path):
    """regions.fa from `samtools faidx -r` (names chrom:start1-end) -> {chrom: [(start0, end, seq)]}."""
    out, name, buf = defaultdict(list), None, []

    def flush():
        if name:
            c, rng = name.rsplit(":", 1)
            s, e = rng.split("-")
            out[c].append((int(s) - 1, int(e), "".join(buf).upper()))

    with open(path) as fh:
        for line in fh:
            if line[0] == ">":
                flush()
                name, buf = line[1:].strip(), []
            else:
                buf.append(line.strip())
    flush()
    for c in out:
        out[c].sort()
    return out


def gc_bin(seq):
    n = len(seq) - seq.count("N")
    if n <= 0:
        return None
    return min(NBIN - 1, int(NBIN * (seq.count("G") + seq.count("C")) / n))


def find_region(regs, starts, pos, end):
    import bisect
    i = bisect.bisect_right(starts, pos) - 1
    if i >= 0 and regs[i][0] <= pos and end <= regs[i][1]:
        return regs[i]
    return None


def lib_size(n, c):
    """Picard EstimateLibraryComplexity: solve c / x = 1 - exp(-n / x) for x."""
    if c >= n or c <= 0:
        return None
    f = lambda x: c / x - 1 + math.exp(-n / x)  # noqa: E731
    lo, hi = 1.0, 100.0
    if f(lo * c) < 0:
        return None
    while f(hi * c) > 0:
        hi *= 10
    for _ in range(60):
        mid = (lo + hi) / 2
        if f(mid * c) > 0:
            lo = mid
        else:
            hi = mid
    return c * (lo + hi) / 2


def stats(bam, regions_fa):
    reg = load_fa(regions_fa)
    starts = {c: [r[0] for r in v] for c, v in reg.items()}
    comp = {m: [Counter() for _ in range(NPOS)] for m in ("r1", "r2")}
    bg = {m: Counter() for m in ("r1", "r2")}
    keys, obs, exp = Counter(), [0] * NBIN, [0] * NBIN
    rnd = random.Random(20)
    proc = subprocess.Popen(["samtools", "view", "-F", "0x904", bam], stdout=subprocess.PIPE, text=True,
                            bufsize=1 << 20)
    for line in proc.stdout:
        f = line.split("\t", 11)
        flag, seq = int(f[1]), f[9]
        mate = "r2" if flag & 0x80 else "r1"
        rd = seq[::-1].translate(COMP) if flag & 0x10 else seq
        for i, b in enumerate(rd[:NPOS]):
            comp[mate][i][b] += 1
        bg[mate].update(rd[BG.start:BG.stop])
        tlen = int(f[8])
        if not (flag & 0x1 and flag & 0x2) or flag & 0x8 or tlen <= 0:
            continue
        pos, cig = int(f[3]) - 1, CIG.findall(f[5])
        lead = int(cig[0][0]) if cig and cig[0][1] in "SH" else 0
        keys[(f[2], pos - lead, tlen, flag & 0xD0)] += 1
        if any(op == "N" for _, op in cig) or f[2] not in reg:
            continue
        r = find_region(reg[f[2]], starts[f[2]], pos, pos + tlen)
        if r is None:
            continue
        b = gc_bin(r[2][pos - r[0]:pos - r[0] + tlen])
        if b is None:
            continue
        obs[b] += 1
        for _ in range(2):
            s = rnd.randint(r[0], r[1] - tlen)
            eb = gc_bin(r[2][s - r[0]:s - r[0] + tlen])
            if eb is not None:
                exp[eb] += 1
    proc.wait()
    n, c = sum(keys.values()), len(keys)
    sizes = Counter(keys.values())
    return {
        "start": {m: [[v[b] / max(1, sum(v[x] for x in BASES)) for b in BASES] for v in comp[m]] for m in comp},
        "bg": {m: [bg[m][b] / max(1, sum(bg[m][x] for x in BASES)) for b in BASES] for m in bg},
        "dup": {"pairs": n, "unique": c, "dup_frac": 1 - c / n if n else 0.0, "lib_size": lib_size(n, c),
                "set_sizes": {str(k): v for k, v in sorted(sizes.items())}},
        "gc": {"obs": obs, "exp": exp},
    }


def gc_curve(gc, min_share=0.002):
    so, se = sum(gc["obs"]), sum(gc["exp"])
    return [(o / so) / (e / se) if so and se and e / se >= min_share and o else None
            for o, e in zip(gc["obs"], gc["exp"])]


def size_hist(dup):
    sizes = {int(k): v for k, v in dup["set_sizes"].items()}
    tot = sum(k * v for k, v in sizes.items()) or 1
    return [sum(k * v for k, v in sizes.items() if lo <= k <= hi) / tot for lo, hi in SIZE_CLASSES]


def jsd(p, q):
    m = [(a + b) / 2 for a, b in zip(p, q)]
    kl = lambda a, b: sum(x * math.log2(x / y) for x, y in zip(a, b) if x > 0)  # noqa: E731
    return (kl(p, m) + kl(q, m)) / 2


def pearson(x, y):
    n = len(x)
    if n < 3:
        return None
    mx, my = sum(x) / n, sum(y) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    sx, sy = math.sqrt(sum((a - mx) ** 2 for a in x)), math.sqrt(sum((b - my) ** 2 for b in y))
    return sxy / (sx * sy) if sx and sy else None


def compare(a, b):
    start = max(abs(pa - pb) for m in ("r1", "r2") for ra, rb in zip(a["start"][m], b["start"][m])
                for pa, pb in zip(ra, rb))
    ca, cb = gc_curve(a["gc"], 0.01), gc_curve(b["gc"], 0.01)
    both = [(math.log2(x), math.log2(y)) for x, y in zip(ca, cb) if x and y]
    rms = math.sqrt(sum((x - y) ** 2 for x, y in both) / len(both)) if both else None
    da, db = a["dup"], b["dup"]
    lib = (abs(math.log2(da["lib_size"] / db["lib_size"])) if da["lib_size"] and db["lib_size"] else None)
    return {"start_maxabs": start, "gc_r": pearson([x for x, _ in both], [y for _, y in both]),
            "gc_rms_log2": rms, "dup_frac_abs": abs(da["dup_frac"] - db["dup_frac"]), "lib_size_log2": lib,
            "set_size_jsd": jsd(size_hist(da), size_hist(db))}


def mean_curve(runs):
    curves = [gc_curve(r["gc"], 0.01) for r in runs]
    return [(sum(v) / len(v)) if (v := [c[i] for c in curves if c[i]]) else None for i in range(NBIN)]


def mean_start(runs, mate):
    return [[sum(r["start"][mate][i][j] for r in runs) / len(runs) for j in range(4)] for i in range(NPOS)]


def curve_points(ratio):
    """Bin ratios (centres (i + 0.5) / NBIN) -> NBIN + 1 points at i / NBIN; flat beyond data."""
    known = [(i + 0.5, v) for i, v in enumerate(ratio) if v]
    pts = []
    for i in range(NBIN + 1):
        lo = [k for k in known if k[0] <= i]
        hi = [k for k in known if k[0] >= i]
        if lo and hi:
            (x0, y0), (x1, y1) = lo[-1], hi[0]
            pts.append(y0 if x1 == x0 else y0 + (y1 - y0) * (i - x0) / (x1 - x0))
        else:
            pts.append((lo or hi)[-1 if lo else 0][1])
    return pts


def fit(cur, out, real, sim, pcr):
    lp = {} if cur == "-" else parse_toml(open(cur).read())
    for mate, key in (("r1", "start_bias_r1"), ("r2", "start_bias_r2")):
        rs = mean_start(real, mate)
        if sim:
            ss = mean_start(sim, mate)
            lp[key] = [[w * (r / s if s else 1.0) for w, r, s in zip(lp[key][i], rs[i], ss[i])] for i in range(NPOS)]
        else:
            bg = [sum(r["bg"][mate][j] for r in real) / len(real) for j in range(4)]
            lp[key] = [[r / b for r, b in zip(rs[i], bg)] for i in range(NPOS)]
    rc = curve_points(mean_curve(real))
    if sim:
        sc = curve_points(mean_curve(sim))
        rc = [w * r / s for w, r, s in zip(lp["frag_gc_curve"], rc, sc)]
    top = max(rc)
    lp["frag_gc_curve"] = [v / top for v in rc]
    if pcr:
        lp["pcr_cycles"], lp["pcr_efficiency"], lp["pcr_library_size"] = int(pcr[0]), float(pcr[1]), float(pcr[2])
    with open(out, "w") as fh:
        fh.write(to_toml(lp))


def to_toml(lp):
    lines = []
    for k, v in lp.items():
        if isinstance(v, list) and v and isinstance(v[0], list):
            rows = ",\n".join("    [" + ", ".join(f"{x:.5f}" for x in row) + "]" for row in v)
            lines.append(f"{k} = [\n{rows},\n]")
        elif isinstance(v, list):
            lines.append(f"{k} = [" + ", ".join(f"{x:.5f}" for x in v) + "]")
        else:
            lines.append(f"{k} = {v}")
    return "\n".join(lines) + "\n"


def parse_toml(text):
    """The subset `to_toml` writes (python 3.11 tomllib when available)."""
    try:
        import tomllib
        return tomllib.loads(text)
    except ImportError:
        out = {}
        for k, v in re.findall(r"^(\w+) = (\[.*?\n?\]|\S+)$", text, re.S | re.M):
            out[k] = json.loads(re.sub(r",\s*\]", "]", v.replace("\n", ""))) if v[0] == "[" else json.loads(v)
        return out


METRICS = [("start_maxabs", 0.03, "<="), ("gc_rms_log2", 0.15, "<="), ("dup_frac_abs", 0.03, "<="),
           ("lib_size_log2", 0.5, "<="), ("set_size_jsd", 0.01, "<=")]


def table(sdir, train_f, test_f, arms):
    load = lambda n: json.load(open(f"{sdir}/{n}.json"))  # noqa: E731
    train, test = open(train_f).read().split(), open(test_f).read().split()
    reps = {a: sorted(p[len(sdir) + 5:-5] for p in __import__("glob").glob(f"{sdir}/sim_{a}_*.json")) for a in arms}
    real = {i: load(f"real_{i}") for i in train + test}
    mean = lambda xs: sum(xs) / len(xs)  # noqa: E731
    rows, out = [], {"arms": {}, "floor": {}}
    for j in test:
        out["floor"][j] = {m: mean([compare(real[k], real[j])[m] for k in train]) for m, _, _ in METRICS}
        for a in arms:
            ds = [compare(load(f"sim_{r}"), real[j]) for r in reps[a]]
            out["arms"].setdefault(a, {})[j] = {m: mean([d[m] for d in ds]) for m, _, _ in METRICS}
    print("| Metric | Held-out | " + " | ".join(arms) + " | Floor |\n|---|---|" + "---:|" * (len(arms) + 1))
    for m, thr, _ in METRICS:
        for j in test:
            f = out["floor"][j][m]
            cells = []
            for a in arms:
                v = out["arms"][a][j][m]
                cells.append(f"{v:.3f}{' P' if v <= max(thr, f) else ''}")
            print(f"| `{m}` | {j} | " + " | ".join(cells) + f" | {f:.3f} |")
    curves = {a: [mean_curve([load(f"sim_{r}") for r in reps[a]])] for a in arms}
    rc = mean_curve([real[j] for j in test])
    out["gc_r_mean_curve"] = {}
    for a in arms:
        both = [(math.log2(x), math.log2(y)) for x, y in zip(curves[a][0], rc) if x and y]
        out["gc_r_mean_curve"][a] = pearson([x for x, _ in both], [y for _, y in both])
    out["curves"] = {"heldout_mean": rc, **{a: curves[a][0] for a in arms}}
    out["reps"] = reps
    print("\nPearson r (log2 mean curve vs mean held-out curve): " + ", ".join(
        f"{a} {v:.3f}" if v is not None else f"{a} n/a" for a, v in out["gc_r_mean_curve"].items()))
    json.dump(out, open(f"{sdir}/table.json", "w"), indent=1)


def copies(mu, conc, cycles=15, exact=10, n=4096, seed=401):
    """The simulator's copy-number model (`libprep::molecule_copies`), binomial per exact cycle."""
    rnd = random.Random(seed)
    out = []
    for _ in range(n):
        e = rnd.betavariate(conc * mu, conc * (1 - mu)) if conc > 0 else mu
        m = 1
        for _ in range(min(cycles, exact)):
            m += rnd.binomialvariate(m, e) if hasattr(rnd, "binomialvariate") else sum(rnd.random() < e for _ in range(m))
        out.append(m * (1 + e) ** (cycles - min(cycles, exact)))
    return out


def family_shares(cp, lam, kmax=1024):
    """Zero-truncated Poisson mixture: (share of pairs per SIZE_CLASSES, duplicate fraction)."""
    pmf = [0.0] * (kmax + 1)
    hist = Counter(round(math.log(c) * 20) for c in cp)  # log-binned copies (5% bins)
    for b, w in hist.items():
        mu = lam * math.exp(b / 20)
        logp, k = -mu, 0
        hi = min(kmax, int(mu + 12 * math.sqrt(mu) + 30))
        while k < hi:
            k += 1
            logp += math.log(mu) - math.log(k)
            pmf[k] += w * math.exp(logp)
    tot = sum(pmf[1:])
    ek = sum(k * p for k, p in enumerate(pmf)) / tot
    pairs = sum(k * p for k, p in enumerate(pmf))
    shares = [sum(k * pmf[k] for k in range(lo, min(hi, kmax) + 1)) / pairs for lo, hi in SIZE_CLASSES]
    return shares, 1 - 1 / ek


def tailfit(pairs, real):
    target = sum(r["dup"]["dup_frac"] for r in real) / len(real)
    tshares = [sum(x) / len(real) for x in zip(*(size_hist(r["dup"]) for r in real))]
    print(f"train dup {target:.4f} shares {[round(x, 4) for x in tshares]}")
    best = None
    for mu in (0.5, 0.6, 0.7, 0.8, 0.9):
        for conc in (1, 2, 5, 10, 20, 50, 100):
            cp = copies(mu, conc)
            mean = sum(cp) / len(cp)
            lo, hi = math.log(1e5), math.log(1e11)
            for _ in range(40):
                mid = (lo + hi) / 2
                _, d = family_shares(cp, pairs / (math.exp(mid) * mean))
                lo, hi = (mid, hi) if d > target else (lo, mid)
            lib = math.exp((lo + hi) / 2)
            sh, d = family_shares(cp, pairs / (lib * mean))
            j = jsd(sh, tshares)
            print(f"mu {mu} c {conc} lib {lib:.3g} dup {d:.4f} jsd {j:.4f} {[round(x, 4) for x in sh]}")
            if best is None or j < best[0]:
                best = (j, mu, conc, lib)
    print("BEST jsd %.4f pcr_efficiency %s pcr_efficiency_concentration %s pcr_library_size %.4g" % best)


def tailgates(sdir, train_f, test_f):
    import glob
    load = lambda p: json.load(open(p))  # noqa: E731
    train, test = open(train_f).read().split(), open(test_f).read().split()
    real = {i: load(f"{sdir}/real_{i}.json") for i in train + test}
    arms = {a: [load(p) for p in sorted(glob.glob(f"{sdir}/sim_{a}_4[2-5].json"))] for a in ("libprep", "tail")}
    mean = lambda xs: sum(xs) / len(xs)  # noqa: E731
    big = lambda h: sum(h[4:])  # noqa: E731  share of pairs in sets >= 5
    print("| Held-out | arm | set_size_jsd (floor) | share 2: sim / real | share >=5: sim / real | dup_frac_abs (floor) | lib_size_log2 (floor) |")
    print("|---|---|---|---|---|---|---|")
    for j in test:
        hr = size_hist(real[j]["dup"])
        fl = {m: mean([compare(real[k], real[j])[m] for k in train]) for m in ("set_size_jsd", "dup_frac_abs", "lib_size_log2")}
        for a, runs in arms.items():
            d = {m: mean([compare(r, real[j])[m] for r in runs]) for m in fl}
            hs = [mean(x) for x in zip(*(size_hist(r["dup"]) for r in runs))]
            g2 = d["set_size_jsd"] <= fl["set_size_jsd"]
            g3 = abs(hs[1] - hr[1]) <= 0.02 and 0.67 <= big(hs) / big(hr) <= 1.5
            g4 = d["dup_frac_abs"] <= max(0.03, fl["dup_frac_abs"]) and d["lib_size_log2"] <= max(0.5, fl["lib_size_log2"])
            print(f"| {j} | {a} | {d['set_size_jsd']:.3f} ({fl['set_size_jsd']:.3f}){' P' if g2 else ''} | "
                  f"{hs[1]:.3f} / {hr[1]:.3f} | {big(hs):.4f} / {big(hr):.4f}{' P' if g3 else ''} | "
                  f"{d['dup_frac_abs']:.3f} ({fl['dup_frac_abs']:.3f}) | {d['lib_size_log2']:.3f} ({fl['lib_size_log2']:.3f}){' P' if g4 else ''} |")
    spread = [load(p) for p in sorted(glob.glob(f"{sdir}/sim_spread_*.json"))]
    if len(spread) < 2:
        return
    pair = sorted(compare(a, b)["start_maxabs"] for i, a in enumerate(spread) for b in spread[i + 1:])
    p95 = pair[min(len(pair) - 1, int(0.95 * len(pair)))]
    print(f"\nstart spread: {len(spread)} sims, pairwise start_maxabs median {pair[len(pair) // 2]:.3f}, 95th pct {p95:.3f}")
    for j in train + test:
        d = mean([compare(s, real[j])["start_maxabs"] for s in spread])
        print(f"  {j} ({'train' if j in train else 'held-out'}): mean start_maxabs to sims {d:.3f}{' within' if d <= p95 else ' outside'}")


def selftest():
    assert abs(lib_size(100, 99) - 4950) / 4950 < 0.02, lib_size(100, 99)
    assert curve_points([None] * 5 + [1.0] * 10 + [None] * 5)[0] == 1.0
    lp = {"start_bias_r1": [[1.0, 2.0, 3.0, 4.0]], "frag_gc_curve": [0.5, 1.0], "pcr_cycles": 15}
    assert parse_toml(to_toml(lp)) == lp
    assert jsd([1, 0], [1, 0]) == 0 and abs(jsd([1, 0], [0, 1]) - 1) < 1e-12
    print("selftest ok")


def main(argv):
    cmd = argv[1]
    if cmd == "regions":
        regions(argv[2])
    elif cmd == "stats":
        json.dump(stats(argv[2], argv[3]), sys.stdout)
    elif cmd == "compare":
        a, b = (json.load(open(p)) for p in argv[2:4])
        json.dump(compare(a, b), sys.stdout)
    elif cmd == "fit":
        args, groups, key = argv[4:], {"--real": [], "--sim": [], "--pcr": []}, None
        for x in args:
            if x in groups:
                key = x
            else:
                groups[key].append(x)
        load = lambda ps: [json.load(open(p)) for p in ps]  # noqa: E731
        fit(argv[2], argv[3], load(groups["--real"]), load(groups["--sim"]), groups["--pcr"])
    elif cmd == "table":
        table(argv[2], argv[3], argv[4], argv[5:] or ["base", "libprep"])
    elif cmd == "tailfit":
        tailfit(float(argv[2]), [json.load(open(p)) for p in argv[3:]])
    elif cmd == "tailgates":
        tailgates(argv[2], argv[3], argv[4])
    elif cmd == "selftest":
        selftest()
    else:
        sys.exit(f"unknown command {cmd}")


if __name__ == "__main__":
    main(sys.argv)
