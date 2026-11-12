#!/usr/bin/env python3
"""H9 event x platform matrix: pick real genes and emit events + expression, or score the runs.

    python3 -I h9_event_matrix.py pick  <gencode.gtf> <out_dir>
    python3 -I h9_event_matrix.py score <out_dir> <platform>...

`pick` chooses one distinct multi-isoform protein-coding gene per event kind (canonical isoform
with >= 6 exons, 1.2-3 kb spliced so HiFi size selection keeps it, an intron >= 3 kb for the
default pseudoexon) and writes `events.toml` plus `expression.tsv` (target genes at TPM 1000).
`score` reads `<out_dir>/<platform>/truth_events.tsv` and prints a TSV of expected vs observed
event share and alt-allele fraction with a binomial tolerance, then a PASS/FAIL line per platform.
"""
import math
import sys
from collections import defaultdict

KINDS = [
    ("exon_skip", 'exon = 3\npsi = 0.5'),
    ("intron_retention", 'intron = 2\npsi = 0.3'),
    ("alt_ss", 'intron = 2\nsite = "a5ss"\nshift = 12\npsi = 0.4'),
    ("pseudoexon", 'haplotype = 1\npsi = 0.6\nnmd_escape = 0.3'),
    ("sqtl", 'psi_h1 = 0.9\npsi_h2 = 0.1'),
    ("ptc_nmd", 'haplotype = 2\nnmd_escape = 0.2'),
    ("allelic_imbalance", 'haplotype = 1\naaf = 0.8'),
    ("monoallelic", 'haplotype = 2'),
    ("readthrough_dog", 'fraction = 0.2\ndecay_len = 8000'),
    ("readthrough_chimera", 'fraction = 0.1'),
]


def attr(field, key):
    tag = f'{key} "'
    i = field.find(tag)
    return field[i + len(tag):field.index('"', i + len(tag))] if i >= 0 else None


def pick(gtf, out):
    exons, meta, n_tx = defaultdict(list), {}, defaultdict(set)
    with open(gtf) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "exon" or attr(f[8], "gene_type") != "protein_coding":
                continue
            gene, tx = attr(f[8], "gene_id"), attr(f[8], "transcript_id")
            n_tx[gene].add(tx)
            if 'tag "Ensembl_canonical"' in f[8]:
                exons[tx].append((int(f[3]), int(f[4])))
                meta[tx] = (gene, f[0], int(f[3]))
    ok = []
    for tx, ex in exons.items():
        ex.sort()
        introns = [b[0] - a[1] - 1 for a, b in zip(ex, ex[1:])]
        spliced = sum(e - s + 1 for s, e in ex)
        gene = meta[tx][0]
        if len(ex) >= 6 and 1200 <= spliced <= 3000 and max(introns) >= 3000 and len(n_tx[gene]) >= 3:
            ok.append((meta[tx][1], meta[tx][2], gene, tx))
    ok.sort()
    step = max(1, len(ok) // len(KINDS))
    chosen = [ok[i * step] for i in range(len(KINDS))]
    with open(f"{out}/events.toml", "w") as ev, open(f"{out}/expression.tsv", "w") as ex:
        for (kind, body), (_, _, gene, tx) in zip(KINDS, chosen):
            structural = kind in {"exon_skip", "intron_retention", "alt_ss", "pseudoexon", "sqtl", "ptc_nmd"}
            target = f'tx = "{tx}"' if structural else f'gene = "{gene}"'
            ev.write(f'[[event]]\nid = "H9_{kind}"\nkind = "{kind}"\n{target}\n{body}\n\n')
            ex.write(f"{gene}\t1000\n")
    print(f"{len(ok)} candidate genes; chose {len(chosen)}", file=sys.stderr)


def num(x):
    try:
        return float(x)
    except ValueError:
        return None


def check(exp, obs, n):
    if exp is None or obs is None:
        return None
    tol = max(0.05, 4 * math.sqrt(max(exp * (1 - exp), 1e-4) / max(n, 1)))
    return abs(obs - exp) <= tol, tol


def score(out, platforms):
    print("platform\tevent\tn_gene_mols\texp_share\tobs_share\texp_aaf\tobs_aaf\tverdict")
    verdicts = {}
    for p in platforms:
        all_ok = True
        with open(f"{out}/{p}/truth_events.tsv") as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            for line in fh:
                r = dict(zip(hdr, line.rstrip("\n").split("\t")))
                n = int(r["gene_mols_h1"]) + int(r["gene_mols_h2"])
                share = check(num(r["expected_obs_share"]), num(r["observed_obs_share"]), n)
                aaf = check(num(r["expected_aaf"]), num(r["observed_aaf"]), n)
                tests = [t for t in (share, aaf) if t is not None]
                ok = n > 0 and bool(tests) and all(t[0] for t in tests)
                all_ok &= ok
                print(f"{p}\t{r['event_id']}\t{n}\t{r['expected_obs_share']}\t{r['observed_obs_share']}"
                      f"\t{r['expected_aaf']}\t{r['observed_aaf']}\t{'PASS' if ok else 'FAIL'}")
        verdicts[p] = all_ok
    for p, ok in verdicts.items():
        print(f"# {p}: {'PASS' if ok else 'FAIL'}")


if __name__ == "__main__":
    if sys.argv[1] == "pick":
        pick(sys.argv[2], sys.argv[3])
    else:
        score(sys.argv[2], sys.argv[3:])
