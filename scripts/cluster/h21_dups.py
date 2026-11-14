#!/usr/bin/env python3
"""H21 reported metric (added after pre-registration, not gated): positional duplicate-set sizes.

    python3 -I h21_dups.py <bam> <out.json>

A duplicate set = primary, properly mapped read-1 records with the same (chrom, start, strand, mate start); no
duplicate flags are used (PULSAR does not mark them). Reports the share of read pairs in sets of size 2 and >= 5,
and the share of pairs in sets >= 5 that lie on chrM.
"""
import json
import sys
from collections import Counter

import pysam


def main(a):
    sets = Counter()
    for r in pysam.AlignmentFile(a[0]).fetch(until_eof=True):
        f = r.flag
        if f & 0x904 or not f & 0x40 or f & 0x8:
            continue
        sets[(r.reference_name, r.reference_start, r.is_reverse, r.next_reference_id, r.next_reference_start)] += 1
    n = sum(sets.values())
    big = {k: v for k, v in sets.items() if v >= 5}
    res = {"pairs": n, "share_in_sets_2": sum(v for v in sets.values() if v == 2) / n,
           "share_in_sets_ge5": sum(big.values()) / n,
           "ge5_share_on_chrM": sum(v for k, v in big.items() if k[0] == "chrM") / max(sum(big.values()), 1)}
    open(a[1], "w").write(json.dumps(res))
    print(json.dumps(res))


if __name__ == "__main__":
    main(sys.argv[1:])
