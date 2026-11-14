#!/usr/bin/env python3
"""H14: give each picked junction event a target truth intron Jaccard (J) from a fixed grid.

    python3 -I h14_set_effects.py <events.toml from h7c_pick_events.py> > events_jcal.toml

Within each (kind, TPM tier) the events, ordered by baseline TPM, cycle through LEVELS, so effect
size and expression are crossed. Both haplotypes carry the effect:
exon_skip psi = 2J / (1 + J) (J = psi / (2 - psi)), alt_ss psi = J, readthrough_chimera fraction = J.
"""
import re
import sys

LEVELS = [0.05, 0.075, 0.1, 0.125, 0.15, 0.2, 0.3, 0.5]
TIERS = [10, 30, 100, 400]


def effect_lines(kind, j):
    if kind == "exon_skip":
        p = round(2 * j / (1 + j), 4)
        return {"psi_h1": p, "psi_h2": p}
    if kind in ("a5ss", "a3ss"):
        return {"psi_h1": j, "psi_h2": j}
    if kind == "readthrough_chimera":
        return {"fraction": j}
    raise ValueError(kind)


def main():
    blocks = re.split(r"\n(?=# CASE_)", open(sys.argv[1]).read().strip())
    head = [re.match(r"# (CASE_\d+): (\S+) in \S+ \(\S+ \S, TPM ([\d.]+)\)", b) for b in blocks]
    groups = {}
    for i, m in enumerate(head):
        tier = sum(float(m.group(3)) >= t for t in TIERS)
        groups.setdefault((m.group(2), tier), []).append(i)
    out = list(blocks)
    for (kind, _), idx in groups.items():
        for r, i in enumerate(sorted(idx, key=lambda i: float(head[i].group(3)))):
            j = LEVELS[r % len(LEVELS)]
            b = re.sub(r"\n(psi_h1|psi_h2|fraction) = [\d.]+", "", out[i])
            extra = "".join(f"\n{k} = {v}" for k, v in effect_lines(kind, j).items())
            out[i] = b.replace("\n", f" target_J {j}\n", 1) + extra
    print("\n\n".join(out))


if __name__ == "__main__":
    main()
