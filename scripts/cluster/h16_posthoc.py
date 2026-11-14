#!/usr/bin/env python3
"""H16 post hoc (not a gate): het-SNV ranking after log-depth adjustment, and by population.

    python3 -I h16_posthoc.py <geno dir> <dir with h16_eval.py>
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, sys.argv[2])
import h16_eval as e
g = Path(sys.argv[1])
inds = (g / "prep/eval_ids.txt").read_text().split()
pop = pd.read_csv(g / "prep/eval.tsv", sep="\t").set_index("ind")["pop"]
out = {}
for a, d in (("real", "real"), ("G", "aln_G")):
    het = np.array([int(((v.nref + v.nalt) >= 10).sum()) for v in (e.allele_counts(g / f"ase_{a}", i) for i in inds)])
    dep = np.array([pd.read_csv(g / d / f"{i}.genes.tsv", sep="\t", usecols=["raw_fragments"]).raw_fragments.sum() for i in inds])
    resid = np.log(het) - np.polyval(np.polyfit(np.log(dep), np.log(het), 1), np.log(dep))
    out[a] = (het, dep, resid)
print("depth spearman real vs G", stats.spearmanr(out["real"][1], out["G"][1])[0])
print("het spearman after log-depth adjustment", stats.spearmanr(out["real"][2], out["G"][2])[0])
for p in ("EUR", "YRI"):
    m = (pop.reindex(inds) == p).to_numpy()
    print(p, int(m.sum()), "median het real", np.median(out["real"][0][m]), "G", np.median(out["G"][0][m]))
