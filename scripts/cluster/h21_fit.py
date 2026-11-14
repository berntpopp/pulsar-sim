#!/usr/bin/env python3
"""H21 fit: technical covariate table (sim units) and library-size parameters from the fit-set real libraries.

    python3 -I h21_fit.py <confound dir> <out technical.tsv> <out fit.json> [h22]

Calibration: pilot/<k>/ holds a one-sample cohort with one technical row (technical.tsv), its samples.tsv and the
QC of its PULSAR alignment (qc.json). Per covariate the measured QC metric is a piecewise-linear, monotone
(running max) function of the simulator parameter, extrapolated linearly past the grid; each fit-set library's
metric is inverted through it. depth = median fit-set n / (pilot n per simulated molecule); depth_sdlog = SD of
log n over the fit set.
h22 (H22 fix): the intronic share is inverted as a share of nuclear reads, intronic / (1 - mt - rrna), for pilots and
real libraries (the pilot grid raised mt with pre_mrna, which diluted the high pilots' intronic share); rrna_fraction is
left out (rRNA comes from the libprep loci); depth_sdlog = 1.4826 MAD of log n.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

MAP = {"pre_mrna_fraction": "intronic", "degradation_per_kb": "bias3", "mt_fraction": "mt", "rrna_fraction": "rrna"}
LIMIT = {"pre_mrna_fraction": 0.95, "degradation_per_kb": 50.0, "mt_fraction": 0.9, "rrna_fraction": 0.5}


def invert(x, y, v):
    """Parameter giving metric v on the monotone piecewise-linear curve through (x, y)."""
    o = np.argsort(x)
    x, y = np.asarray(x)[o], np.maximum.accumulate(np.asarray(y)[o])
    if v <= y[0]:
        return float(x[0]) if y[1] == y[0] else float(x[0] + (v - y[0]) * (x[1] - x[0]) / (y[1] - y[0]))
    if v >= y[-1]:
        return float(x[-1] + (v - y[-1]) * (x[-1] - x[-2]) / max(y[-1] - y[-2], 1e-12))
    return float(np.interp(v, y, x))


def main(a):
    root, out_tsv, out_json, h22 = Path(a[0]), Path(a[1]), Path(a[2]), a[3:] == ["h22"]
    pilots = sorted(p for p in (root / "pilot").iterdir() if (p / "qc.json").exists())
    par = pd.DataFrame([pd.read_csv(p / "technical.tsv", sep="\t").iloc[0] for p in pilots])
    qc = pd.DataFrame([json.loads((p / "qc.json").read_text()) for p in pilots])
    if h22:  # the pilot reads are gone; H22 keeps the H21 per-molecule yield
        mol = list(qc.n / json.loads((root / "fit.json").read_text())["n_per_molecule"])
    else:
        mol = [pd.read_csv(p / "out/cohort/samples.tsv", sep="\t").realised_molecules[0] for p in pilots]
    ids = (root / "prep/fit_ids.txt").read_text().split()
    real = pd.DataFrame([json.loads((root / "qc_fit" / f"{i}.json").read_text()) for i in ids], index=ids)
    tab = pd.DataFrame({"fit_sample": ids})
    if h22:
        for d in (qc, real):
            d["intronic"] = d.intronic / (1 - d.mt - d.rrna)
    for col, metric in MAP.items():
        if h22 and col == "rrna_fraction":
            continue
        v = [invert(par[col], qc[metric], m) for m in real[metric]]
        tab[col] = np.clip(v, 0.0, LIMIT[col]).round(6)
    tab.to_csv(out_tsv, sep="\t", index=False)
    per_mol = float(np.mean(qc.n / np.asarray(mol)))
    fit = {"pilots": [p.name for p in pilots], "pilot_params": par.to_dict("list"), "pilot_qc": qc.to_dict("list"),
           "n_per_molecule": per_mol, "depth": round(float(real.n.median() / per_mol)),
           "depth_sdlog": round(float(np.log(real.n).std(ddof=1) if not h22 else
                                      1.4826 * (np.log(real.n) - np.log(real.n).median()).abs().median()), 4),
           "real_fit_quantiles": real.quantile([0.1, 0.5, 0.9]).to_dict()}
    out_json.write_text(json.dumps(fit, indent=1))
    print(json.dumps(fit, indent=1))


if __name__ == "__main__":
    main(sys.argv[1:])
