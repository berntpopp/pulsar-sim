# H4c — RNA004 read structure (edge quality, per-read error scales, survival truncation)

- **Verdict:** 1 of 4 pre-registered changes accepted. **`C3b` (separate per-read substitution / indel scales) passes the leave-one-out gate** and is the only change kept. `C2` (absolute end quality), `C3a` (quality-coupled error latent, the H4b proposal) and `C1` (length-dependent survival truncation) fail it and are reverted. No metric newly reaches the real-vs-real floor: `ont-drna` in-lab cells within the floor stay at 14/30 (base 14/30).
- **Pre-registration:** `experiments/HYPOTHESES.md` H4c, commit `4ffc601`, made before any LOO run.
- **Commits under test:** base `1d1edb3`; chain `C2` `00dcc96` -> `C3b` `676264f` -> `C3a` `3acfc5e` -> `C1` `c205b1d`. Kept: `C3b` re-applied alone on base, `35478ba`, which was re-tested against base because its LOO parent `C2` was rejected.
- **Seed:** `42` for every `simulate`, 20,000 reads, GRCh38 chr1 + chr22, GENCODE v46. `realism` is deterministic. The error-scale fit uses `random.Random(42)`.
- **Raw data (gitignored):** `results/raw/h4c/H4c_<variant>_vs_<1|2|U>{.json,.diag.json,_params.json}`, table `results/raw/H4c_loo_table.md`, floors `results/raw/h4b/`. Fits and simulations are in `/data/cephfs-1/scratch/groups/scholl/users/poppb_c/h4c/`.

## Diagnostics that motivated the changes (real same-lab ONT HAC runs vs the base simulator)

| | rep1 | rep2 | UHRR | sim (base) |
|---|---:|---:|---:|---:|
| Spearman read-mean Q vs mismatch rate | -0.29 | -0.27 | -0.31 | 0.01 |
| Spearman read-mean Q vs indel rate | -0.39 | -0.37 | -0.34 | 0.02 |
| Spearman mismatch vs indel rate | 0.46 | 0.43 | 0.43 | 0.65 |
| Spearman length vs read-mean Q | 0.49 | 0.49 | 0.45 | 0.07 |
| mean Q, last base / 10 / 20 / 30 from end | 9.9 / 17.6 / 20.2 / 24.6 | 10.0 / 17.6 / 20.3 / 25.2 | 10.1 / 17.6 / 20.1 / 24.5 | 20.0 / 20.1 / 20.4 / 22.7 |
| read length q05 / q50 / q95 | 282 / 1041 / 3926 | 286 / 1022 / 3825 | 226 / 956 / 3508 | 183 / 836 / 5253 |
| assigned transcript length q05 / q50 / q95 (chr1+22) | 467 / 1458 / 4879 | 467 / 1416 / 4838 | 462 / 1590 / 5493 | 247 / 1063 / 6318 |

Real truncation depends on transcript length: median coverage is 0.90 for < 1 kb transcripts and 0.38–0.53 for > 4 kb. The simulator's truncation fraction does not depend on length (median 0.86 at every length).

## Leave-one-out results (`D_KS / W_1/IQR`; ✗ = outside max(threshold, mean real-vs-real floor))

Each fold refits every constant on the two other runs: quality copula (5000 reads/run), error SDs (`h4c_err_fit.py`) and survival law (`h4c_cov.py --km`). `base` is the committed HG002-only model, so it is in-sample for rep1.

| Held-out | Metric | base | C2 | C3b | C3a | C1 | C3b alone | Floor |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| rep1 | `quality_last_10pct_cycles` | 0.094 / 0.142 ✗ | 0.078 / 0.142 ✗ | 0.079 / 0.143 ✗ | 0.079 / 0.143 ✗ | 0.052 / 0.099 | 0.094 / 0.142 ✗ | 0.035 / 0.043 |
| rep1 | `quality_r1` | 0.064 / 0.114 ✗ | 0.074 / 0.155 ✗ | 0.074 / 0.155 ✗ | 0.075 / 0.157 ✗ | 0.070 / 0.143 ✗ | 0.064 / 0.114 ✗ | 0.040 / 0.072 |
| rep1 | `read_length_bp` | 0.138 / 0.251 ✗ | 0.139 / 0.253 ✗ | 0.138 / 0.253 ✗ | 0.138 / 0.253 ✗ | 0.159 / 0.272 ✗ | 0.138 / 0.251 ✗ | 0.023 / 0.064 |
| rep1 | `mismatch_rate_per_read` | 0.066 / 0.239 ✗ | 0.070 / 0.240 ✗ | 0.054 / 0.246 ✗ | 0.055 / 0.248 ✗ | 0.057 / 0.255 ✗ | 0.047 / 0.243 ✗ | 0.038 / 0.165 |
| rep1 | `indel_rate_per_read` | 0.175 / 0.349 ✗ | 0.170 / 0.349 ✗ | 0.060 / 0.247 ✗ | 0.058 / 0.247 ✗ | 0.058 / 0.251 ✗ | 0.057 / 0.239 ✗ | 0.070 / 0.189 |
| rep2 | `quality_last_10pct_cycles` | 0.087 / 0.164 ✗ | 0.051 / 0.088 | 0.051 / 0.089 | 0.052 / 0.089 | 0.051 / 0.079 | 0.087 / 0.164 ✗ | 0.060 / 0.061 |
| rep2 | `quality_r1` | 0.040 / 0.066 | 0.036 / 0.069 | 0.036 / 0.069 | 0.035 / 0.069 | 0.040 / 0.077 | 0.040 / 0.066 | 0.070 / 0.091 |
| rep2 | `read_length_bp` | 0.136 / 0.267 ✗ | 0.137 / 0.269 ✗ | 0.137 / 0.269 ✗ | 0.137 / 0.269 ✗ | 0.152 / 0.254 ✗ | 0.136 / 0.267 ✗ | 0.019 / 0.051 |
| rep2 | `mismatch_rate_per_read` | 0.053 / 0.234 ✗ | 0.055 / 0.240 ✗ | 0.061 / 0.247 ✗ | 0.059 / 0.248 ✗ | 0.050 / 0.245 ✗ | 0.054 / 0.243 ✗ | 0.025 / 0.128 |
| rep2 | `indel_rate_per_read` | 0.144 / 0.401 ✗ | 0.141 / 0.401 ✗ | 0.103 / 0.280 ✗ | 0.101 / 0.280 ✗ | 0.102 / 0.276 ✗ | 0.102 / 0.272 ✗ | 0.041 / 0.120 |
| UHRR | `quality_last_10pct_cycles` | 0.094 / 0.120 ✗ | 0.122 / 0.172 ✗ | 0.122 / 0.172 ✗ | 0.122 / 0.172 ✗ | 0.101 / 0.140 ✗ | 0.094 / 0.120 ✗ | 0.045 / 0.051 |
| UHRR | `quality_r1` | 0.083 / 0.131 ✗ | 0.112 / 0.192 ✗ | 0.112 / 0.192 ✗ | 0.112 / 0.191 ✗ | 0.108 / 0.195 ✗ | 0.083 / 0.131 ✗ | 0.050 / 0.081 |
| UHRR | `read_length_bp` | 0.115 / 0.306 ✗ | 0.116 / 0.308 ✗ | 0.116 / 0.307 ✗ | 0.116 / 0.307 ✗ | 0.124 / 0.155 ✗ | 0.116 / 0.306 ✗ | 0.034 / 0.091 |
| UHRR | `mismatch_rate_per_read` | 0.074 / 0.204 | 0.076 / 0.214 | 0.077 / 0.216 | 0.076 / 0.214 | 0.069 / 0.199 | 0.073 / 0.206 | 0.035 / 0.217 |
| UHRR | `indel_rate_per_read` | 0.127 / 0.385 ✗ | 0.126 / 0.387 ✗ | 0.110 / 0.272 ✗ | 0.110 / 0.274 ✗ | 0.112 / 0.266 ✗ | 0.108 / 0.266 ✗ | 0.053 / 0.160 |

`quality_first_10pct_cycles`, the discrete metrics and the C1 rows for `spliced_read` / `junction_motif` are in `results/raw/H4c_loo_table.md`.

## Gate verdicts (3-fold means, child vs parent)

| Change | Target before -> after | Verdict |
|---|---|---|
| `C2` edge quality | `quality_last_10pct` 0.092 / 0.142 -> 0.084 / 0.134 | **REJECT.** UHRR fold worse by 0.028 `D_KS`. The guards `quality_r1` and `quality_first_10pct_cycles` are worse on average (UHRR +0.03 / +0.06). The end profile is reproduced (sim last-base Q 11.6 vs real 9.9–10.1), but a copula fitted on HG002 does not transfer to UHRR. |
| `C3b` error SDs (on `C2`) | mismatch 0.067 / 0.231 -> 0.064 / 0.236; indel 0.146 / 0.379 -> 0.091 / 0.266 | ACCEPT, but its parent was rejected, so it was re-tested alone. |
| **`C3b` alone vs base** | mismatch 0.064 / 0.226 -> 0.058 / 0.231; **indel 0.149 / 0.378 -> 0.089 / 0.259** | **ACCEPT** (mismatch `W_1` +0.005, inside the 0.01 tolerance; no guard moves). |
| `C3a` quality coupling | mismatch 0.064 / 0.236 -> 0.063 / 0.237; indel 0.091 / 0.266 -> 0.090 / 0.267 | **REJECT** (no marginal gain, as predicted). The joint structure is fixed: Spearman Q-vs-mismatch -0.23, Q-vs-indel -0.22 (real -0.27 to -0.39, base 0.01). |
| `C1` survival truncation | `read_length` 0.130 / 0.276 -> 0.145 / 0.227 | **REJECT** (`D_KS` worse, as predicted; `spliced_read` guard worse). |

## Exact commands

```bash
# bih-hpc, from a copy of this worktree (fits, then LOO; tarballs = git archive <sha>)
sbatch -p short --exclude=hpc-cpu-43 -c 4 --mem 16G -t 2:00:00 scripts/cluster/h4c_loo.sh
VARIANTS="base=1d1edb3 c2=00dcc96 c3b=676264f c3a=3acfc5e c1=c205b1d" \
  sbatch -p short --exclude=hpc-cpu-43 -c 16 --mem 48G -t 4:00:00 scripts/cluster/h4c_loo.sh   # job 31127566
VARIANTS="c3bonly=35478ba" sbatch -p short --exclude=hpc-cpu-43 -c 16 --mem 48G -t 2:00:00 scripts/cluster/h4c_loo.sh  # job 31128506
python3 -I scripts/cluster/h4c_loo_table.py results/raw/h4c results/raw/h4b > results/raw/H4c_loo_table.md
```

## Remaining gaps

- **`read_length_bp` (0/3):** the cause is the default expression baseline, not the RNA004 length law. Simulated reads come from transcripts that are too short (median 1.06 kb assigned vs 1.46 kb real). The measured length-dependent truncation makes this worse. Fixing it needs a dRNA capture/length weight or biotype-aware expression, which is outside the RNA004 error model and would be fitted against the simulator's own expression model.
- **`quality_last_10pct_cycles` (0/3):** the edge model reproduces the real end profile but fails LOO because the HG002-fitted copula does not transfer to UHRR. A per-sample quality level (UHRR median Q is about 1 lower) would be needed.
- **Per-read `W_1` (mismatch 2/3 fail, indel 3/3 fail):** the remaining gap sits in the top ~5% of reads, whose tail differs between runs. A mixture tail fitted on two runs did not transfer to the third.
