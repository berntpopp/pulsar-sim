# H20b — Duplicate-set size tail: per-molecule PCR efficiency heterogeneity

- **Verdict: FAIL (2 / 4 pre-registered gates pass).** Gate 1 (unset keys are a no-op) and gate 4 (duplicate fraction and library size) pass; gate 2 (set-size JSD within the floor) and gate 3 (sets of 2 and >= 5) fail on 4/4 held-out runs. Beta-distributed efficiency moves the shape the right way (JSD 0.039 -> 0.033, share in sets >= 5 0.0011 -> 0.0029) but stays 10x short of the real tail.
- **Why it cannot pass (diagnostic, after the evaluation):** 80-87% of real pairs in duplicate sets >= 5 lie in 20 100-kb bins: the rDNA-adjacent locus chr21:8.2 Mb (residual rRNA), chrM, EEF1A1 (chr6:73.5 Mb), ACTB (chr7:5.5 Mb), the IGH / IGK loci of these B-cell lines (chr14:105.8 Mb, chr2:88.8 Mb). The tail comes from a few extremely abundant molecules (expression / contamination concentration), not from PCR skew of ordinary molecules. A per-molecule efficiency can raise a molecule's copy number at most `(2 / (1 + mu))^15`-fold over the mean and, at the train duplicate fraction (0.12, about 1.1 reads per observed molecule), cannot create families of 9-16 or 17+ reads without also creating far too many families of 2.
- **Pre-registration:** `experiments/HYPOTHESES.md` H20b (`1438833`), amended in `5533a0a` before any fit (mean efficiency freed). Preset frozen in `adaadf7` before the held-out runs.
- **Code:** `feat/libprep-dup-tail` `fa74519` + sidecar fix `cb36e62` (`pcr_efficiency_concentration`, `start_bias_sample_sd`; unset keys not serialised). Baseline `v0.2-maturity` `90c4b36`.
- **Seeds:** check sim 401; evaluation 42-45 (`tail_<seed>`); start-spread sims 501-508 (`spread_<k>`); offline copy model `random.Random(401)`.
- **Raw:** `results/raw/H20/` (gitignored): `stats/sim_{tail,spread,tailcheck}_*.json`, `gate_b.txt`, `tail_diag.txt`, `fit/tail_v0.toml`.

## Commands

```bash
scripts/cluster/h15_gate_local.sh target/gate  # + target/gate/gate_b.sh (preset and new-key cases), bin/base = 90c4b36
python3 -I scripts/cluster/h20_libprep.py tailfit 6000000 real_HG00285.json real_HG00380.json real_HG00180.json real_NA12399.json
sbatch -c 16 --mem 48G h20_run.sh sim tailcheck 401 6000000 fit/tail_v0.toml truth
sbatch -c 16 --mem 48G h20_run.sh sim tail_<s> <s> 6000000 fit/preset_tail.toml align     # s = 42..45
sbatch -c 8 --mem 32G h20_run.sh sim spread_<k> <500+k> 1000000 fit/preset_tail.toml truth  # k = 1..8
python3 -I h20_libprep.py tailgates stats train.txt test.txt
python3 -I scripts/cluster/h20b_tail_diag.py real/HG00180.bam real/HG00285.bam sim/base_42/aln.bam
```

## Fit (train only)

Offline grid (the simulator's copy model; library size matched to the train duplicate fraction 0.1223, JSD to the train mean set-size shares `[0.823, 0.071, 0.028, 0.016, 0.027, 0.016, 0.020]`): best `pcr_efficiency = 0.5`, `pcr_efficiency_concentration = 20`, `pcr_library_size = 6.29e7`, JSD 0.043 (H20 model `mu = 0.9`, `c = 0`: 0.059; worst cell 0.059). Every cell predicts 0.17-0.20 of pairs in sets of 2 and <= 0.004 in sets >= 5. Check sim (6M pairs, truth BAM): duplicate fraction 0.131 vs 0.122, no correction (threshold 0.01). `start_bias_sample_sd`: fitted per-run exponents 0.76 / 0.84 / 0.76 / 0.79 -> sd(ln a) = 0.049.

## Gate 1 — unset keys are a no-op (PASS)

18/18 byte-identical vs `90c4b36`: the 12 H15 local cases (sr PE / SE, ont-cdna, hifi, events, cohort; threads 1 and 8) and sr PE / SE with the H20 preset (no new keys) at threads 1 and 8. The first run differed only in `truth.config.toml` / `truth.prov.json` (the new keys were serialised as 0); fixed by skipping them when unset, then re-run. With both keys set, threads 1 = threads 8 (sr PE, 3-sample cohort).

## Gates 2-4 — held-out (`libprep` = H20 preset, `tail` = H20b preset; 4 replicates each)

| Held-out | arm | `set_size_jsd` (floor) | share in sets of 2: sim / real | share in sets >= 5: sim / real | `dup_frac_abs` (floor) | `lib_size_log2` (floor) |
|---|---|---|---|---|---|---|
| NA20758 | libprep | 0.037 (0.010) | 0.190 / 0.073 | 0.0011 / 0.0324 | 0.024 (0.041) | 0.327 (0.543) |
| | tail | 0.030 (0.010) | 0.179 / 0.073 | 0.0029 / 0.0324 | 0.032 (0.041) | 0.429 (0.543) |
| HG00315 | libprep | 0.038 (0.010) | 0.190 / 0.069 | 0.0011 / 0.0322 | 0.027 (0.043) | 0.379 (0.569) |
| | tail | 0.032 (0.010) | 0.179 / 0.069 | 0.0029 / 0.0322 | 0.035 (0.043) | 0.481 (0.569) |
| HG00123 | libprep | 0.039 (0.009) | 0.190 / 0.070 | 0.0011 / 0.0365 | 0.023 (0.040) | 0.332 (0.546) |
| | tail | 0.033 (0.009) | 0.179 / 0.070 | 0.0029 / 0.0365 | 0.031 (0.040) | 0.434 (0.546) |
| NA19117 | libprep | 0.042 (0.010) | 0.190 / 0.061 | 0.0011 / 0.0316 | 0.035 (0.046) | 0.529 (0.644) |
| | tail | 0.037 (0.010) | 0.179 / 0.061 | 0.0029 / 0.0316 | 0.043 (0.046) | 0.632 (0.644) |

2. **FAIL** — `tail` JSD 0.030-0.037 vs floor 0.009-0.010 (0/4).
3. **FAIL** — sets of 2: |Δ| 0.106-0.118 (bound 0.02); sets >= 5: 0.08-0.09x real (bound 0.67-1.5x); 0/4.
4. **PASS** — `dup_frac_abs` <= max(0.03, floor) and `lib_size_log2` <= max(0.5, floor) on 4/4 (both slightly worse than the H20 preset).

Other metrics of the `tail` arm are unchanged from H20 within noise: `start_maxabs` 0.053 / 0.102 / 0.106 / 0.026 (floor 0.050 / 0.099 / 0.103 / 0.030), `gc_rms_log2` 0.166 / 0.088 / 0.090 / 0.101, mean-curve r 0.977. Simulation wall 75-80 s (6M pairs, 16 threads).

## Start composition across samples (reported, not gated)

8 simulated samples (1M pairs, truth BAM, `start_bias_sample_sd = 0.049`): pairwise `start_maxabs` median 0.010, 95th percentile 0.019. Mean distance of each real run to the simulated samples: train 0.019 / 0.023 / 0.025 / 0.029 (1 of 4 within the spread), held-out NA20758 0.051, HG00315 0.100, HG00123 0.104, NA19117 0.026 (0 of 4 within). The fitted between-sample variation of priming-bias *strength* among the four train runs is small (sd 0.05 on the log exponent); the held-out runs HG00315 / HG00123 differ in the *shape* of the start profile (a library batch absent from train), which a strength exponent cannot express. Not tuned further on the held-out runs.

## Limits and next step

- The duplicate tail needs locus-level abundance: residual rRNA / mitochondrial reads and the extreme expression of a few LCL genes (IG, ACTB, EEF1A1) at realistic fragment-position concentration. The simulator has no rRNA contamination model and draws fragment starts nearly uniformly within a transcript, so its natural duplicate rate is 0.5% vs real natural plus PCR ~8-20%. A follow-up would add an rRNA / chrM contamination fraction and test positional concentration, pre-registered on the same split.
- The H20b preset keeps the H20 gate-5 passes (duplicate fraction, library size) and slightly improves the shape; it replaces the H20 preset (still available at `4a3640e`).
- `start_bias_sample_sd` models only bias strength; profile shape differences between library batches are not modelled.
