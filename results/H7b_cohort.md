# H7b — Rare-disease cohort at observable depth (pre-registered gates in `experiments/HYPOTHESES.md`)

- **Jobs (slurm-hpc):** simulation `31120857`; benchmark `31123985` (1:48 wall); comparators `31123986` (STAR/HISAT2/PULSAR alignments; its final count step failed on a spool-path bug, fixed here and re-run with `srun`).
- **Software:** pulsar-sim `v0.2-maturity` (seed 43 gene pick, seed 42 cohort); PULSAR `integration/h5-h7` at `db52302` (the later `a902fb8` only touches long-read seeding; short-read output is byte-identical); pulsar-analyses `fix/deep-intronic-stats` `67b4076`.
- **Design:** identical to H7 (24 samples, 4 cases, 10M stranded 2x150 fragments, GRCh38 + GENCODE v46 + HG002, NB cohort with outliers, no VCF to PULSAR, `--primary-only --low-mem`). Case genes picked with TPM >= 150: RPGRIP1L (CASE_01), PARP4 (CASE_02), EDRF1 (CASE_03), EXD2 (CASE_04).

```bash
python3 -I scripts/cluster/pick_event_genes.py gencode.v46.gtf <1M-run>/truth_de.tsv 4 150 43 > events_cases_h7b.toml
H7_OUT=<scratch>/h7b H7_PULSAR=<integration build> H7_ANALYSES=<analyses fix> sbatch scripts/cluster/h7_cohort_benchmark.sh events_cases_h7b.toml 24 4 10000000
H7B_SCRIPTS=$PWD/scripts/cluster sbatch scripts/cluster/h7b_compare.sh <scratch>/h7b <pulsar> <pidx>
```

## Gate verdicts

| Gate | Threshold | Observed | Verdict |
|---|---|---|---|
| annotated junction recall (median / min of 24) | >= 0.95 | 0.985 / 0.981 | PASS |
| split-count Pearson log1p (median / min) | >= 0.95 | 0.977 / 0.974 | PASS |
| novel pseudoexon junction recall | >= 0.8 | **1.00 (8/8)** | PASS |
| `discover_deep_intronic.py` pseudoexon recall | >= 0.75 | **1.00 (4/4)** | PASS |
| `discover_deep_intronic.py` precision | >= 0.5 | **1.00 (4/4, no control calls)** | PASS |

Other metrics: junction precision median 0.996; gene-count Pearson log1p 0.958; CASE_01 mapping F1 0.987, exact junction F1 0.989, CIGAR indel recall 0.874 (H7: 0.716).

All four calls are `two_sided;ref_noncanonical` with robust z 7.9–10.1 and pseudoexon island depth 18–98x against a flank of <= 7x.

## Created-junction read recall vs comparators (same reads)

Fragments with an `N` gap exactly on the injected junction (primary, mapped):

| Case | Junction | Ref motif | Truth | PULSAR | STAR 2-pass | HISAT2 |
|---|---|---|---|---|---|---|
| CASE_01 RPGRIP1L | variant-created | TT-AG | 16 | 12 | 12 | 15 |
| CASE_01 | partner | GT-AG | 19 | 15 | 18 | 10 |
| CASE_02 PARP4 | variant-created | TT-AG | 42 | 22 | 35 | 39 |
| CASE_02 | partner | GT-AG | 19 | 16 | 18 | 19 |
| CASE_03 EDRF1 | partner | GT-AG | 96 | 74 | 87 | 82 |
| CASE_03 | variant-created | CT-AG | 92 | 41 | 78 | 87 |
| CASE_04 EXD2 | partner | GT-AG | 28 | 24 | 27 | 24 |
| CASE_04 | variant-created | TT-AG | 36 | 28 | 26 | 16 |
| **Total** | | | **348** | **232 (0.67)** | **301 (0.86)** | **292 (0.84)** |

## Interpretation

- With observable depth, the fixed PULSAR + pulsar-analyses chain finds every injected donor-gain pseudoexon with no false positives in 20 controls. So the H7 failures came from depth (1 truth read per created junction) plus the two fixed bugs, not from a remaining detection limit.
- PULSAR still recovers fewer reads per pseudoexon junction than STAR and HISAT2 (0.67 vs 0.84–0.86), worst on the variant-created donor (CASE_03: 41/92, CASE_02: 22/42). Detection survives because the screen needs only >= 3 reads, but z-scores and PSI are biased low, and low-depth cases (as in H7) will be lost first. This is the next PULSAR fix.
- Report redundancy: each pseudoexon also appears as an `OneSided_DeepIntronic` row for the same carrier, so the REPORT header counts "4 one-sided cryptics" that are the same events. The scorer counts them once; pulsar-analyses should suppress one-sided rows already covered by a two-sided call.
