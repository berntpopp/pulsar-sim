# H4d — `sr` structural realism by mechanism (leave-one-out over four Geuvadis runs)

- **Update (C4, `51e7104`):** the `mismatches_per_read` regression is fixed: 4/4 in `model` and `full` (was 3/4); no metric lost a cell. See the C4 section at the end.
- **Verdict:** C1 (per-cycle quality) **ACCEPTED**, C2 (homopolymer slippage + fixed-cycle mates) **ACCEPTED**, C3 (LOO expression table as the `sr` validation harness) **REJECTED** by its pre-registered gate (TLEN `D_KS` wins only 1/4 folds). H4b-gate passes over 11 metrics x 4 held-out runs: `base` 19/44, `model` (C1+C2) 29/44, `full` (C1+C2+C3) 33/44.
- **Pre-registration:** `experiments/HYPOTHESES.md` H4d, committed in `d83fe69` before any run; amended in `205b330` before any LOO result (fixed-cycle mates; first submission cancelled during its build).
- **Code under test:** `205b330` (branch `fix/sr-structure`); baseline `1d1edb3` (`v0.2-maturity`). Each fold patches a scratch copy with constants fitted on the other three runs.
- **Seeds:** 42, 43, 44 per arm and fold; distances are the mean over seeds. `realism` is deterministic.
- **Raw:** `results/raw/H4d/` (realism JSONs, per-fold fits), `results/raw/H4d_table.md` (gitignored).

## Commands

```bash
# bih-hpc, from a clone of the branch at 205b330 (job 31127319, 8 cores)
sbatch -p short -c 8 --mem 16G -t 3:00:00 --exclude=hpc-cpu-43 scripts/cluster/h4d_loo.sh
python3 -I scripts/cluster/h4d_table.py results/raw/H4d > results/raw/H4d_table.md
# committed defaults: same fits on all four runs
python3 -I scripts/cluster/h4d_sr.py quality mate1 ERR188383_1.fq.gz ERR188428_1.fq.gz ERR188454_1.fq.gz ERR204916_1.fq.gz
python3 -I scripts/cluster/h4d_sr.py slip X.fa ERR188383.bam ERR188428.bam ERR188454.bam ERR204916.bam
```

Simulation per arm: chrX subset, 4000 pairs, `--read-len 75 --frag-mean 185 --frag-sd 90`. Floor = mean real-vs-real distance of the three training runs to the held-out run.

## Root causes (found on the H4b data before any H4d simulation)

| Gap | Cause | Mechanism modelled |
|---|---|---|
| first/last-cycle quality | Real per-cycle quality changes **shape** (HiSeq cycles 1-3 cap at Q34, then Q37, then Q41; Q2 tails at the end). The old model shifted one shared marginal by an offset, giving 15% < Q20 at cycle 1 (real 1%). | C1: one marginal quantile table per cycle anchor `k/20`, same AR(1) copula. |
| indel length | 60-70% of real indels sit in homopolymers >= 6 bp, at the same sites in all four individuals, at a per-crossing rate rising from 0.4% (6 bp) to ~20% (11 bp) in every run: slippage, not germline. The simulator had almost none; its indel mix was one synthetic 1 bp germline deletion in the most-expressed transcript (101/130 events). | C2: `logistic(a + b L)` per crossing for L 6-12 plus an insertion share. Fold fits agree (`a` -10.56..-10.90, `b` 0.83..0.86, ins share 0.78-0.82). |
| read length (found while testing C2) | An `sr` read was its template window plus insertions minus deletions; with slippage indels the fixed 75-cycle length broke. The baseline already fails `read_length_bp` on `W_1/IQR` (4.2, degenerate IQR). | Fixed-cycle mates: indels shift the read along the template. |
| spliced fraction, junction motif | The random expression draw gave 22% of reads to the single-exon pseudogene `AL590763.5` (its annotated GG-AT gap is the "other" motif). Per-gene spliced fractions in shared genes agree. A harness artifact, not a default-model fault. | C3: gene TPM table from the training runs. |
| TLEN tail | Real tail (q90 ~575 bp) is mostly mates with an annotated intron between them (14-16% of unspliced pairs, 3% simulated). The non-intronic tail matches. | C3 should fix it, but see below. |
| soft clipping | Already passes after H4b (adapter read-through from short fragments). | none |

## LOO results (`D_KS / W_1/IQR` or `JSD`; mean over seeds)

| Metric | Held-out | `base` | `model` | `full` | Floor |
|---|---|---:|---:|---:|---:|
| `quality_first_10pct_cycles` | ERR188383 | 0.294 / 0.792 | 0.056 / 0.195 | 0.056 / 0.196 | 0.050 / 0.163 |
| | ERR188428 | 0.294 / 0.728 | 0.055 / 0.096 P | 0.055 / 0.097 P | 0.044 / 0.118 |
| | ERR188454 | 0.294 / 0.424 | 0.069 / 0.087 P | 0.069 / 0.086 P | 0.043 / 0.084 |
| | ERR204916 | 0.294 / 0.417 | 0.080 / 0.105 | 0.079 / 0.104 | 0.058 / 0.096 |
| `quality_last_10pct_cycles` | ERR188383 | 0.104 / 0.327 | 0.052 / 0.163 | 0.053 / 0.164 | 0.047 / 0.155 |
| | ERR188428 | 0.110 / 0.327 | 0.035 / 0.087 P | 0.034 / 0.087 P | 0.028 / 0.102 |
| | ERR188454 | 0.097 / 0.289 | 0.024 / 0.064 P | 0.023 / 0.064 P | 0.028 / 0.102 |
| | ERR204916 | 0.117 / 0.225 | 0.067 / 0.158 | 0.066 / 0.156 | 0.049 / 0.154 |
| `indel_length_class` | ERR188383 | 0.0312 | 0.0139 P | 0.0118 P | 0.0174 |
| | ERR188428 | 0.0279 | 0.0134 P | 0.0132 P | 0.0200 |
| | ERR188454 | 0.0463 | 0.0382 | 0.0322 | 0.0201 |
| | ERR204916 | 0.0500 | 0.0262 | 0.0159 P | 0.0177 |
| `junction_motif` | all four | 0.026-0.028 | 0.026-0.028 | 0.011-0.014 P | <= 0.0002 |
| `spliced_read` | all four | 0.007-0.010 P | same | 0.003-0.007 P | 0.0003 |
| `unspliced_tlen_bp` | all four | 0.114-0.175 / 0.31-0.38 | same | 0.114-0.182 / 0.21-0.29 | 0.045-0.101 / 0.07-0.12 |
| `mismatches_per_read` | all four | 0.0006-0.0048 P | 0.007-0.022 (1 fail) | 0.007-0.022 (1 fail) | 0.002-0.005 |

`P` = passes the H4b gate `d <= max(threshold, floor)`. Full per-cell table: `results/raw/H4d_table.md`.

## Gate verdicts

1. **C1 PASS.** `model` beats `base` on 4/4 folds for first- and last-cycle quality; mean 0.294/0.590 -> 0.065/0.121 and 0.107/0.292 -> 0.044/0.118. `quality_r1`/`r2` mean `D_KS` improves (0.056 -> 0.028, 0.048 -> 0.030). Gate cells: first/last 0/4 -> 2/4 each; the remaining fails sit 0.01-0.03 above the floor.
2. **C2 PASS.** `full` beats `expr` on 4/4 folds; mean `JSD` 0.0250 -> 0.0183. Gate cells 2/4 -> 3/4 (0/4 at baseline). `read_length_bp` 0/4 -> 4/4.
3. **C3 FAIL.** `spliced_read` 4/4 and `junction_motif` 4/4 (0/4 -> 4/4 gate cells), but `unspliced_tlen_bp` wins `D_KS` on only 1/4 folds (`W_1` improves on 4/4). Not adopted as the harness; recorded as evidence that the spliced and motif gaps come from the expression draw.

## What got worse (at `205b330`; fixed by C4 below)

- `mismatches_per_read`: `JSD` 0.002-0.005 -> 0.007-0.022; ERR188454 now fails (4/4 -> 3/4). Cause: `sr` substitutions are drawn from the emitted quality, and C1 now reproduces the real Q2 tails, which give `p = 0.63` per base. In real HiSeq data Q2 is a "do not trust" marker (read-segment quality control), not a calibrated error rate. The fix is to draw substitutions for Q2 bases at a measured rate. That is not done here.

## Remaining gaps

- `unspliced_tlen_bp` 0/4 in every arm. Even with the expression table, the intron-spanning tail is short because within-gene isoform shares are equal: the nf-core GTF has no GENCODE tags, so long intron-containing isoforms such as `TMSB4X` `ENST00000380636` take most fragments (simulated `TMSB4X` 13% spliced vs 32% real).
- First/last-cycle quality on ERR188383 and ERR204916: 0.01-0.03 above the floor.
- `indel_length_class` on ERR188454 (0.032 vs floor 0.020). The length law was not changed (H4b rejected a refit).
- Committed constants are fitted on all four runs. Every number above comes from fold builds that never saw the held-out run.

## Amendment 2: C4 measured low-quality substitution rate (`51e7104`)

- **Measurement** (`h4d_sr.py qerr`, STAR-aligned M bases only; germline sites with >= 2 mismatching reads and >= 20% of covering reads **excluded**, 86-101 sites per run): Q2 mismatch rate 0.141 / 0.171 / 0.170 / 0.092 (ERR188383 / 428 / 454 / 204916), Q3-Q10 0.114 / 0.114 / 0.091 / 0.152. Phred gives 0.63 at Q2. Q5-Q10 measured individually lie near Phred (0.06-0.22), so one pooled Q3-Q10 rate is used. Caveat: bases STAR soft-clipped are not counted, so low-quality tail rates are a lower bound.
- **Change:** `sr` substitutions at Q <= 2 and Q3-Q10 are drawn at the pooled measured rates (`SR_LOW_Q_ERR`, 0.1436 / 0.1177 on all four runs). Q11+ stays Phred. LOO folds refit on three runs (Q2 0.135-0.161, Q3-Q10 0.106-0.127).
- **Command:** `H4D_OUT=$SCRATCH/h4d_sr_c4 sbatch -p short -c 8 --mem 16G -t 3:00:00 --exclude=hpc-cpu-43 scripts/cluster/h4d_loo.sh` (job 31127629, seeds 42/43/44), `python3 -I scripts/cluster/h4d_table.py results/raw/H4d_c4 > results/raw/H4d_c4_table.md`.

| Held-out | `mismatches_per_read` `full` before (`205b330`) | after (`51e7104`) | Floor |
|---|---:|---:|---:|
| ERR188383 | 0.0182 | 0.0030 P | 0.0017 |
| ERR188428 | 0.0190 | 0.0063 P | 0.0019 |
| ERR188454 | 0.0218 (fail) | 0.0059 P | 0.0028 |
| ERR204916 | 0.0072 | 0.0047 P | 0.0048 |

- **Gate PASS:** `mismatches_per_read` 4/4 in `model` and `full`. Every other metric keeps its pass count (`full`: 4,3,2,2,4,0,3,4,4,4 over the order of the table above). Mean distances are within seed noise: largest change `indel_length_class` `full` 0.0183 -> 0.0198 (tolerance 0.002). C2's fold wins drop from 4/4 to 3/4, still at its gate.
- H4b-gate passes over 44 cells: `base` 19, `model` 30, `full` 34.
- **Fixed-read-length test on the old code:** `sr_indels_shift_the_read_but_keep_its_cycle_count` added to the `8c70d0d` tree fails (`all(|a| a.seq.len() == 100)`), and passes from `205b330` on.
