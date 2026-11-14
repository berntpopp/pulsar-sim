# H19 — Poison-exon event: observed Ψ and gene-count reduction (SCN1A 20N, GRCh38)

Pre-registration: `experiments/HYPOTHESES.md` § H19 (filed as H16 in `ae71d47`, renumbered in `e9cdecf`).
**Verdict: gates 1–4 pass (gate 4 only after a fix to the emitted expectation, see below); gate 5 fails on
one clause (PULSAR read recovery on one 20N junction is 85%, the gate asked for >= 90%). PULSAR shows the event.**

## Setup

- pulsar-sim `feat/aligner-gtf-poison`: reads from the `23d2a72` code; truth `params` from `02afccc`
  (same reads, byte-checked: `R1/R2.fq.gz`, `truth_reads.tsv`, `truth_junctions.tsv` and every
  `truth_events.tsv` column except `params` identical). PULSAR `0c0b7a1` (main), full GENCODE v46 index.
- `presets/poison_exon_scn1a.toml`: 20N = ENSE00003796496, chr2:166007230-166007293 (-), 64 bp, the only
  GENCODE v46 exon in legacy intron 20 (MANE ENST00000674923 intron 23), in NMD isoform ENST00000637038;
  Ensembl REST confirms coordinates and AG/GT flanks. Ψ_H1 0.4, Ψ_H2 0.1, r 0.2 (illustrative values).
  Source: Tang et al. 2025 *JCI Insight* (PMID 39946203), Voskobiynyk et al. 2021 *PLoS Genet* (PMID 33411788).
- Runs: `simB1` = preset, `simB0` = same event with Ψ = 0 (baseline with the same truth rows); GRCh38 +
  GENCODE v46, 4M pairs 2x150, SCN1A at 2000 TPM on the H18 baseline draw, `--pre-mrna 0 --splice-noise 0`, seed 42.
  Simulation 2 min 24 s, 7.3 GB; PULSAR 3 min 08 s, 20 GB (16 threads).

## Results

| Gate | Quantity | Expected | Observed (99% CI) | Pass |
|---|---|---|---|---|
| 1 | unit tests (`cargo test`: arithmetic, PTC on both strands, rejections, streamed 2-gene run) | — | 5 tests | yes |
| 2 | event applies: NMD targets / isoforms splicing across 20N | >= 1 | 16 / 16; PTC chr2:166002625 (next exon) | yes |
| 3 | share of SCN1A fragments from inclusion copies | 0.0652 | 0.0680 (0.0645–0.0715), n = 33,650 | yes |
| 3 | Ψ among target families, H1 (copies / (copies + parents)) | 0.1176 | 0.1216 (0.1148–0.1283), n = 15,629 | yes |
| 3 | same, H2 | 0.0217 | 0.0242 (0.0211–0.0274), n = 16,012 | yes |
| 4 | SCN1A fragments B1 / B0, H1 (16,749 / 23,963) | 0.6959 | 0.699 (0.681–0.717) | yes* |
| 4 | same, H2 (16,901 / 18,013) | 0.9240 | 0.938 (0.913–0.965) | yes* |
| 5 | PULSAR reads / truth reads, left 20N junction (B1) | >= 0.9 | 95 / 112 = 0.85 | **no** |
| 5 | same, right 20N junction | >= 0.9 | 109 / 118 = 0.92 | yes |
| 5 | PULSAR 20N inclusion, B0 → B1 | B1 > B0, CIs disjoint | 0.047 (0.030–0.063) → 0.119 (0.091–0.148) | yes |
| 5 | PULSAR SCN1A fragments B1 / B0 (33,159 / 41,376) vs truth 0.8016 | in CI | 0.801 (0.786–0.817) | yes |

\* **Gate 4 as first run failed on H1.** The expectation emitted then was the molecule formula
`1 − Ψ(1 − r)m` (0.777 / 0.944). `gene_mols` for short reads counts fragments, and fragments are drawn
in proportion to effective length. SCN1A's NMD targets (MANE, ~8.4 kb) are much longer than its non-target
isoforms (retained-intron and short NMD transcripts), so the gene loses more fragments than molecules.
`02afccc` makes `gene_scale_h*` the expectation the sampler uses (isoforms weighted by `effective_length`,
copy length included; for ONT this is exactly the molecule formula, see the unit test). The table shows the
re-check against those values, with unchanged reads. The first-run values are kept on scratch
(`simB1/truth_events.molecule_scale.tsv`).

PULSAR also recovers only 91–92% of the skip-junction reads (B0 1,022 / 1,106, B1 755 / 827), so the
gate-5 failure is general SCN1A junction sensitivity at this locus, not specific to the event. The event
is clearly visible in PULSAR's FRASER-style counts and gene counts.

## Commands

```bash
A=/data/cephfs-1/scratch/groups/scholl/users/$USER/annot S=$A/src/scripts/cluster/annot_bench.sh
sbatch -p short -c 16 --mem 48G $S simB 0; sbatch -p short -c 16 --mem 48G $S simB 1
sbatch -p short -c 16 --mem 48G $S index pulsar_full
sbatch -p short -c 16 --mem 64G $S alignB 0; sbatch -p short -c 16 --mem 64G $S alignB 1
python3 -I $A/src/scripts/cluster/annot_poison_check.py $A > results/raw/H19_poison_check.json
```

Seed 42. Raw: `results/raw/H19_poison_check.json` (gitignored), run dirs `$A/simB{0,1}`, `$A/B/` (scratch).

## Limits

- The NMD frame is each isoform's longest ATG ORF, not the GTF CDS. For coding genes it is almost always
  the CDS. Non-coding isoforms can still be called targets or escapes by chance (counted in `nmd_targets`).
- An annotated isoform that already contains the exon (here ENST00000637038) keeps its GENCODE weight and
  gets no extra NMD. It is part of the gene mass and is why B0 shows 4.7% inclusion.
- Transcript-level `--expression-tsv` scales (`tx_scale`) are not in `gene_scale_h*`; gene-level tables
  (as here) and the default draw are exact.
- Ψ values are illustrative, not fitted to brain tissue.
