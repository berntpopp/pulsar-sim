# H18 — Aligner annotation that is not the truth: hidden isoforms and novelty classes

Pre-registration: `experiments/HYPOTHESES.md` § H18 (filed as H15 in `ae71d47`, renumbered in `e9cdecf`).
**Verdict: all four gates pass.** On reads whose truth the aligners never saw, STAR 2-pass recovers the most
novel junctions in every class. PULSAR emits the fewest false novel junctions. PULSAR's recall gap is
largest on novel-not-in-catalog junctions, as in H13b gap 5.

## Setup

- pulsar-sim `feat/aligner-gtf-poison` (`15c140c` feature; reads from the `23d2a72` code), `simulate`
  on GRCh38 + GENCODE v46, 2M pairs 2x150 (default `sr` model: splicing noise 1.0, pre-mRNA 0.0472),
  `--aligner-gtf-hide-fraction 0.1`, seed 42; 2 min 57 s, 7.3 GB (16 threads).
- Every aligner got only `aligner.gtf`. PULSAR `0c0b7a1` used an index built on it (3 min 53 s, 18 GB).
  STAR 2.7.11b ran 2-pass with it as sjdb, `--sjdbOverhang 149` (6 min 12 s, 38 GB). HISAT2 2.2.1 used a
  plain GRCh38 index plus `--known-splicesite-infile` from it (50 s, 4.7 GB).
- Reads renamed and shuffled by `simbench_truth.py`. Scored by `simbench_score.py` (H13 rules; novel =
  truth junction absent from `aligner.gtf`; false novel = aligned junction in neither `aligner.gtf` nor the
  truth). `annot_novel_table.py` splits novel junctions by class and by source (hidden annotated isoform
  vs splicing noise).

## Gates

| Gate | Result | Pass |
|---|---|---|
| 1 default outputs byte-identical to `4a7bca7` | 119 / 119 files of 4 synthetic runs (`simulate` sr, with events + gzip, `hifi`, `cohort` with a private event) identical, with the final binary too | yes |
| 1 option on, `--threads 1` vs `4` | 92 / 92 files identical (`simulate` + `cohort`) | yes |
| 2 hidden fraction | 22,646 / 227,977 annotated multi-exon transcripts = 0.0993, 1.1 SE from 0.1 | yes |
| 3 scorer class == `truth_junction_novelty.tsv` | 0 disagreements over every truth junction with reads | yes |
| 4 >= 200 truth junctions with reads per novel class | NIC 17,676, NNC 20,481 | yes |

13,346 of the hidden transcripts have at least one intron that no remaining `aligner.gtf` isoform carries.
Truth junctions with reads: 172,205 annotated, 706 NIC + 4,771 NNC from hidden isoforms, and
16,970 NIC + 15,710 NNC from splicing noise.

## Novel junctions by class (reported, not gated)

| Metric | PULSAR | STAR 2-pass | HISAT2 |
|---|---|---|---|
| novel read-junction recall, all | 0.725 | **0.860** | 0.796 |
| NIC read-junction recall | 0.755 | **0.871** | 0.738 |
| NNC read-junction recall | 0.707 | **0.854** | 0.832 |
| novel junction-set recall | 0.721 | **0.838** | 0.757 |
| set recall NIC, hidden isoform (706) | 0.806 | **0.897** | 0.761 |
| set recall NNC, hidden isoform (4,771) | 0.802 | **0.865** | 0.862 |
| set recall NIC, noise (16,970) | 0.780 | **0.857** | 0.727 |
| set recall NNC, noise (15,710) | 0.628 | **0.806** | 0.756 |
| false novel junctions NIC / NNC | 138 / **880** | **126** / 1,241 | 209 / 2,807 |
| false novel junctions, all | **1,018** | 1,367 | 3,016 |
| read-junction recall, all junctions | **0.958** | 0.945 | **0.958** |
| mapping F1 | 0.984 | **0.987** | 0.982 |

- **Same direction as H13b gap 5** (2x75, SQANTI-SIM reduced GTF): PULSAR is behind on de-novo junction
  recall but ahead on false novel junctions. At 2x150 the gap is smaller (PULSAR 0.725 vs STAR 0.860 on
  novel read-junctions; H13b 0.61 vs 0.87).
- PULSAR loses most on NNC noise junctions (0.63 set recall). These are shifted sites or unseen exon
  skips with no annotated anchor on one side.
- HISAT2 behaves differently from H13b: it is close to STAR on NNC but behind PULSAR on NIC. The plain
  index plus splice-site file is weaker at combining two known sites than STAR's sjdb insertion.

## Commands

```bash
A=/data/cephfs-1/scratch/groups/scholl/users/$USER/annot S=$A/src/scripts/cluster/annot_bench.sh
sbatch -p short -c 16 --mem 48G $S simA; sbatch -p short -c 4 --mem 24G $S normA
for a in pulsar star hisat2; do sbatch -p medium -c 16 --mem 64G $S index $a; done
for a in pulsar star hisat2; do sbatch -p short -c 16 --mem 64G $S align $a; sbatch -p short -c 2 --mem 16G $S score $a; done
python3 -I $A/src/scripts/cluster/annot_novel_table.py $A/simA $A/scoresA pulsar=$A/alnA/pulsar.bam \
  star=$A/alnA/star.bam hisat2=$A/alnA/hisat2.bam > results/raw/H18_table.json
```

Seed 42. Raw: `results/raw/H18_table.json` (gitignored), `$A/scoresA/*.json`, `$A/simA`, `$A/alnA` (scratch).
The scores were re-run once after a scorer fix. The first per-class read recall counted only mapped
truth reads in its denominator; the pooled metric counted all of them.

## Limits

- Hiding is per transcript, so a hidden isoform's junctions stay annotated when another kept isoform has
  them. Only the 13,346 hidden transcripts with a unique intron create novel truth.
- The novelty class matches coordinates only, strand-agnostic, as an aligner sees them. A site shared
  with an antisense gene counts as known.
- Most novel junctions with reads come from splicing noise, which is on by default. Rows with
  `event_kind = splicing_noise` in `truth_junctions.tsv` separate them.
- One seed and one read length (2x150). Indexes were not tuned beyond the H13b settings.
