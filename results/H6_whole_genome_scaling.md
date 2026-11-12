# H6 — Whole-genome simulation scaling

- **Inputs (slurm-hpc):** GRCh38 primary (`GRCh38.fa`, 3.1 Gbp), GENCODE v46 (254,070 transcripts), GIAB HG002 v4.2.1 phased VCF; 1,000,000 stranded (dUTP) PE 2x150 pairs, seed 42, 16 threads, `--gzip --no-sam`. One SLURM node (`short` partition), `/usr/bin/time -v`.

| pulsar-sim commit | Wall time | Peak RSS | Note |
|---|---|---|---|
| `dc4e75c` | 8:47 | 11.9 GB | planning dominated by per-gene scans over all transcripts (`O(genes x transcripts)` in ASE/DE priors) |
| `d101c2c` | **1:01** | **8.1 GB** | one-pass cryptic-isoform map |

**Gate verdict: PASS** (`d101c2c`: 1:01 <= 5 min, 8.1 GB <= 16 GB). Exit status 0. Outputs from the `dc4e75c` run: `truth.bam` 323 MB, `R1/R2.fq.gz` 128 MB each, `truth_junctions.tsv` 48 MB, `truth_variants.vcf` 183 MB; `samtools quickcheck` not yet run on the `d101c2c` output.

- Writing `reference.fa` (3.1 GB) and `transcripts.gtf` (254 MB) per sample dominates disk use for small runs; cohort mode writes them once.
