# `pulsar-sim`

Clean-room deterministic diploid RNA-seq read simulator and aligner-agnostic ground-truth scoring suite (`MIT OR Apache-2.0`).

`pulsar-sim` generates paired-end Illumina short reads (`sr`), Oxford Nanopore direct RNA (`ont-drna`) and cDNA (`ont-cdna`) long reads, and PacBio HiFi (`hifi`) transcripts with:
- **Exact Haplotype-to-Reference CIGAR Composition:** Composes maternal (`H1`) and paternal (`H2`) phased SNVs/indels, spliced exon chains (`N`), and sequencing errors (`M/I/D/S`) into reference-coordinate `truth.sam` / `truth.bam` with mandatory per-read self-verification (`ref_span == M + D + N`, `read_len == M + I + S`, exact sequence & `NM:i` replay).
- **Allele-Specific Expression & Splicing (`ASE` / `ASJ`):** Beta-Binomial allelic ratios (`truth_ase.tsv`), cis-sQTL haplotype junction shifts (`truth_asj.tsv`), and phased `HP:i:1|2` + `PS:i` SAM tags.
- **Splicing Events & Adversarial Cases:** `SE`, `A5SS`, `A3SS`, `MXE`, `RI` (intron retention), `NAGNAG` (`±3 bp` tandem acceptors), ultra-short micro-exons (`6..=27 bp` with nearby indels), unannotated skipped cassette exons (`Ψ = 0`), and `FRASER 2.0`-style zero-sum cohort splicing outliers (`truth_junctions.tsv`, `truth_outliers.tsv`).
- **Strand-Aware RNA Editing:** `ADAR` (`A→G` on `+`, `T→C` on `-` in `5'-UAG-3'` / `Alu` clusters) and `APOBEC` (`C→T` on `+`, `G→A` on `-` in `5'-UCA-3'`) recorded in `truth_editing.tsv` and excluded from `truth_variants.vcf`.
- **Aligner-Agnostic Scoring (`pulsar-sim score`):** Evaluates any SAM/BAM/VCF/TSV output against ground truth across mapping accuracy, base-level CIGAR/indel accuracy, splice junction F1 (`0 bp` and `±10 bp`), SNP/indel F1, RNA editing false-positive rate, MEC switch error & phase block N50, ASE Spearman *r*, ASJ F1, and cohort outlier AUPRC.

## Quick Start

```bash
# Run simulation from config or built-in preset
cargo run --release -- simulate --config sim.toml --out-dir out/demo

# Run built-in adversarial scenario
cargo run --release -- simulate --scenario long-microexon-indel --out-dir out/microexon

# Score candidate alignments against truth
cargo run --release -- score --truth-dir out/demo --sam out/demo/truth.sam --out out/demo/score.json

# Realism (H4): compare simulated truth against a REAL BAM (see results/H4_realism.md)
cargo run --release -- realism --mode sr --real-bam real.bam --fasta real_ref.fa.gz --sim-dir out/demo
```

## Architecture

- `crates/sim-core`: Pure, synchronous, zero-filesystem-I/O simulation engine and mandatory self-verifier.
- `crates/sim-io`: FASTA, GTF, VCF, FASTQ/FASTQ.gz, SAM/BAM, truth TSV/JSON readers/writers, and `.prov.json` / `.config.toml` sidecars.
- `crates/sim-score`: Truth-vs-alignment and cohort outlier evaluator.
- `crates/sim-cli`: `pulsar-sim` command-line interface.

## Licence

Licensed under either of [Apache License, Version 2.0](LICENSE-APACHE) or [MIT License](LICENSE-MIT) at your option.
