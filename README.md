# pulsar-sim

<p align="center">
  <a href="https://github.com/berntpopp/pulsar-sim/actions/workflows/ci.yml"><img src="https://github.com/berntpopp/pulsar-sim/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-blue.svg" alt="License: MIT"></a>
  <a href="rust-toolchain.toml"><img src="https://img.shields.io/badge/rust-1.99.1-dea584?logo=rust&logoColor=white" alt="Rust 1.99.1"></a>
  <a href="https://github.com/berntpopp/pulsar-sim/releases/tag/v0.2.9"><img src="https://img.shields.io/badge/version-v0.2.9-informational" alt="Version v0.2.9"></a>
  <a href="docs/known-limits.md"><img src="https://img.shields.io/badge/use-research%20only-lightgrey" alt="Research use only"></a>
</p>

`pulsar-sim` simulates diploid RNA-seq reads with known splicing, fusion, editing, and expression changes, then scores any aligner or caller against that truth. It supports short reads (Illumina PE/SE) and long reads (ONT direct RNA/cDNA, PacBio HiFi), and is developed as an independent companion to [PULSAR](https://github.com/berntpopp/pulsar).

## Install

Build from source with Rust `1.99.1` ([`rust-toolchain.toml`](rust-toolchain.toml)):

```bash
cargo build --release -p sim-cli
# Binary: target/release/pulsar-sim
```

## Quick start

```bash
# 1. Simulate diploid reads from a config or built-in --scenario (or all 4 platforms via `matched`)
pulsar-sim simulate --config sim.toml --out-dir out/demo
# Shipped preset config & matched multi-platform run:
#   pulsar-sim simulate --config presets/smn1_smn2.toml --out-dir out/smn
#   pulsar-sim matched --reads 2000 --out-dir out/matched --threads 8

# 2. Simulate a 25-sample GTEx-calibrated case/control cohort (matches PULSAR's N >= 25 default; shardable via --shard K/N and --merge)
pulsar-sim cohort --samples 25 --cases 12 --out-dir out/cohort --threads 8

# 3. Sanity check: score the truth against itself. Replace --sam with your aligner's output.
pulsar-sim score --truth-dir out/demo --sam out/demo/truth.sam --out out/demo/score.json
# Cohort & fusion scoring:
#   pulsar-sim score-outliers --truth out/cohort/cohort/truth_splicing_outliers.tsv --calls splice_outliers.tsv --format pulsar-fraser
#   pulsar-sim score-fusions  --truth out/demo/truth_fusions.tsv --calls fusions.tsv
```

## Capabilities & Verified Highlights

| Subcommand | Role & Outputs |
|---|---|
| `simulate` / `matched` | Streaming `sr`, `ont-cdna`, `ont-drna` (RNA004/002), and `hifi` reads, BGZF `truth.bam`, optional `truth.sam`, `truth_*.tsv`, `truth_variants.vcf`, `truth.prov.json`, and optional `aligner.gtf` |
| `cohort` | Multi-sample GTEx-fitted NB expression, latent confounders, proband-private `[[sample_event]]`, shared or per-sample `genotype_vcf` + cis-QTLs, technical covariates, and `--shard`/`--merge` |
| `score` | Streaming alignment, base-CIGAR, `0 bp`/`±10 bp` junction, SNV/indel, editing FPR, MEC phasing, ASE/ASJ, and stratified (`dp8`, `near_sj`, `homopolymer_flank`) `ScoreReport` |
| `score-outliers`, `score-counts`, `score-junction-counts`, `score-fusions` | Cohort outlier AUPRC/precision/recall (`pulsar-fraser`, `outrider`, `generic`), gene/junction count correlation, and fusion breakpoint recall (Arriba, STAR-Fusion, CTAT-LR-Fusion, native PULSAR, BEDPE) |
| `realism`, `learn-profile`, `export-fixtures` | Real-data BAM/FASTQ distribution checks, empirical error-profile learning, and deterministic scenario fixture export |

- **Streaming scoring:** `pulsar-sim score` streams candidate SAM and BAM files directly, scoring 10 million read pairs in 1m03s using 1.57 GiB of RAM. It emits stratified variant buckets (`dp8`, `near_sj`, `homopolymer_flank`), and `score-outliers` / `score-fusions` accept native PULSAR column names directly.
- **Whole-genome scale & disease-gene scenarios:** Simulates 10 million GRCh38 `2×150` PE pairs in `3.91 min` (`5.81 GiB` peak RSS, 16 threads; [`results/H15_performance.md`](results/H15_performance.md)); ships 11 built-in `--scenario` presets, 6 preset files in `presets/` (5 TOML configs/events including [`presets/smn1_smn2.toml`](presets/smn1_smn2.toml), plus a Geuvadis technical-covariate TSV), 12 `[[event]]` classes (fusions, poison exons, deep-intronic pseudoexons, PTC/NMD, sQTL, DoG/chimeras), and shared cohort VCFs.
- **Determinism & safety:** Byte-identical outputs across `--threads` (seeded `ChaCha8Rng`), mandatory per-read CIGAR/sequence/`NM:i` self-verification before emission, and workspace-wide `unsafe_code = "deny"`.

Full CLI reference, scoring schemas, known limits, and benchmark ledgers: [`docs/cli-guide.md`](docs/cli-guide.md) · [`docs/scoring-and-scenarios.md`](docs/scoring-and-scenarios.md) · [`docs/known-limits.md`](docs/known-limits.md) · [`docs/RESEARCH.md`](docs/RESEARCH.md).

## Documentation

Start at the **[Documentation Hub (`docs/README.md`)](docs/README.md)**:

- **[CLI & Simulation Guide](docs/cli-guide.md)** — platforms, `v0.2` defaults, `[[event]]` specs, `aligner.gtf`, `[libprep]`, cohorts, sharding, genotypes, technical covariates, and dataset setup
- **[Scoring, Scenarios & Benchmarks](docs/scoring-and-scenarios.md)** — `score` / `score-*` metrics, stratified `ScoreReport`, 11 built-in `--scenario` presets, 6 shipped `presets/` files, and `H4`–`H22` validation ledger
- **[Known Limits](docs/known-limits.md)** — cohort genotype scope, missed realism targets (`H16`, `H21`, `H22`), platform caveats, and config defaults
- **[Research Synthesis (`docs/RESEARCH.md`)](docs/RESEARCH.md)** — clean-room literature review and cross-simulator capability matrix
- **[Pre-Registered Hypotheses (`experiments/HYPOTHESES.md`)](experiments/HYPOTHESES.md)** — falsifiable realism, cohort, and scaling gates

## Community, Citation & License

- **Contributing:** Read [`CONTRIBUTING.md`](CONTRIBUTING.md) (clean-room rule, quality gates, and safety budgets) and [`CODE_OF_CONDUCT.md`](CODE_OF_CONDUCT.md).
- **Security:** Report vulnerabilities privately via [`SECURITY.md`](SECURITY.md).
- **Citation:** See [`CITATION.cff`](CITATION.cff) (CFF v1.2.0).
- **License:** Licensed under the **[MIT License](LICENSE)**. External datasets fetched into `data/` remain governed by their upstream licenses in [`data_manifest.toml`](data_manifest.toml).
