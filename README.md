# pulsar-sim

<p align="center">
  <a href="https://github.com/berntpopp/pulsar-sim/actions/workflows/ci.yml"><img src="https://github.com/berntpopp/pulsar-sim/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-blue.svg" alt="License: MIT"></a>
  <a href="rust-toolchain.toml"><img src="https://img.shields.io/badge/rust-1.99.1-dea584?logo=rust&logoColor=white" alt="Rust 1.99.1"></a>
  <a href="https://github.com/berntpopp/pulsar-sim/releases/tag/v0.2.9"><img src="https://img.shields.io/badge/version-v0.2.9-informational" alt="Version v0.2.9"></a>
  <a href="docs/known-limits.md"><img src="https://img.shields.io/badge/use-research%20only-lightgrey" alt="Research use only"></a>
</p>

`pulsar-sim` simulates diploid RNA-seq reads with known splicing, fusion, RNA-editing, and expression changes, then scores aligners and callers against that truth. It covers Illumina short reads, Oxford Nanopore (ONT) direct RNA and cDNA, and PacBio HiFi.

## Why use it?

Real RNA-seq data rarely comes with a complete answer key. `pulsar-sim` records where each read came from and which events it carries, so you can measure what a tool finds, misses, or invents.

- **Truth in genome coordinates:** a spliced `truth.bam`, a phased VCF, and tables for junctions, events, editing, and allele-specific expression.
- **One truth across platforms:** simulate all four read types from the same diploid reference.
- **Cohorts:** generate cases and controls with known expression and splicing outliers.
- **Reproducible:** the same seed gives the same reads and truth at any thread count.

`pulsar-sim` is a companion to the [pulsar](https://github.com/berntpopp/pulsar) aligner. It shares no code with pulsar and scores other tools in the same way.

## Install

Build from source with Rust `1.99.1` (pinned in [`rust-toolchain.toml`](rust-toolchain.toml)):

```bash
git clone https://github.com/berntpopp/pulsar-sim.git
cd pulsar-sim
cargo build --release -p sim-cli
export PATH="$PWD/target/release:$PATH"
```

## Quick start

These commands use a small built-in synthetic genome, so you do not need to download any data.

**1. Simulate reads**

```bash
pulsar-sim simulate --mode sr --reads 10000 --out-dir out/demo --threads 8
```

`out/demo` contains the reads (`R1.fq`, `R2.fq`), the reference (`reference.fa`, `transcripts.gtf`), and the truth files.

**2. Check the scorer**

Score the truth against itself:

```bash
pulsar-sim score --truth-dir out/demo --sam out/demo/truth.sam --out out/demo/score.json
```

**3. Score your aligner**

Align the reads to `out/demo/reference.fa`, then pass your SAM or BAM file:

```bash
pulsar-sim score --truth-dir out/demo --sam aligned.bam --out score.json
```

Add `--vcf calls.vcf` to score variant calls as well.

### More examples

```bash
# Use a config file, a shipped preset, or a built-in scenario
pulsar-sim simulate --config sim.toml --out-dir out/config
pulsar-sim simulate --config presets/smn1_smn2.toml --out-dir out/smn
pulsar-sim simulate --scenario long-microexon-indel --out-dir out/microexon

# Simulate all four platforms from the same diploid reference
pulsar-sim matched --reads 2000 --out-dir out/matched --threads 8

# Simulate a small cohort: 25 samples, 12 of them cases
pulsar-sim cohort --design presets/cohort_25.toml --samples 25 --cases 12 \
  --out-dir out/cohort --threads 8

# Score splicing-outlier calls
pulsar-sim score-outliers --truth out/cohort/cohort/truth_splicing_outliers.tsv \
  --calls splice_outliers.tsv --format pulsar-fraser

# Score fusion calls (the simulation must include a fusion event)
pulsar-sim score-fusions --truth out/fusion/truth_fusions.tsv --calls fusions.tsv
```

Without `--design`, a cohort uses expression settings fitted to GTEx and about 1 million molecules per sample. Split large cohorts across machines with `--shard K/N`, then combine them with `--merge`.

To simulate from your own reference, use `--fasta`, `--gtf`, and optionally `--vcf`. See the [CLI guide](docs/cli-guide.md).

## What it can do

| Command | Purpose |
|---|---|
| `simulate` | Simulate one sample as `sr`, `ont-cdna`, `ont-drna` (RNA004 or RNA002), or `hifi` reads |
| `matched` | Simulate all four platforms from the same diploid reference |
| `cohort` | Simulate many samples with outliers, private events, confounders, and optional per-sample genotypes |
| `score` | Score mapping, CIGARs, junctions, variants, editing, phasing, and allele-specific expression and splicing |
| `score-outliers` | Score expression or splicing outliers (`pulsar-fraser`, `outrider`, or `generic` tables) |
| `score-counts`, `score-junction-counts` | Compare gene or junction counts with the truth |
| `score-fusions` | Score fusion calls from Arriba, STAR-Fusion, CTAT-LR-Fusion, pulsar, or BEDPE files |
| `realism` | Compare simulated reads with a real BAM or FASTQ file |
| `learn-profile` | Learn an error profile from a SAM or BAM file |
| `export-fixtures` | Export small, reproducible test cases |

- **12 event types**, including exon skipping, intron retention, pseudoexons, poison exons, nonsense-mediated decay, read-through, and fusions.
- **11 built-in scenarios** for difficult cases such as micro-exons, indels near junctions, and *SMN1*/*SMN2*.
- **8 preset files** in [`presets/`](presets/) for disease genes, cohorts, and library preparation.
- **Variant scores by context:** read depth of at least 8 (`dp8`), near splice junctions (`near_sj`), and next to homopolymers (`homopolymer_flank`).
- **Checked output:** each read's CIGAR, sequence, and `NM` tag are checked against the reference before writing. The workspace denies `unsafe` Rust.

Only `truth.config.toml` and `truth.prov.json` differ between thread counts, because they record the run settings.

## Performance

| Task | Time | Peak memory | Source |
|---|---|---|---|
| Simulate 10 million GRCh38 read pairs (2×150 bp, 16 threads) | 3.91 min | 5.81 GiB | [Performance report](results/H15_performance.md) |
| Score 10 million read pairs | 1 min 3 s | 1.57 GiB | Informal measurement; no committed report yet |

Loading GRCh38 and GENCODE v46 takes about 46 s of each run. In our [cross-simulator benchmark](results/H13_cross_simulator.md), which predates the current performance work, ART and RSEM simulated 2 million read pairs faster than `pulsar-sim` (42 s vs 74 s). PBSIM3 was faster for ONT reads.

## Realism

We compared simulated reads with real sequencing runs. Each cell counts the metrics that were close to the real run, meaning within a fixed tolerance or the difference between two real runs, whichever was larger. Numbers in parentheses use only the difference between real runs.

| Real run | Metrics | pulsar-sim | Best other simulator |
|---|---|---|---|
| Illumina, Geuvadis | 11 | **9** (4) | RSEM 7 (4) |
| ONT cDNA, HepG2 | 10 | **6** (3) | NanoSim 5 (**4**) |
| ONT RNA004, HEK293T | 10 | 7 (4) | NanoSim 7 (**5**) |
| ONT RNA004, UHRR\* | 10 | **6** (1) | NanoSim 4 (1) |
| PacBio HiFi, UHRR | 10 | **8** (**6**) | IsoSeqSim 4 (3) |

\* Some `pulsar-sim` defaults were fitted using this run, so it is not an independent test.

These results come from one seed. See the [follow-up report](results/H13b_simulator_gaps.md) for all metrics.

## Known limits

- **Shared genotypes:** cohort samples share one genotype unless you provide `genotype_vcf`.
- **Cohort realism:** simulated cohorts do not fully match real variation in expressed variants, technical quality, or junction outliers.
- **PCR duplicates:** real libraries contain more large duplicate groups than the simulator produces.
- **Intronic reads:** these are under-represented by default in ONT direct RNA and PacBio HiFi data.
- **Learned long-read profiles:** `learn-profile` can mistake germline variants for sequencing errors. Use the built-in models for long reads.
- **Not modelled as events:** alternative polyadenylation and alternative transcription start sites.

See [Known limits](docs/known-limits.md) for measurements and details.

## Documentation

Start with the [documentation index](docs/README.md), or go directly to:

- [CLI and simulation guide](docs/cli-guide.md)
- [Scoring, scenarios, and benchmarks](docs/scoring-and-scenarios.md)
- [Known limits](docs/known-limits.md)
- [Literature review and simulator comparison](docs/RESEARCH.md)
- [Validation plans and pass criteria](experiments/HYPOTHESES.md)
- [Changelog](CHANGELOG.md)

## Disclaimer

`pulsar-sim` is research software for benchmarking and method evaluation. It is not validated or certified for clinical diagnostic use.

## Citation

If you use `pulsar-sim` in your research, cite the version you used:

> Popp B. pulsar-sim: deterministic diploid RNA-seq read simulator and ground-truth scoring suite. Version 0.2.9. 2026. https://github.com/berntpopp/pulsar-sim

Machine-readable metadata is in [`CITATION.cff`](CITATION.cff).

## Contributing and license

Read [`CONTRIBUTING.md`](CONTRIBUTING.md) and the [`CODE_OF_CONDUCT.md`](CODE_OF_CONDUCT.md) before contributing. Report vulnerabilities privately as described in [`SECURITY.md`](SECURITY.md).

`pulsar-sim` is available under the [MIT License](LICENSE). External datasets keep their own licenses, listed in [`data_manifest.toml`](data_manifest.toml).
