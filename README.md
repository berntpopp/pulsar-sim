# pulsar-sim

<p align="center">
  <a href="https://github.com/berntpopp/pulsar-sim/actions/workflows/ci.yml"><img src="https://github.com/berntpopp/pulsar-sim/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-blue" alt="License: MIT"></a>
  <a href="https://github.com/berntpopp/pulsar-sim/releases/tag/v0.2.9"><img src="https://img.shields.io/badge/version-v0.2.9-informational" alt="Version v0.2.9"></a>
  <a href="#disclaimer"><img src="https://img.shields.io/badge/use-research%20only-lightgrey" alt="Research use only"></a>
</p>

**pulsar-sim** simulates diploid RNA-seq reads for Illumina, Oxford Nanopore (ONT), and PacBio HiFi. It records
where each read came from and which splicing, fusion, RNA-editing, and expression changes it carries, then scores
aligners and callers against that truth.

## What pulsar-sim does

| | pulsar-sim |
| --- | --- |
| **Platforms** | Illumina short reads, ONT cDNA, ONT direct RNA (RNA004, RNA002), and PacBio HiFi |
| **Input** | Built-in synthetic genome, or your own FASTA, GTF, and phased VCF |
| **Events** | 12 types, including exon skipping, intron retention, pseudoexons, poison exons, read-through, and fusions |
| **Ready-made cases** | 11 built-in scenarios and 8 [preset files](docs/scoring-and-scenarios.md#preset-files) |
| **Cohorts** | Cases and controls with known expression and splicing outliers |
| **Output** | FASTQ, a spliced `truth.bam` in genome coordinates, a phased VCF, and truth tables |
| **Scoring** | Alignments, junctions, variants, phasing, allele-specific expression, counts, outliers, and fusions |
| **Checks** | Each read's CIGAR, sequence, and `NM` tag are verified against the reference before writing |
| **Determinism** | The same seed gives identical output files at any thread count |

pulsar-sim is a companion to the [pulsar](https://github.com/berntpopp/pulsar) aligner. It shares no code with
pulsar and scores every tool the same way.

### Performance

| Task | Time | Peak memory |
| --- | --- | --- |
| **Simulate 10 million GRCh38 read pairs (2×150 bp, 16 threads)** | 3.91 min | 5.81 GiB |
| **Simulate 200,000 GRCh38 HiFi reads (16 threads)** | 0.50 min | 6.27 GiB |
| **Score 10 million read pairs** (informal, no committed report) | 1 min 3 s | 1.57 GiB |

Loading the genome and annotation took 46 s of the first run and 26 s of the second
([performance report](results/H15_performance.md)). In an earlier [comparison](results/H13_cross_simulator.md),
ART and RSEM simulated 2 million read pairs faster than pulsar-sim (42 s vs 74 s), and PBSIM3 was faster for long
reads.

### Realism

Each cell counts the metrics that came close to a real sequencing run: within a fixed tolerance or the difference
between two real runs, whichever is larger. Numbers in parentheses use only the difference between real runs.

| Real run | Metrics | pulsar-sim | Best other simulator |
| --- | --- | --- | --- |
| **Illumina, Geuvadis** | 11 | **9** (4) | RSEM 7 (4) |
| **ONT cDNA, HepG2** | 10 | **6** (3) | NanoSim 5 (**4**) |
| **ONT RNA004, HEK293T** | 10 | 7 (4) | NanoSim 7 (**5**) |
| **ONT RNA004, UHRR**\* | 10 | **6** (1) | NanoSim 4 (1) |
| **PacBio HiFi, UHRR** | 10 | **8** (**6**) | IsoSeqSim 4 (3) |

\* Some pulsar-sim defaults were fitted using this run, so it is not an independent test.

The results come from one seed. See the [full report](results/H13b_simulator_gaps.md) for all metrics and
[known limits](docs/known-limits.md) for where simulated data still differs from real data.

## Installation

Build from source with Rust 1.99.1, which [rustup](https://rustup.rs/) selects from `rust-toolchain.toml`:

```bash
git clone https://github.com/berntpopp/pulsar-sim.git
cd pulsar-sim
cargo build --release -p sim-cli
export PATH="$PWD/target/release:$PATH"
```

## Quick start

These examples use the built-in synthetic genome, so there is nothing to download.

### 1. Simulate reads

```bash
pulsar-sim simulate --mode sr --reads 10000 --out-dir out/demo --threads 8
```

`out/demo` contains the reads (`R1.fq`, `R2.fq`), the reference (`reference.fa`, `transcripts.gtf`), and the truth
files. For other platforms, use `--mode ont-cdna`, `ont-drna`, or `hifi`.

### 2. Score an aligner

Align the reads to `out/demo/reference.fa`, then pass your SAM or BAM file:

```bash
pulsar-sim score --truth-dir out/demo --sam aligned.bam --out score.json
```

Add `--vcf calls.vcf` to score variant calls too. To check the setup without an aligner, score
`out/demo/truth.sam`; its mapping and junction scores are 1.0.

### 3. Simulate a cohort

```bash
pulsar-sim cohort --design presets/cohort_25.toml --samples 25 --cases 12 \
  --out-dir out/cohort --threads 8
```

This preset is small, at about 2,000 molecules per sample. Without `--design`, the default is about 1 million.

To use your own reference, add `--fasta`, `--gtf`, and optionally `--vcf`. The [CLI guide](docs/cli-guide.md)
covers all commands and settings.

## Documentation

| Page | Contents |
| --- | --- |
| [CLI guide](docs/cli-guide.md) | Commands, platforms, events, library preparation, and cohorts |
| [Scoring and scenarios](docs/scoring-and-scenarios.md) | Scoring commands, built-in scenarios, presets, and validation reports |
| [Known limits](docs/known-limits.md) | What is not modelled, and where simulated data differs from real data |
| [Literature review](docs/RESEARCH.md) | Published methods and a comparison of existing simulators |
| [All documentation](docs/README.md) | Index by task, including contributor pages |

## Crates

| Crate | Purpose |
| --- | --- |
| [`sim-core`](crates/sim-core/) | Genome, event, cohort, and read models without file I/O |
| [`sim-io`](crates/sim-io/) | FASTA, GTF, VCF, FASTQ, SAM/BAM, and truth-file readers and writers |
| [`sim-score`](crates/sim-score/) | Scoring of alignments and calls against the truth |
| [`sim-cli`](crates/sim-cli/) | The `pulsar-sim` command |

## Contributing

Read [CONTRIBUTING.md](CONTRIBUTING.md) and the [code of conduct](CODE_OF_CONDUCT.md) first. Report security
problems privately, as described in [SECURITY.md](SECURITY.md). The [changelog](CHANGELOG.md) lists past releases.

## Citing pulsar-sim

If you use pulsar-sim in published work, cite the software and the version you used. [CITATION.cff](CITATION.cff)
has the citation metadata, which GitHub also shows under "Cite this repository".

## License

- **Code:** [MIT](LICENSE)
- **External datasets:** not included; their licenses are listed in [`data_manifest.toml`](data_manifest.toml)

## Disclaimer

pulsar-sim is for research use only: benchmarking and method evaluation. It is not validated or certified for
clinical diagnostic use.
