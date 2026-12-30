# pulsar-sim documentation

To install `pulsar-sim` and run a first simulation, start with the [project README](../README.md).

## Find what you need

| I want to… | Read |
|---|---|
| Simulate one sample or all four platforms | [Platforms and libraries](cli-guide.md#platforms-libraries--v02-defaults) |
| Add splicing changes, fusions, or other events | [Biological events](cli-guide.md#biological-events-event) |
| Test how an aligner finds unannotated junctions | [Aligner annotation](cli-guide.md#aligner-annotation-alignergtf) |
| Model PCR duplicates, GC bias, or UMIs | [Library prep](cli-guide.md#library-prep-libprep) |
| Simulate a cohort or split it across machines | [Expression and cohorts](cli-guide.md#expression--cohorts) |
| Score alignments, variants, outliers, counts, or fusions | [Scoring](scoring-and-scenarios.md#aligner-agnostic-scoring-suite) |
| Run a built-in difficult case | [Scenarios](scoring-and-scenarios.md#built-in-adversarial-scenarios---scenario) |
| Use a shipped configuration | [Preset files](scoring-and-scenarios.md#shipped-preset-files-presets) |
| Decide whether the simulator suits my study | [Known limits](known-limits.md) |

## Guides and reference

- **[CLI and simulation guide](cli-guide.md):** `simulate`, `matched`, `cohort`, `learn-profile`, and `export-fixtures`, with event, library, and cohort settings.
- **[Scoring, scenarios, and benchmarks](scoring-and-scenarios.md):** `score`, `score-outliers`, `score-counts`, `score-junction-counts`, `score-fusions`, and `realism`, plus the 11 built-in scenarios and shipped presets.
- **[Known limits](known-limits.md):** what is not modelled, and where simulated data differs from real data.

## Evidence and data

- **[Validation reports](scoring-and-scenarios.md#realism--benchmark-ledger-h4h22):** results for realism, cohorts, fusions, and performance, including missed targets.
- **[Validation plans](../experiments/HYPOTHESES.md):** the questions and pass criteria behind the reports. IDs such as `H15` link a plan to its report.
- **[Literature review](RESEARCH.md):** published methods and a comparison of existing simulators.
- **[Dataset manifest](../data_manifest.toml):** sources, checksums, and licenses for public datasets.

## Contributing

- [Contribution guide](../CONTRIBUTING.md)
- [Repository rules for contributors and coding agents](../AGENTS.md)
- [Changelog](../CHANGELOG.md)
- [Code of conduct](../CODE_OF_CONDUCT.md)
- [Security policy](../SECURITY.md)
- [MIT License](../LICENSE)

### Code layout

Each crate depends only on those above it:

| Crate | Role |
|---|---|
| `sim-core` | Genome, event, cohort, and read models, plus read checks; no file access |
| `sim-io` | Reads and writes FASTA, GTF, VCF, FASTQ, SAM/BAM, and truth files |
| `sim-score` | Scores alignments, variants, counts, junctions, outliers, and fusions |
| `sim-cli` | Provides the `pulsar-sim` command |

The workspace denies `unsafe` Rust in [`Cargo.toml`](../Cargo.toml). Each simulated read is checked against the reference before it is written.
