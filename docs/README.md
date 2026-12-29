# `pulsar-sim` Documentation

Guides, scoring reference, known limits, and validation reports for `pulsar-sim`. For installation and a 3-command quick start, see [`README.md`](../README.md).

## Usage & Simulation

- **[CLI & Simulation Guide](cli-guide.md)** — `simulate`, `matched`, `cohort`, `learn-profile`, `realism`, `export-fixtures`, platform/library error models, `v0.2` defaults, biological `[[event]]` and `[[sample_event]]` specs, `aligner.gtf`, `[libprep]`, sharding, per-sample genotypes/QTLs, technical covariates, and benchmark dataset setup.

## Scoring, Scenarios & Validation

- **[Scoring, Scenarios & Benchmarks](scoring-and-scenarios.md)** — `score`, `score-outliers`, `score-counts`, `score-junction-counts`, `score-fusions`, streaming SAM/BAM scoring and stratified `ScoreReport`, all 11 built-in `--scenario` presets (`smn1-smn2`), 6 shipped files in `presets/`, and the `H4`–`H22` verification ledger.
- **[Known Limits](known-limits.md)** — cohort genotype scope, missed realism targets (`H16`, `H21`, `H22`), platform caveats, and config defaults.
- **[Research Synthesis (`docs/RESEARCH.md`)](RESEARCH.md)** — clean-room literature synthesis and cross-simulator capability matrix.
- **[Pre-Registered Hypotheses (`experiments/HYPOTHESES.md`)](../experiments/HYPOTHESES.md)** — falsifiable realism, cohort, fusion, and performance gates.
- **[Dataset Manifest (`data_manifest.toml`)](../data_manifest.toml)** — SHA-256-pinned public datasets and upstream licenses.

## Development & Governance

- **[Contributing (`CONTRIBUTING.md`)](../CONTRIBUTING.md)** — clean-room rule, quality gates, safety budgets, and PR discipline.
- **[Agent & Safety Rules (`AGENTS.md`)](../AGENTS.md)** — workspace rules, crate DAG, and verification commands.
- **[Code of Conduct (`CODE_OF_CONDUCT.md`)](../CODE_OF_CONDUCT.md)** & **[Security Policy (`SECURITY.md`)](../SECURITY.md)** — community standards and private vulnerability disclosure.
- **[License (`LICENSE`)](../LICENSE)** — MIT License.

### Workspace Crate DAG & Safety Discipline

```text
sim-core   (pure, sync, zero filesystem I/O: diploid genome, events, cohort model, read engine, CIGAR verifier)
    ▲
sim-io     (FASTA, GTF, VCF, FASTQ/FASTQ.gz, SAM/BAM + pure-Rust BGZF, truth TSV/JSON, provenance sidecars)
    ▲
sim-score  (streaming SAM/BAM scorer, stratified ScoreReport, cohort/count/junction/fusion evaluators)
    ▲
sim-cli    (`pulsar-sim` binary: `simulate`, `matched`, `cohort`, `learn-profile`, `score`, `score-*`, `realism`, `export-fixtures`)
```

`unsafe_code = "deny"` is enforced workspace-wide via [`Cargo.toml`](../Cargo.toml), with zero `unsafe` blocks in the repository and mandatory per-read CIGAR/sequence/`NM:i` replay verification before emission.
