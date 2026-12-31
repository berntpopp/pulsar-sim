# Documentation

These pages describe version 0.2.9. For an overview and quick start, see the project [README](../README.md).

## Find a task

| Task | Section |
| --- | --- |
| Simulate one sample or all platforms | [Commands](cli-guide.md#commands) and [platforms](cli-guide.md#platforms) |
| Add splicing changes, fusions, or other events | [Biological events](cli-guide.md#biological-events) |
| Test how an aligner finds unannotated junctions | [Aligner annotation](cli-guide.md#aligner-annotation) |
| Model PCR duplicates, GC bias, or UMIs | [Library preparation](cli-guide.md#library-preparation) |
| Simulate a cohort or split it across machines | [Cohorts](cli-guide.md#cohorts) |
| Score alignments, variants, outliers, counts, or fusions | [Scoring](scoring-and-scenarios.md#scoring) |
| Run a ready-made difficult case | [Scenarios](scoring-and-scenarios.md#built-in-scenarios) and [presets](scoring-and-scenarios.md#preset-files) |

## User guide

| Page | Contents |
| --- | --- |
| [CLI guide](cli-guide.md) | Commands, platforms, events, library preparation, cohorts, and output files |
| [Scoring and scenarios](scoring-and-scenarios.md) | Scoring commands, input formats, scenarios, and presets |
| [Known limits](known-limits.md) | What is not modelled, and where simulated data differs from real data |

## Evidence

| Page | Contents |
| --- | --- |
| [Validation reports](scoring-and-scenarios.md#validation-reports) | Realism, cohort, fusion, and performance results, including missed targets |
| [Validation plans](../experiments/HYPOTHESES.md) | Questions and pass criteria. IDs such as `H15` link a plan to its report |
| [Literature review](RESEARCH.md) | Published methods and a comparison of existing simulators |
| [Dataset manifest](../data_manifest.toml) | Sources, checksums, and licenses of public datasets |

## Development

| Page | Contents |
| --- | --- |
| [Contributing](../CONTRIBUTING.md) | How to propose a change |
| [Agent guidelines](../AGENTS.md) | Engineering rules that every code change must follow |
| [Changelog](../CHANGELOG.md) | Release notes |
| [Code of conduct](../CODE_OF_CONDUCT.md) | Community standards |
| [Security policy](../SECURITY.md) | Reporting vulnerabilities |
