# Changelog

All notable releases of `pulsar-sim` are summarized here.

## Unreleased

- Public-release documentation rewrite, lowercase `pulsar`/`pulsar-sim` normalization across docs and comments, sanitized cluster/result paths, complete `Cargo.toml` metadata, pinned CI actions, and GitHub issue/PR templates.

## [0.2.9] — 2026-12-29

- `smn1-smn2` paralog splicing scenario preset (`presets/smn1_smn2.toml`) and updated documentation.

## [0.2.8] — 2026-12-29

- `score-outliers` and `score-fusions` accept native `pulsar` column names directly.
- Stratified variant buckets (`dp8`, `near_sj`, `homopolymer_flank`) in `ScoreReport`.

## [0.2.5] — 2026-12-03

- Runtime SIMD `zlib-rs`, `panic = "abort"`, and representation-invariant VCF indel scoring.

## [0.2.2] — 2026-11-15

- `cohort --shard K/N` and `--merge` for multi-node cohort simulation.

## [0.2.0] — 2026-11-14

- Multi-platform `simulate` and `matched` (`sr`, `ont-cdna`, `ont-drna`, `hifi`), GTEx-calibrated `cohort` mode, 12 `[[event]]` classes, and streaming SAM/BAM `score` subcommand.

## [0.1.0] — 2026-11-03

- Initial deterministic diploid RNA-seq read simulator with mandatory per-read CIGAR/sequence/`NM:i` invariant verification.
