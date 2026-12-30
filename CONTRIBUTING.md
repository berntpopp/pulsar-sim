# Contributing to `pulsar-sim`

Thank you for your interest in contributing to `pulsar-sim`.

## Clean-Room Rule

`pulsar-sim` is a clean-room implementation written strictly from published mathematical specifications and [`docs/RESEARCH.md`](docs/RESEARCH.md). It shares zero code, coordinate helpers, or assumptions with `pulsar` or any aligner under test. **Do not copy, port, or translate third-party simulator source code** (for example `BEERS2`, `CAMPAREE`, `RSEM`, `ASimulatoR`, `ART`, `splice_sim`, `NanoSim`, `PBSIM3`, `Badread`, `SQANTI-SIM`, or `AsaruSim`).

## Development Setup & Verification

`pulsar-sim` pins Rust `1.99.1` (Edition `2024`, Cargo resolver `3`) in [`rust-toolchain.toml`](rust-toolchain.toml).

```bash
# Fast local check (fmt, clippy, <=700 LOC/file, cargo nextest)
./scripts/check.sh

# Full pre-PR gate (+ doctest, docs, shear, typos, deny, meta)
./scripts/check.sh full
```

Never commit downloaded external datasets (`data/` is gitignored; pin URLs, SHA-256 checksums, and upstream licenses in [`data_manifest.toml`](data_manifest.toml)). Tiny deterministic fixtures (`< 200 KB`) go under `fixtures/` with clear provenance comments.

## Engineering & Safety Budgets

Enforced by [`Cargo.toml`](Cargo.toml), [`clippy.toml`](clippy.toml), and [`scripts/check.sh`](scripts/check.sh):

- **Crate DAG (dependencies point left only):** `sim-core` (pure, sync, zero filesystem I/O) ← `sim-io` ← `sim-score` ← `sim-cli`.
- **Size & complexity:** `<= 700` lines per `.rs` file, `<= 60` code lines per function, `<= 5` parameters, cognitive complexity `<= 15`.
- **Production safety:** No `unwrap`, `expect`, or `panic` on production data paths; permissive dependencies only (`cargo deny check`).
- **`unsafe` discipline:** Workspace-wide `unsafe_code = "deny"`.
- **Self-verification & determinism:** Every simulated read passes the mandatory CIGAR/sequence/`NM:i` invariant verifier before emission. Use fixed seeds (`ChaCha8Rng`), deterministic stream-per-task derivation, and sorted reductions so `--threads 1` and `--threads 16` emit byte-identical outputs.

## Pull Requests & Commit Discipline

1. Keep PRs focused, with clear commit messages and a clean `./scripts/check.sh full` pass.
2. Back empirical performance, realism, or calibration claims with a pre-registered gate in [`experiments/HYPOTHESES.md`](experiments/HYPOTHESES.md) and a committed summary under `results/<id>.md` (exact command, git SHA, seed, and pass/fail verdict).
3. Update `docs/` whenever you add or change CLI flags, presets, or output schemas.

## Community & Licensing

- All participants must follow the [`CODE_OF_CONDUCT.md`](CODE_OF_CONDUCT.md).
- Report security issues privately as described in [`SECURITY.md`](SECURITY.md).
- By contributing, you agree that your contributions are licensed under the **[MIT License](LICENSE)**.
