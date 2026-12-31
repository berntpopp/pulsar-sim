# AGENTS.md — `pulsar-sim`

Clean-room deterministic diploid RNA-seq simulator and ground-truth alignment/splicing/phasing evaluator in Rust (`MIT`). Read [`docs/RESEARCH.md`](docs/RESEARCH.md) first for the literature synthesis and capability matrix.

## Hard Rules
1. **Complete Independence & Clean Room.** Implement strictly from published mathematical specifications and [`docs/RESEARCH.md`](docs/RESEARCH.md). Share zero code, coordinate helpers, or assumptions with `pulsar` or any aligner under test. Never copy, port, or translate GPL/LGPL source code (`BEERS2`, `CAMPAREE`, `RSEM`, `ASimulatoR`, `ART`, `splice_sim`, `NanoSim`, `PBSIM3`, `Badread`, `SQANTI-SIM`, `AsaruSim`).
2. **Data stays out of git.** Downloaded external datasets go into `data/` (gitignored) via `data_manifest.toml` (pinned URL, SHA-256, byte size, licence, DOI/citation). Commit only tiny deterministic fixtures (`< 200 KB`) under `fixtures/` with provenance comments.
3. **Every claim is measured.** Each hypothesis in [`experiments/HYPOTHESES.md`](experiments/HYPOTHESES.md) has a reproducible CLI invocation, raw JSON output in `results/raw/` (gitignored), and a committed summary in `results/<id>.md` (metrics, pass/fail gate verdict, exact command, git SHA, seed).
4. **Determinism.** Fixed seeds (`ChaCha8Rng`), deterministic stream-per-task `(sample_idx, transcript_idx, read_idx)` derivation, and sorted reductions before output serialization so `--threads 1` and `--threads 16` emit byte-identical outputs.
5. **Hardware & Safety Discipline.** `unsafe_code = "deny"` workspace-wide; every simulated read undergoes a mandatory internal CIGAR/sequence/NM invariant self-check before emission.
6. **Privacy, Secrets & Path Hygiene.** Never commit credentials, API keys, tokens, private keys, `.env` files, real patient identifiers/PHI, or clinical sequencing payloads. Never commit personal local paths (`/home/<user>/...`, `/Users/<user>/...`), institutional HPC/cluster paths (`/data/cephfs-*`, `/work/groups/...`, `/scratch/...`), internal cluster hostnames/nodes, or institutional usernames/emails — including inside binary/compressed test fixtures (reheader BAM/CRAM fixtures with `samtools reheader -P` before committing). Use generic placeholders (`$DATA_ROOT`, `$HOME`, `$WORK`, `$SLURM_HOST`) in docs and scripts.

## Stack & Budgets
- **Toolchain:** Rust **`1.99.1`** (`rust-toolchain.toml`), Edition `2024`, Cargo resolver `3`.
- **Crate DAG (dependencies point left only):**
  `sim-core` (pure, sync, zero filesystem I/O) ← `sim-io` (FASTA, GTF, VCF, FASTQ/FASTQ.gz, SAM/BAM, truth TSV/JSON writers, `.prov.json` + `.config.toml` sidecars) ← `sim-score` (truth-vs-alignment scoring) ← `sim-cli` (`pulsar-sim` binary).
- **Budgets (`clippy.toml` + `scripts/check.sh`):** Function `<= 60` code lines, `<= 5` params, cognitive complexity `<= 15`, file `<= 700` lines, zero `unwrap`/`expect`/`panic` on production data paths, permissive dependencies only (`cargo deny check`).
- **Verification commands:** `scripts/check.sh` (fast: `fmt`, `lint`, `loc`, `test` via `cargo nextest`) and `scripts/check.sh full` (+ `doctest`, `docs`, `shear`, `typos`, `deny`, `meta`).
