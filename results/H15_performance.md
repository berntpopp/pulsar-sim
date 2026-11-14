# H15 — pulsar-sim performance: same bytes, less wall time

- **Code:** base = `v0.2-maturity` `177381a`; perf = `perf/sim-hotspots` `bf8521e` (perf commits `54a548f`, `d5fd969`, `4aba51b`, `0cedd48`, merge of `177381a` in `685e06c`, check-green fixes in `bf8521e`). Both built `cargo build --release --locked -p sim-cli` (default release profile) on bih-hpc.
- **What changed (perf):** streaming FASTA/GTF/VCF parsing with per-line parallel parse and parallel BGZF inflate; input SHA-256 hashed in background threads; FASTQ/BAM encoding on a writer thread overlapped with molecule generation; reference copy written concurrently with read streaming; truth tables written in parallel; short reads build only the fragment window of the haplotype trace (`LazyTrace`); CIGAR intron/deletion gaps pushed as runs.
- **Seed:** 42 for all whole-genome runs, 7 for the local synthetic gate.
- **Inputs (bih-hpc):** GRCh38 no-alt analysis set (`GRCh38.fa`), GENCODE v46 GTF (plain, 1.6 GB), GIAB HG002 v4.2.1 phased VCF (`.vcf.gz`) from `~/work/PULSAR/data/raw/h9_large` (read only). Outputs under `$SCR/simperf/h15` (`SCR=/data/cephfs-1/scratch/groups/scholl/users/poppb_c`), deleted after hashing.

## Gates (set 2026-11-14 after the implementing agent's exploratory profiling, before the runs below)

1. **Byte-identical output:** sha256 of every output file equal between base and perf for every run, at `--threads 1` and `--threads 8` (and 16 in the timing runs).
2. **Speed:** 10M-pair 2x150 `sr` whole-genome run, median wall time of perf <= 0.8x base at 16 threads.
3. **Memory:** perf peak RSS <= 1.25x base on every timing configuration.

**Verdict: all three PASS.** Gate 1: 26/26 base-vs-perf comparisons identical (12 local, 10 whole-genome gate, 4 whole-genome timing). Gate 2: 0.43x (2.33x speedup). Gate 3: 0.71-0.78x (perf uses less memory).

## Gate 1 — byte-identical outputs

Each run used the same `--out-dir` for base and perf (the config TOML and provenance JSON embed it), then `find . -type f | sort | xargs sha256sum`.

| Run | Inputs | Threads | Files | Result |
|---|---|---|---|---|
| `simulate` sr PE, events (fusion GENE1-GENE5, poison exon GENE3, exon skip), `--aligner-gtf-hide-fraction 0.2`, 30k | synthetic genome | 1, 8 | 23 | identical |
| `simulate` sr SE `--single --gzip`, 30k | synthetic ref as external bgzip FASTA / gzip GTF / bgzip VCF | 1, 8 | 17 | identical |
| `simulate` sr PE, events, `--gzip --no-sam`, 30k | external synthetic | 1, 8 | 19 | identical |
| `simulate --mode ont-cdna`, 5k | external synthetic | 1, 8 | 17 | identical |
| `simulate --mode hifi`, events, `--gzip`, 5k | external synthetic | 1, 8 | 19 | identical |
| `cohort --samples 4 --cases 1`, depth 20k | external synthetic | 1, 8 | 70 | identical |
| `simulate` sr PE, EML4-ALK fusion + SCN1A 20N poison exon, `--aligner-gtf-hide-fraction 0.1 --gzip`, 200k | GRCh38 + GENCODE v46 + HG002 | 1, 8 | 23 | identical |
| `simulate` sr SE, 200k | GRCh38 | 1, 8 | 17 | identical |
| `simulate --mode hifi`, EML4-ALK + SCN1A 20N, `--gzip`, 20k | GRCh38 | 1, 8 | 19 | identical |
| `simulate --mode ont-cdna --gzip --no-sam`, 20k | GRCh38 | 1, 8 | 16 | identical |
| `cohort --samples 4 --cases 1 --gzip --no-sam`, depth 200k | GRCh38 | 1, 8 | 66 | identical |
| timing runs rep 1 (sr10m, hifi below) | GRCh38 | 8, 16 | 17 / 16 | identical |

Locally, perf `--threads 1` and `--threads 8` outputs are also identical apart from `truth.config.toml` / `truth.prov.json` (which record `threads`).

## Gates 2-3 — whole-genome timing

One SLURM job per (run, threads) on the `short` partition, 16 CPUs, base and perf interleaved on the same node, 3 reps, `/usr/bin/time -v`. Nodes: sr10m on Xeon Gold 6130 (hpc-cpu-45 for 8 threads, hpc-cpu-47 for 16), hifi on Xeon E5-2667 v4 (hpc-cpu-61, hpc-cpu-67). Compare base and perf only within one row pair, not across nodes.

**Load vs sample split:** each rep also ran the same command with `--reads 1000` ("fixed": input parse + plan + writing `reference.fa` / GTF / truth tables + hashing; the 1000 reads are negligible). Sample = median wall minus median fixed wall.

| Run | Threads | Code | Wall median (reps, s) | CPU (user+sys) median | Peak RSS (GiB, max) | Fixed wall | Sample wall |
|---|---|---|---|---|---|---|---|
| sr 10M pairs 2x150 | 8 | base | 11.49 min (686 / 716 / 690) | 66.9 min | 7.86 | 111 s | 579 s |
| | | perf | **4.44 min** (257 / 277 / 266) | 40.7 min | 5.59 | 49 s | 217 s |
| | | ratio | **2.59x faster** | 1.64x less | 0.71x | 2.25x | 2.66x |
| sr 10M pairs 2x150 | 16 | base | 9.13 min (548 / 538 / 559) | 79.3 min | 7.96 | 110 s | 438 s |
| | | perf | **3.91 min** (246 / 231 / 235) | 42.2 min | 5.81 | 46 s | 189 s |
| | | ratio | **2.33x faster** | 1.88x less | 0.73x | 2.39x | 2.32x |
| hifi 200k | 8 | base | 1.32 min (86 / 78 / 79) | 3.0 min | 7.89 | 60 s | 19 s |
| | | perf | **0.58 min** (33 / 35 / 35) | 3.2 min | 6.01 | 28 s | 7 s |
| | | ratio | **2.27x faster** | 0.93x (7% more) | 0.76x | 2.14x | 2.79x |
| hifi 200k | 16 | base | 1.24 min (76 / 74 / 74) | 3.7 min | 8.07 | 60 s | 14 s |
| | | perf | **0.50 min** (30 / 30 / 30) | 3.4 min | 6.27 | 26 s | 4 s |
| | | ratio | **2.49x faster** | 1.09x less | 0.78x | 2.35x | 3.31x |

- Fixed cost halves (~110 s to ~47 s for sr; 60 s to ~27 s for hifi) from streaming / parallel parsing, background hashing and the concurrent reference copy. Perf spends more CPU on the fixed part (parallel parse: ~140-160 s vs ~104 s user+sys for sr) but less wall time.
- Sample cost for 10M sr pairs falls 2.3-2.7x (lazy trace windows, CIGAR gap runs, writer thread overlapping generation).
- Peak RSS falls 22-29% (no whole-file text buffers for the 1.6 GB GTF / 3.1 GB FASTA).
- Base sr at 8 threads is slower than at 16 (11.5 vs 9.1 min) but they ran on different nodes; within each job the base/perf ratio is what counts.

## Exact commands

Local gate (workstation, `bin/base` = release build of `177381a`, `bin/perf` = release build of `bf8521e`; `in/` = the seed-7 synthetic genome written by `pulsar-sim simulate --reads 10 --seed 7`, bgzipped/gzipped):

```bash
scripts/cluster/h15_gate_local.sh <workdir>   # events: scripts/cluster/h15_events_syn.toml as <workdir>/ev.toml
```

bih-hpc (scripts staged in `$SCR/simperf/h15` as `common.sh`, `build.sbatch`, `gate_wg.sbatch`, `time.sbatch`, `events_wg.toml`, committed here as `scripts/cluster/h15_*`):

```bash
B=$(sbatch --parsable build.sbatch)                    # job 31181808
sbatch --dependency=afterok:$B gate_wg.sbatch          # job 31181809
for r in sr10m hifi; do for t in 8 16; do
  sbatch --dependency=afterok:$B time.sbatch $r $t     # jobs 31181810-31181813
done; done
# each timed run:
/usr/bin/time -v $R/bin/<base|perf> simulate --mode sr --reads 10000000 --read-len 150 \
  --fasta GRCh38.fa --gtf gencode.v46.gtf --vcf HG002_GRCh38_v4.2.1_phased.vcf.gz \
  --gzip --no-sam --threads <8|16> --seed 42 --out-dir $R/out/<job>/run
# hifi: --mode hifi --reads 200000 (same flags); fixed-cost run: same with --reads 1000
```

Raw `/usr/bin/time` files, stderr and sha256 lists: `$SCR/simperf/h15/runs/`, job logs `$SCR/simperf/h15/logs/`.

## Notes

- The merge of `v0.2-maturity` needed one behavioural reconciliation: fusion molecules (virtual contig, full trace) still go through `sequence_molecule`, while ordinary short reads use the lazy trace window; both share `sequence_short` through a small `TraceView` trait. The byte-identical gate covers both paths (fusion events in sr and hifi runs).
- Not measured: ONT dRNA, cohort timing at whole-genome depth (cohort only in the gate), runs with `.gtf.gz` input on GRCh38.
