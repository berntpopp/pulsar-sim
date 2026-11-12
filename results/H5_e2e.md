# H5 — End-to-end platform coverage (pulsar-sim → PULSAR → score)

- **Command:** `scripts/e2e_pulsar.sh ../PULSAR/target/release/pulsar 20000` (minimap2 2.31 baseline: `-ax splice -uf -k14` dRNA, `-ax splice` cDNA)
- **pulsar-sim:** `c592348` (long-read-aware scorer `f109674`, fitted platform models) · **PULSAR:** `0.17.0` (`5707f5d`) · seed 42 · 20,000 molecules per run · synthetic genome
- **Raw:** `results/raw/H5_e2e.json` (gitignored)

| Run | Aligner | mapping F1 | base CIGAR acc. | per-read junction recall / precision | junction-set F1 0 bp | CIGAR indel recall |
|---|---|---|---|---|---|---|
| `sr` PE dUTP | PULSAR | 0.9991 | 0.9976 | 0.996 / 0.999 | 1.000 | 0.949 |
| `sr` PE unstranded | PULSAR | 0.9992 | 0.9975 | 0.996 / 0.999 | 1.000 | 0.948 |
| `sr` SE | PULSAR | 0.9989 | 0.9969 | 0.995 / 0.998 | 1.000 | 0.950 |
| `sr` 2x250 PE | PULSAR | **error** (`ReadTooLong { len: 250, max: 192 }`) | | | | |
| `ont-drna` | PULSAR | 0.915 | 0.816 | 0.677 / 0.835 | 0.284 | 0.685 |
| `ont-drna` | minimap2 | 0.978 | 0.891 | 0.753 / 0.804 | 0.154 | 0.818 |
| `ont-cdna` | PULSAR | 0.960 | 0.880 | 0.779 / 0.873 | 0.408 | 0.731 |
| `ont-cdna` | minimap2 | 0.981 | 0.903 | 0.800 / 0.847 | 0.216 | 0.807 |
| `hifi` | PULSAR | 0.9999 | 0.9694 | 0.856 / 0.843 | 1.000 | 0.981 |

**Gate verdict: FAIL** — 6/7 runs complete with `mapping_f1 >= 0.95` except `ont-drna` (0.915) and the 2x250 run (PULSAR error).

- **2x250 is a PULSAR defect:** the FASTQ reader packs reads into `PackedRead2Bit` (≤ 192 bp) at `PULSAR/crates/pulsar-io/src/fastq.rs:417` before the documented 193–250 bp tiling path is reached. pulsar-sim simulates 2x250 correctly (LogNormal inserts, adapter read-through).
- **ONT long reads (fitted SG-NEx error spectra, ~15% divergence):** PULSAR trails minimap2 on mapping (dRNA 0.915 vs 0.978), per-read junction recall (0.68 vs 0.75) and indel recall (0.69 vs 0.82); its per-read junction precision is slightly higher. Junction-set F1 is not informative for noisy long reads (minimap2 scores lower than PULSAR) and is reported only for completeness.
- Earlier ONT numbers in this file (mapping F1 0.78–0.88) came from a scorer bug (5 bp start tolerance, union junction sets) fixed in `f109674`.

## Re-run with fixed PULSAR (`integration/h5-h7` = `fix/long-short-reads` f5ab8a7 + `fix/variant-created-junctions` 8302536; 2026-11-12)

Command: `scripts/e2e_pulsar.sh <pulsar-integration> 20000` on slurm-hpc, run from pulsar-sim `47dbddb` with the RNA002 row added (seed 42). Raw output: `results/raw/H5_e2e_fixed.json`.

| Run | mapping F1 | junction F1 (0 bp) | junction F1 (10 bp) | per-read junction recall (0 bp) |
|---|---:|---:|---:|---:|
| SR PE reverse-stranded | 0.9991 | 1.000 | 1.000 | 0.996 |
| SR PE unstranded | 0.9992 | 1.000 | 1.000 | 0.996 |
| SR SE | 0.9989 | 1.000 | 1.000 | 0.995 |
| **SR 2x250** (was a `ReadTooLong` error) | **0.9810** | 0.496 | 0.978 | 0.919 |
| ONT dRNA RNA004 (simulator default since `261574b`) | 0.9987 | 0.838 | 0.868 | 0.880 |
| ONT dRNA RNA002 | 0.9153 | 0.284 | — | 0.677 |
| ONT cDNA | 0.9603 | 0.408 | 0.408 | 0.779 |
| HiFi (Kinnex) | 0.9984 | 0.912 | 0.912 | 0.863 |

**Gate verdict: PASS on 7 of 8 runs.** The 2x250 failure is fixed. ONT dRNA with RNA002 chemistry still fails (0.915 < 0.95), unchanged from before, so PULSAR's weakness on the high-error RNA002 chemistry remains.

The ONT dRNA row was not comparable to the original H5 run: that run simulated RNA002, which was then the default. The table now shows both chemistries.

2x250 note: junction F1 at 0 bp is 0.50, but 0.98 at 10 bp. The tiled long-short-read path often places junctions a few bases from the truth, and the two mates are aligned separately with no mate rescue. This is the next PULSAR item for 2x250.

### Re-run with the merged PULSAR build (`integration/h5-h7` db52302 = above + `fix/pseudoexon-junction-recall` 60ce3e9 + `fix/ont-cdna` 16d49f9)

Raw output: `results/raw/H5_e2e_merged.json`. Seed 42, 20k reads per run.

| Run | mapping F1 | junction F1 (0 bp) | per-read junction recall / precision |
|---|---:|---:|---|
| SR PE reverse | 0.9991 | 1.000 | 0.996 / 0.999 |
| SR PE unstranded | 0.9992 | 1.000 | 0.996 / 0.999 |
| SR SE | 0.9989 | 1.000 | 0.995 / 0.998 |
| SR 2x250 | **0.9869** (was 0.9810) | 0.620 (was 0.496) | 0.939 / 0.988 |
| ONT dRNA RNA004 | 0.9987 | 0.849 | 0.880 / 0.875 |
| ONT dRNA RNA002 | 0.9164 | 0.277 | 0.678 / 0.837 |
| ONT cDNA | 0.9605 | 0.390 | 0.779 / 0.874 |
| HiFi | 0.9986 | 0.912 | 0.863 / 0.827 |

**Gate verdict: 7 of 8 runs pass; RNA002 dRNA still fails (0.916).**

On this small synthetic genome the cDNA and HiFi scores barely move. The ONT cDNA fix matters on the whole genome: in H10, mapping F1 went from 0.860 to 0.914 against minimap2's 0.931.

Still open:
- **RNA002:** high-error (~10%) direct RNA needs shorter-k seeding, as noted in the `fix/ont-cdna` report.
- **2x250 junction placement:** exact-coordinate junction F1 is still well below the 10 bp-tolerance figure.

### Re-run with `fix/high-error-seeding` (a902fb8, fast-forwarded onto `integration/h5-h7`)

The change adds a dense k=15 closed-syncmer seed table over annotated exons (Edgar 2021), used only for noisy long reads. It also fixes two long-read chain-scoring bugs: per-locus seed thinning, and intron jumps getting credit for overlapping seeds. Numbers are from the branch agent's runs of `scripts/e2e_pulsar.sh <build> 20000` (seed 42); the raw files are on slurm-hpc under `pulsar-seed/`.

| Run | before | after |
|---|---:|---:|
| ONT dRNA RNA002 | 0.916 | **0.977** |
| ONT cDNA | 0.961 | 0.990 |
| ONT dRNA RNA004 | 0.9987 | 0.9991 |
| HiFi | 0.9986 | 0.9981 |
| short-read rows | — | byte-identical BAM records |

**Gate verdict: PASS (8/8 runs, mapping F1 >= 0.95).**

Whole-genome check, 200k reads each. Values are mapping F1 / per-read junction recall / per-read junction precision:

| Read set | PULSAR | minimap2 |
|---|---|---|
| ONT cDNA | 0.944 / 0.860 / 0.942 | 0.931 / 0.917 / 0.986 |
| RNA002 dRNA | 0.915 / 0.789 / 0.911 | 0.910 / 0.901 / 0.983 |

PULSAR now leads minimap2 on mapping F1 for both, but still trails it on exact junction placement for noisy reads.
