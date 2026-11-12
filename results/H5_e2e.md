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
