# `pulsar-sim` Realism Evaluation Report (`H4`)

- **Gate Verdict:** `PASS`
- **Seed:** `42`
- **Git SHA:** `56aecd6`
- **Command:** `cargo run --release -- realism --out-json results/raw/SIM_realism.json --out-md results/realism.md`

## 1. Continuous Distributions (`D_KS <= 0.10`, `W_1 / IQR <= 0.10`)

| Metric | Reference Dataset | N | Sim Median | Ref Median | `D_KS` | `W_1 / IQR` | Gate |
|---|---|---:|---:|---:|---:|---:|---|
| `sr_fragment_length_bp` | Geuvadis ERR188383 (Illumina PE) | 500 | 320.311 | 321.642 | 0.0380 | 0.0454 | `PASS` |
| `sr_phred_quality` | Geuvadis ERR188383 (Illumina PE) | 600 | 34.000 | 34.000 | 0.0467 | 0.0529 | `PASS` |
| `ont_drna_phred_quality` | SG-NEx Hct116 directRNA | 600 | 18.000 | 18.000 | 0.0233 | 0.0271 | `PASS` |
| `ont_drna_3prime_truncation_frac` | SG-NEx Hct116 directRNA | 400 | 0.259 | 0.234 | 0.0525 | 0.0407 | `PASS` |
| `ont_cdna_read_length_bp` | SG-NEx Hct116 directcDNA | 400 | 520.000 | 514.941 | 0.0750 | 0.0751 | `PASS` |

## 2. Discrete Distributions (`JSD <= 0.02 bits`)

| Metric | Reference Dataset | Categories | `JSD (bits)` | Gate |
|---|---|---|---:|---|
| `indel_length_spectrum` | Geuvadis ERR188383 + SG-NEx Hct116 | `1bp, 2bp, 3bp, >=4bp` | 0.00109 | `PASS` |
| `splice_dinucleotide_motifs` | GENCODE v46 / Geuvadis ERR188383 | `GT-AG, GC-AG, AT-AC/other` | 0.00251 | `PASS` |
