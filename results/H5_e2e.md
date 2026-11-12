# H5 — End-to-end platform coverage (pulsar-sim → PULSAR → score)

- **Command:** `scripts/e2e_pulsar.sh ../PULSAR/target/release/pulsar 20000`
- **pulsar-sim git SHA:** `c1f8e939` (branch `v0.2-maturity`) · **PULSAR:** `0.17.0` (`5707f5d`) · **seed:** 42 · 20,000 molecules per run · synthetic 34 kb genome
- **Raw:** `results/raw/H5_e2e.json` (gitignored)

| Run | mapping F1 | base CIGAR acc. | junction F1 0 bp | junction F1 ±10 bp | CIGAR indel recall | switch error |
|---|---|---|---|---|---|---|
| `sr` PE dUTP (reverse) | 0.9992 | 0.9989 | 0.9394 | 0.9394 | 0.9571 | 0.0049 |
| `sr` PE unstranded | 0.9994 | 0.9990 | 0.8732 | 0.8732 | 0.9599 | 0.0046 |
| `sr` SE | 0.9994 | 0.9989 | 0.9841 | 0.9841 | 0.9614 | 0.0027 |
| `sr` 2x250 PE | **error** | — | — | — | — | — |
| `ont-drna` | 0.9820 | 0.9839 | 0.8493 | 0.8800 | 0.9351 | 0.0119 |
| `ont-cdna` | 0.9754 | 0.9884 | 0.8611 | 0.8919 | 0.9450 | 0.0165 |
| `hifi` | 0.9821 | 0.9943 | 0.8986 | 0.9143 | 0.9863 | 0.0008 |

**Gate verdict: FAIL** (6/7 runs pass `mapping_f1 >= 0.95`; the 2x250 run fails).

- **2x250 failure is a PULSAR defect:** `pulsar align --pair` rejects 250 bp reads with `ReadTooLong { len: 250, max: 192 }`. The FASTQ reader packs reads into `PackedRead2Bit` (≤ 192 bp) at `PULSAR/crates/pulsar-io/src/fastq.rs:417` before the documented 193–250 bp tiling path (`realign.rs::split_into_packed_tiles`) is reached.
- All true junctions (31/31) are recovered in both stranded and unstranded PE runs; the junction-F1 gap comes from 4 vs 9 single-read false junctions. Junction F1 needs a minimum-support threshold and a realistically sized genome before it can be gated.
