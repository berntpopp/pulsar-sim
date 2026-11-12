# H8 — CIGAR indel recall: scoring artefact vs real PULSAR misses

- **Verdict:** PARTIAL ARTEFACT. 55 % of PULSAR's indel "misses" were the same indel placed at an
  equivalent offset > 10 bp away inside a homopolymer/tandem repeat. The scorer now accepts such
  shifts (`cigar_indel_recall`, same name). PULSAR on CTRL_01 subsample: **0.719 -> 0.869**
  (minimap2 `-ax sr`: 0.822 -> 0.823). The rest is real: PULSAR loses long germline indels.
- **Data:** H7 cohort `CTRL_01` (GRCh38 + GENCODE v46, GIAB HG002 v4.2.1 genotype, 2x150 PE,
  seed 42), PULSAR 0.17.0 `--primary-only --low-mem`, no VCF. Subsample `samtools view -s 42.047`
  (QNAME hash, same pairs in both BAMs): 503,681 pairs, 17,382 truth CIGAR indels.
- **Code:** pulsar-sim `v0.2-maturity` at `296b96e` + this commit; analysis on bih-hpc.

## Method

`scripts/cluster/h8_indel_diag.py` re-implements the old scorer rule (same type, +-10 bp, read
matched by `(qname, flag & 0xC0)`; its recovered counts reproduce `pulsar-sim score` exactly:
12,497/17,382 = 0.7190 PULSAR, 14,286/17,382 = 0.8219 minimap2) and classifies every miss in
this order:

| class | rule |
|---|---|
| a unmapped / elsewhere | no primary candidate; or other chrom/strand/non-overlapping span |
| c repeat shift | candidate has a same-type indel with identical left- and right-normalised span (GRCh38) |
| d near junction | truth indel within 10 bp of an `N` boundary in truth or candidate |
| b soft-clip | indel's read offset lies in the candidate's soft clip |
| c equal/better score | candidate aligns through; affine score (+1/-4/-(6+len)) >= truth's |
| e missed | candidate aligns through with a worse score |

Germline = a HG002 indel in `truth_variants.vcf` within the normalised span (+-2 bp), else
sequencing error.

## Results — misses by class

| class | PULSAR | % | minimap2 | % |
|---|---:|---:|---:|---:|
| a unmapped | 220 | 4.5 | 16 | 0.5 |
| a mapped elsewhere | 166 | 3.4 | 351 | 11.3 |
| b soft-clipped | 101 | 2.1 | 756 | 24.4 |
| c repeat shift > 10 bp (**artefact**) | 2,695 | 55.2 | 4 | 0.1 |
| c equivalent-or-better score (mismatches/other) | 1,491 | 30.5 | 1,589 | 51.3 |
| d near junction | 73 | 1.5 | 307 | 9.9 |
| e genuinely missed | 139 | 2.8 | 73 | 2.4 |
| **total misses** | 4,885 | | 3,096 | |

## Recall by length and origin (old scorer; PULSAR "corrected" = + reference-based repeat shifts)

| stratum | n | PULSAR old | PULSAR corrected | minimap2 |
|---|---:|---:|---:|---:|
| 1 bp germline | 5,439 | 0.701 | 0.890 | 0.852 |
| 1 bp seq. error | 4,159 | 0.971 | 0.972 | 0.868 |
| 2–5 bp germline | 4,815 | 0.576 | 0.832 | 0.805 |
| 2–5 bp seq. error | 1,481 | 0.977 | 0.977 | 0.855 |
| 6–15 bp germline | 1,149 | 0.329 | 0.664 | 0.636 |
| > 15 bp germline | 339 | 0.139 | 0.277 | 0.504 |

(The simulator draws no sequencing-error indels > 5 bp.) 4,046 / 17,382 truth indels sit in a repeat
whose shift range exceeds 10 bp; truth and minimap2 both use the left-normalised placement, PULSAR
does not, hence the artefact.

## Scorer change

`crates/sim-score/src/lib.rs::same_indel_event`: a truth indel is recovered if the candidate has a
same-type indel within +-10 bp (unchanged) **or** a same-length indel shifted along the same
alignment diagonals (`delta ref pos == delta read offset`), i.e. the same event at another offset.
Reference-free (the truth dir carries no FASTA), so it is invariant for any repeat length; it
recovers 2,601 of the 2,695 reference-verified shifts (the remainder change length or diagonal
next to a mismatch). Unit test `tests::repeat_shifted_indel_counts_as_recovered`.

| `cigar_indel_recall` | old | new |
|---|---:|---:|
| PULSAR 0.17.0 | 0.7190 | **0.8686** |
| minimap2 2.x `-ax sr` | 0.8219 | 0.8229 |

The "equivalent-or-better score" class (~1.5k for both aligners) is left as a miss: those
alignments are a different event (mismatches, or a near-end indel dropped), mostly within a few bp of
a read end, and both aligners behave alike.

## Real PULSAR weakness

Long germline indels: > 15 bp recall 0.28 vs 0.50 for minimap2; 107 of the 1,488 >= 6 bp germline
indels sit on reads PULSAR leaves unmapped (minimap2: 0), and genuinely-missed indels (e) are 2x
minimap2's. PULSAR is better on short sequencing-error indels (0.97 vs 0.86–0.87) and soft-clips
far less.

## Commands (bih-hpc)

```bash
sbatch -p short -c 8 --mem 32G -t 2:00:00 scripts/cluster/h8_indel_diag.sh            # old scorer
SIM=<this commit>/target/release/pulsar-sim sbatch ... scripts/cluster/h8_indel_diag.sh  # new scorer
```

Raw JSON: `results/raw/H8_{diag,score}_{pulsar,mm2}[_fixed].json`; working dir
`/data/cephfs-1/scratch/groups/scholl/users/$USER/indel_diag/`.
