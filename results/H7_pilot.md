# H7 pilot — real-genome rare-disease cohort (6 samples, 4 cases, 2M fragments)

- **Setup:** slurm-hpc job `31090613`; pulsar-sim `9dc9421`; PULSAR `0.17.0` (`5707f5d`), `--primary-only --low-mem` index, aligned exactly as `pulsar-analyses` (no `--vcf`); `discover_deep_intronic.py` at `pulsar-analyses` `444a694`. Events from `scripts/cluster/pick_event_genes.py` (seed 42): pseudoexons in KLHL3, TLDC2, STARD3NL, CDH17; PTCs in FLOT1, RNF216, C7, SEC31B. Wall time 15 min (simulate 5 min, align ~50 s/sample, score 4 min).

## Findings

1. **Donor-gain pseudoexon junctions are invisible to PULSAR without a VCF.** CASE_02 (TLDC2, + strand): the junction into the pseudoexon (pre-existing cryptic acceptor, reference motif `GT-AG`, 16 truth reads) is called with 8 reads; the junction out of it (donor created by the causal SNV — reference motif `AT-AG`, `GT-AG` on the carrier haplotype, 22 truth reads) is **not called**. CASE_01 (KLHL3, − strand) shows the same pattern. `discover_deep_intronic.py` requires both pseudoexon junctions (>= 3 split reads), so it reports **0/4** pseudoexons and 0 calls. Donor-gain deep-intronic variants (e.g. TIMMDC1 c.596+2146A>G) are the canonical mechanism the 1,243-sample screen targets.
2. **Even the canonical side is under-counted** (8 of 16 truth split reads in CASE_02).
3. **Annotated junctions are fine:** CASE_02 recall 0.969 over 151k annotated junctions, split / non-split count Pearson(log1p) 0.961 / 0.965, all 10 injected splicing outliers on annotated junctions recovered (1M-fragment run, job `31089781`).
4. **Alignment (CTRL_01, 1M pairs):** mapping F1 0.984, exact junction F1 0.982, per-read junction recall 0.973, ASE Spearman 0.986, **CIGAR indel recall 0.744** on real HG002 indels.
5. CASE_03 / CASE_04 pseudoexons had no junction-spanning truth reads at 2M fragments (low expression); depth, not detection, limits them in the pilot.

## Simulator defects found and fixed on the way (would have invalidated the benchmark)

| Defect | Fix |
|---|---|
| `O(genes x transcripts)` planning (8:47 for 1M pairs) | `d101c2c` (1:01) |
| `[[sample_event]]` validated before `--samples/--cases` | `0162f3d` |
| one read inside an HG002 insertion aborted the cohort | `4c77e33` (deterministic redraw) |
| five `O(n x m)` scorer loops (> 43 min per sample) | `a14aa04` (24 s) |
| scorer required `truth.sam` | `af0216b` |
| pseudoexon junctions had non-canonical motifs (`GT-CT` / `AT-AG`) | `9dc9421` (donor-gain model, AG/GT on the carrier haplotype) |

Full-scale run: job `31090620` (24 samples x 10M fragments) — see `results/H7_cohort.md` when complete.
