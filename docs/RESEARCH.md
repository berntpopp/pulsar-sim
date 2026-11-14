# `pulsar-sim` — Literature & Capability Synthesis (`berntpopp/PULSAR#31`)

This document synthesizes the findings of four independent primary-source research audits (`R1` Short-Read Simulators, `R2` Long-Read Simulators, `R3` Biological Layers, `R4` Realism & Validation Methodology) and reconciles them against the initial hypothesis in [`berntpopp/PULSAR#31`](https://github.com/berntpopp/PULSAR/issues/31).

---

## 1. Verified Capability Matrix of Existing Simulators

Every entry below was audited against primary publications (DOI/PMID), public source repositories, and release tags as of 2026.

### 1.1 Short-Read & Splicing Simulators (`R1`)

| Tool | Primary Citation & DOI | Repo & Last Release | Licence | Spliced Ref-BAM (`N`) | Base CIGAR (`M/I/D/S`) | Diploid Phased (`HP`) + ASE/ASJ | Splicing Events (SE/A5/A3/RI/MXE/NAGNAG/Micro-exon) | RNA Editing (`ADAR`/`APOBEC`) | Cohort Outliers (`ΔΨ`/`Δθ`) |
|---|---|---|---|---|---|---|---|---|---|
| **BEERS2** | Brooks et al., *Brief Bioinform* 2024 (`10.1093/bib/bbae164`, PMID 38605641) | `itmat/BEERS2` (`v2.2.2`, 2024) | GPL-3.0 | Yes (SAM/BAM + CIGAR) | Yes (sub/indel via packet chain) | Diploid CAMPAREE input; no `HP` tag or ASJ truth | Transcriptome-dependent only | No | No |
| **CAMPAREE** |nf-camparee, *BMC Genomics* 2021 (`10.1186/s12864-021-07934-2`) | `itmat/CAMPAREE` (`v0.2.0`) | GPL-3.0 | Parental-genome BAM | Yes | Yes (parental fasta + ASE); no explicit `ASJ` ΔΨ | Annotated isoforms only | No | No |
| **Polyester** | Frazee et al., *Bioinformatics* 2015 (`10.1093/bioinformatics/btv272`) | `alyssafrazee/polyester` (Bioc `1.42.0`) | Artistic-2.0 | No (FASTA/FASTQ + header text) | Substitutions only (**no indels**) | Fold-change per transcript; no phased VCF | Via custom FASTA only | No | Fold-change groups only |
| **RSEM** (`rsem-simulate-reads`) | Li & Dewey, *BMC Bioinform* 2011 (`10.1186/1471-2105-12-323`) | `deweylab/RSEM` (`v1.3.3`, 2020) | GPL-3.0 | No (`tx_id` encoded in QNAME) | Generative HMM indels/subs; no truth BAM | Allele-specific tx table only | Annotated isoforms only | No | No |
| **ASimulatoR** | Manz et al., *Bioinformatics* 2021 (`10.1093/bioinformatics/btab142`) | `biomedbigdata/ASimulatoR` (`v0.99.5`) | GPL-3.0 | No (delegates to Polyester) | Substitutions only | No | ES, MES, A3SS, A5SS, IR, MXE (no NAGNAG/micro-exon cohort truth) | No | Event proportions only |
| **Flux Simulator** | Griebel et al., *NAR* 2012 (`10.1093/nar/gks666`) | `sammeth/flux` (`v1.2.1`, archived) | BSD / Custom | `.bed` molecule intervals only | Crosstalk error model; no CIGAR | No | Annotated GTF only | No | No |
| **Mason2** (`mason_simulator`) | Holtgrewe, FU Berlin TR-B-10-06 (2010) | `seqan/seqan` (`v2.1.1`) | BSD-3-Clause | Unspliced SAM/BAM (or transcript-space) | Yes (`M/I/D/S` + `NM`/`MD`) | `mason_variator` haplotypes; no spliced lift-over | No | No | No |
| **NEAT v4** | Allen et al., *JOSS* 2026 (`10.21105/joss.09056`) | `ncsa/NEAT` (`v4.3.0`, May 2026) | BSD-3-Clause | Unspliced Golden BAM + Golden VCF | Yes (empirical Phred + kontekst indel + 3' adapter readthrough) | Ploidy-aware Golden VCF | **No** (DNA / small-RNA only) | No | No |
| **ART** / **art_modern** | Huang et al., *Bioinform* 2012 (`10.1093/bioinformatics/btr708`); Hua et al., *bioRxiv* 2026 (`10.64898/2026.02.20.707060`) | `YuLab-SMU/art_modern` (`2026.03.11`) | GPL-3.0 | Transcript-space SAM/BAM + `.aln` | Yes (homopolymer + position Phred) | No | No | No | No |
| **splice_sim** | Popitsch et al., *Genome Biol* 2024 (`10.1186/s13059-024-03313-8`) | `popitsch/splice_sim` (`v0.9.5`, 2024) | GPL-3.0 | **Yes** (lifts `art_illumina` transcript SAM to genomic BAM with `N`) | Yes (via `art_illumina`) | SNV/indel injection; no long-read `HP` or `ASJ` | Isoform-abundance ratios (`IR`/spliced) | **Yes** (configurable nucleotide conversion, e.g. SLAM-seq T>C or A>G, without ADAR/APOBEC motif/Alu grammar) | Condition-level isoform fractions only |
| **scReadSim** | Yan et al., *Nat Commun* 2023 (`10.1038/s41467-023-43162-w`) | `JSB-UCLA/scReadSim` (`v1.4.1`, 2024) | MIT | BAM-driven UMI/barcode resampling | Via FG-bio / BAM | No | No | No | No |

### 1.2 Long-Read RNA Simulators (`R2`)

| Tool | Primary Citation & DOI | Repo & Last Release | Licence | Spliced Ref-BAM (`N`) | Base CIGAR (`M/I/D/S`) | ONT dRNA Specifics (3'→5' trunc, polyA, `U`, mods) | Homopolymer Contraction/Expansion | Diploid `HP` + `ASJ` |
|---|---|---|---|---|---|---|---|---|
| **NanoSim / Trans-NanoSim** | Hafezqorbani et al., *GigaScience* 2020 (`10.1093/gigascience/giaa061`) | `bcgsc/NanoSim` (`v3.2.2`, 2024) | GPL-3.0 | **No** (encodes `tx_id_pos_aligned/unaligned` in QNAME + `error_profile` TSV) | Error profile TSV only | KDE 3'→5' truncation, polyA length, `--uracil`, IR Markov chain | Empirical k-mer Weibull/Geometric | No |
| **PBSIM3** | Ono et al., *NAR Genom Bioinform* 2022 (`10.1093/nargab/lqac092`) | `yukiteruono/pbsim3` (`v3.0.5`, 2024) | GPL-2.0 | **No** (transcript-space MAF + `.sam`, no genomic `N` lift-over) | Transcript-space MAF | `--strategy trans` full-length transcript; no dRNA 3'→5' truncation | 4th-order Markov quality/error | Multi-FASTA only |
| **Badread** | Wick, *JOSS* 2019 (`10.21105/joss.01316`) | `rrwick/Badread` (`v0.4.1`, 2023) | GPL-3.0 | **No** (QNAME metadata only) | None | Chimera/glitch/adapter model; no RNA splicing or dRNA truncation | Empirical k-mer confusion table | No |
| **IsoSeqSim** |ier / PacBio utilities (`v0.2`, 2022) | `uhn-biotech/IsoSeqSim` (`v0.2`) | Apache-2.0 | Transcript-space TSV only | Uniform independent Bernoulli errors | 5'/3' completeness probabilities | No | Allele-specific count table |
| **SQANTI-SIM** | Mestre-Tomás et al., *Genome Biol* 2023 (`10.1186/s13059-023-03127-0`) | `ConesaLab/SQANTI-SIM` (`v0.2.1`, 2024) | GPL-3.0 | **No** (`sqanti_sim_index.tsv` isoform structural categories `FSM`/`ISM`/`NIC`/`NNC`; delegates read sim to NanoSim/PBSIM3) | Inherited from backend | Inherited from Trans-NanoSim | Inherited from backend | No |
| **TKSM** | Karaoglanoglu et al., *Bioinformatics* 2024 (`10.1093/bioinformatics/btae051`) | `vpc-ccg/tksm` (`v0.5.1`, 2024) | MIT | Molecule Description Format (`.mdf`) intervals; basecalling delegated to Badread | Via `.mdf` interval tags | Modular `Truncate`, `PolyA`, `PCR`, `Flip`, `Glitch` | Via Badread backend | No |
| **Squigulator** | Gamaarachchi et al., *Genome Res* 2024 (`10.1101/gr.278730.123`) | `hasindu2008/squigulator` (`v0.4.0`, 2024) | MIT | Signal-level (`POD5`/`BLOW5`) + `--sam` in input reference space | Pore k-mer dwell/amplitude Gaussian noise | `-x rna004-prom` (130 bps 3'→5' translocation) | Dwell-time variance on homopolymers | No |
| **seq2squiggle** | Beslic et al., *Bioinformatics* 2024 (`10.1093/bioinformatics/btae744`) | `ZKI-PH-ImageAnalysis/seq2squiggle` (`v0.4.0`, 2024) | MIT | Signal-level (`POD5`/`BLOW5`) | Transformer signal prediction | `rna004` pore support | Learned via feed-forward transformer | No |
| **YASIM** | Su et al., *Nat Commun* 2024 (`10.1038/s41467-024-48117-3`) | `WanluLiuLab/yasim` (`v3.1.1`, 2024) | MIT-0 | **No** (generates AS GTF + depth tables; delegates read sim to ART/PBSIM/Badread) | Inherited from backend | Inherited from backend | Inherited from backend | No |
| **AsaruSim** | Hamraoui et al., *Bioinformatics* 2025 (`10.1093/bioinformatics/btaf087`) | `GenomiqueENS/AsaruSim` (`v1.0.2`, 2025) | GPL-3.0 | No (single-cell long-read UMI/barcode wrapper over Badread) | Inherited from Badread | Single-cell cDNA | Inherited from Badread | No |

---

## 2. Reconciliations & Updates to Issue `berntpopp/PULSAR#31`

Our independent multi-agent audit confirmed the core thesis of `#31` while identifying four specific factual refinements:

1. **Addition of `splice_sim` (Popitsch et al., *Genome Biology* 2024, `10.1186/s13059-024-03313-8`), `NEAT v4` (Allen et al., *JOSS* May 2026, `10.21105/joss.09056`), `YASIM` (Su et al., *Nat Commun* 2024, `10.1038/s41467-024-48117-3`), and `AsaruSim` (Hamraoui et al., *Bioinformatics* 2025, `10.1093/bioinformatics/btaf087`):**
   - `#31` stated that no published simulator supports nucleotide editing alongside spliced alignment truth. `R1` found `splice_sim` (2024, GPL-3.0), which wraps `art_illumina` to produce reference-coordinate spliced BAMs and injects configurable nucleotide conversions (primarily for SLAM-seq metabolic T>C labeling, also usable for A>G conversions).
   - However, `splice_sim` is GPL-3.0, short-read only (wrapping `art_illumina`), models conversions without ADAR (`5'-UAG-3'` + `Alu` clustering) or APOBEC (`5'-UCA-3'`) sequence-context grammar, and does not emit long reads, phased `HP` tags, allele-specific junction (`ASJ`) shifts, NAGNAG/micro-exon truth tables, or FRASER-style cohort outliers.
2. **No Long-Read Simulator Emits Reference-Coordinate Spliced Truth BAMs (`N` + Base-Level `M/I/D/S` + `HP`):**
   - `R2` confirmed across `NanoSim`/`Trans-NanoSim`, `PBSIM3`, `Badread`, `IsoSeqSim`, `SQANTI-SIM`, `TKSM`, `YASIM`, and `AsaruSim` that **zero** existing long-read RNA simulators output a reference-coordinate BAM with `N` intron operations composed with haplotype-induced indels (`I`/`D`) and sequencing-error CIGAR operations. Existing pipelines (`LRGASP`, `SQANTI-SIM`) either encode transcript IDs in QNAMEs or require running `minimap2` on simulated reads to create a circular "pseudo-truth" BAM.
3. ***TIMMDC1* Deep-Intronic Variant Coordinate Documentation (`R3`):**
   - `#31` cites `TIMMDC1 c.597-1340A>G (chr3:119515865 A>G, ClinVar VCV000429020)`. Primary-source review of Kremer et al. 2017 (*Nat Commun* `10.1038/ncomms15824`) and ClinVar/OMIM shows that the Kremer et al. *TIMMDC1* intron 5 deep-intronic cryptic-donor gain is the same variant as `NM_016589.3:c.596+2146A>G` (exon 5 ends at chr3:119513719; both notations resolve to `chr3:119515865 A>G`). It sits inside an 80-bp cryptic exon (119515860-119515939) whose `AG`/`GT` motifs already exist on the reference, so it is an exon-strengthening variant, not a donor gain. `pulsar-sim` documents both literature notations and models general deep-intronic splice-gain variants (`+200..+5000 bp`) via configurable donor/acceptor PWM gain.
4. **Effect-Size Realism Gates Instead of Raw KS $p$-Values (`R4`):**
   - Published simulator evaluations (`Milhaven & Pfeifer 2022/2023 Heredity`, `Crowell et al. 2023 Genome Biology`) demonstrate that at $N = 10^5$ reads, the two-sample Kolmogorov-Smirnov critical value at $\alpha = 0.05$ is $D_{\text{crit}} \approx 1.36 \sqrt{2/N} \approx 0.0061$, which rejects even replicates from the same sequencing run. Following best statistical practice, `pulsar-sim` pre-registers **effect-size distance gates**:
     - Two-sample Kolmogorov-Smirnov statistic $D_{\text{KS}} = \sup_x |F_{\text{sim}}(x) - F_{\text{real}}(x)| \le 0.10$
     - IQR-normalized 1-Wasserstein (Earth Mover's) distance $\widetilde{W}_1 = \frac{\int_0^1 |F_{\text{sim}}^{-1}(u) - F_{\text{real}}^{-1}(u)|\,du}{\text{IQR}(Q_{\text{real}})} \le 0.10$
     - Jensen-Shannon divergence $\text{JSD}(P_{\text{sim}} \parallel Q_{\text{real}}) \le 0.02\text{ bits}$ (base-2) for discrete/categorical distributions (dinucleotide splice motifs, CIGAR operation fractions, strand orientation).

---

## 3. Empirical Biological Priors (`R3`)

All default distributions in `pulsar-sim` are grounded in published population and clinical transcriptomics studies:

1. **Diploid Allelic Expression (ASE) & Allele-Specific Splicing (ASJ):**
   - Reference-panel haplotypes (`GIAB HG002 v4.2.1` `10.1016/j.xgen.2022.100219` or synthetic phased SNVs/indels) construct maternal ($H_1$) and paternal ($H_2$) transcriptomes via monotonic coordinate-offset maps (generalizing `vcf2diploid` Rozowsky et al. 2011 `10.1038/msb.2011.54` and `CAMPAREE`).
   - Per-gene allelic ratio $\pi_g = \mu_1 / (\mu_1 + \mu_2)$ is drawn from a mixture of balanced expression ($\text{Beta}(50, 50)$, 85% of genes), moderate cis-eQTL skew ($\text{Beta}(8, 4)$ or $\text{Beta}(4, 8)$, 13% of genes), and monoallelic/imprinted expression ($\text{Beta}(0.5, 15)$, 2% of genes), with per-read counts drawn from a Beta-Binomial with intra-sample overdispersion $\rho \in [0.005, 0.012]$ (Castel et al. 2015 *Genome Biol* `10.1186/s13059-015-0762-6`; Mohammadi et al. 2017 *Genome Res* `10.1101/gr.216747.116`).
   - Cis-sQTL junctions shift haplotype inclusion by $\Delta\Psi = \Psi_{H_1} - \Psi_{H_2}$ with $|\Delta\Psi| \in [0.05, 0.20]$ for 80% of sQTLs and $|\Delta\Psi| \ge 0.20$ for 20% (GTEx Consortium 2020 *Science* `10.1126/science.aaz1776`; Glinos et al. 2022 *Nature* `10.1038/s41586-022-05035-y`).
2. **Strand-Aware RNA Editing (`ADAR` A-to-I & `APOBEC` C-to-U):**
   - **ADAR (`A-to-I`, sequenced as `A→G` on `+` strand and `T→C` on `-` strand):** 90% concentrated in `Alu`/dsRNA windows (`300 bp` clusters of 5–15 sites), depleted of `5'-G` (~9% weight) and enriched for `5'-U` (~52% weight, `5'-UAG-3'` favored; Eggington et al. 2011 *Nat Commun* `10.1038/ncomms1324`), with per-site editing level $\phi_e \sim \text{Beta}(0.3, 8.0)$ (median ~2–5%, tail to 95%; Tan et al. 2017 *Nature* `10.1038/nature24041`).
   - **APOBEC (`C-to-U`, sequenced as `C→T` on `+` strand and `G→A` on `-` strand):** Enriched in `5'-[A/U]CA-3'` (`5'-UCA-3'`) motifs at $\phi_e \sim \text{Beta}(0.4, 12.0)$ (Blanc et al. 2014 *JBC* `10.1074/jbc.M114.579417`).
   - Crucially, every edited site is emitted in `truth_editing.tsv` (`chrom, pos_0b, strand, enzyme, motif, phi, edited_reads, total_reads`) and **excluded** from `truth_variants.vcf` so variant/phasing evaluators penalize false SNP calls at RNA editing sites (`berntpopp/PULSAR#28`).
3. **Splicing Events & Adversarial Alignment Scenarios (`#22`–`#30`):**
   - Classical events (`SE`, `A5SS`, `A3SS`, `MXE`, `RI` intron retention), plus **NAGNAG tandem acceptors** ($\Delta = \pm 3\text{ bp}$, $\Psi \sim \text{Beta}(1.5, 1.5)$; Bradley et al. 2012 *PLoS Genet* `10.1371/journal.pgen.1002639`) and **ultra-short micro-exons** ($3\text{–}27\text{ bp}$, frame-preserving $3k$ enriched ~75%; Irimia et al. 2014 *Cell* `10.1016/j.cell.2014.11.035`).
   - **Cohort Outlier Injection (`FRASER 2.0` / `OUTRIDER` semantics):** Matches `FRASER::injectOutliers` (Mertes et al. 2021 *Nat Commun* 12:529 `10.1038/s41467-020-20573-7`, PMID 33483494; Scheller et al. 2023 *AJHG* 110:2056 `10.1016/j.ajhg.2023.10.014`, PMID 38006880 — splicing outliers on the Intron Jaccard Index): for primary junction $j$ in outlier sample $s$ with baseline $\mu_{j,s}$ and $|\Delta\Psi_{j,s}| \sim \text{Uniform}(0.20, 0.80)$, split counts are shifted zero-sum across competing junctions ($\Delta k_{j,s} = \text{round}(N_s \cdot \Delta\Psi_{j,s})$), alongside optional rare splice-disrupting (`\pm 1,2` GT-AG) or deep-intronic pseudoexon-activating variants + NMD attenuation ($\alpha_{\text{NMD}} \sim \text{Beta}(3, 7)$, mean ~0.30; Lindeboom et al. 2016 *Nat Genet* `10.1038/ng.3664`).

---

## 4. Design Decisions & What We Deliberately Don't Build

### 4.1 Core Architectural Decisions
1. **Strict Clean-Room Independence:** `pulsar-sim` is a separate repository (`MIT OR Apache-2.0`) with zero shared crates, coordinate helpers, or seed/chaining code from `PULSAR`.
2. **Exact Haplotype-to-Reference CIGAR Composition & Self-Verification:**
   - Every read is sampled from a haplotype transcript molecule $(H_h, t)$, converted through the transcript's genomic exon chain and haplotype VCF indels/SNVs into a true reference-coordinate `CIGAR` (`M/I/D/N/S`) and true `NM:i`.
   - Before writing any read, `sim-core` executes a **mandatory internal invariant check**:
     1. Reference span consumed by CIGAR equals `M + D + N`.
     2. Read length equals `M + I + S`.
     3. Replaying the recorded substitutions, indels, splice junctions, and soft-clips against `ref_seq` reproduces the exact emitted read sequence and `NM:i`. Any violation returns an error and aborts simulation.
3. **Stream-Per-Task Determinism (`ChaCha8Rng`):**
   - Each `(sample_idx, transcript_idx, read_idx)` derives a deterministic stream from the master `seed: u64`, guaranteeing byte-identical output between `--threads 1` and `--threads 16`.
4. **4-Crate One-Way Workspace DAG:**
   - `sim-core` (pure Rust, zero filesystem I/O: distributions, haplotype builder, isoform/event injector, editing injector, Illumina & ONT error/length/truncation/homopolymer models, CIGAR truth composer + invariant verifier)
   - `sim-io` (FASTA, GTF, VCF, FASTQ.gz, SAM/BAM, truth TSV/JSON writers, provenance sidecar)
   - `sim-score` (aligner-agnostic truth-vs-BAM/SAM/VCF/TSV scorer for read mapping, base-level CIGAR, junction discovery, variant/editing separation, MEC phasing switch error, ASE, ASJ, and cohort outlier AUPRC)
   - `sim-cli` (`pulsar-sim simulate` and `pulsar-sim score` binary)

### 4.2 What We Deliberately Do Not Build in `v0.1.0`
- **Raw Nanopore ionic current signal (`POD5`/`BLOW5`):** Basecaller benchmarking is already served by MIT-licensed `Squigulator` and `seq2squiggle`; `pulsar-sim` targets post-basecalling FASTQ + reference-coordinate truth BAM/VCF/TSV.
- **Single-cell droplet barcode / UMI coalescent trees:** Out of scope for bulk and cohort RNA-seq spliced alignment and aberrant-splicing benchmarks.
- **Circular RNAs (circRNA backsplicing):** Deferred. Gene fusions (all four Arriba classes, Uhrig 2021 *Genome Res* 31:448, PMID 33441414) are simulated since v0.2 on a virtual sense-strand contig and lifted to one verified record per partner, so every truth record stays collinear on its own chromosome (`results/H17_fusions.md`).

---

## 4.3 `v0.2` Landscape Update (2026) and Adopted Models

Additional tools and resources reviewed for `v0.2` (papers only for GPL tools; licences marked *verify* were not confirmed):

| Tool / resource | Citation | Licence | Idea adopted or planned |
|---|---|---|---|
| holodeck (fulcrumgenomics) | crates.io `holodeck` 0.3 | MIT | Throughput baseline (~170K pairs/s with golden BAM); `pulsar-sim v0.2` streams ~200K pairs/s with BGZF BAM + FASTQ.gz (16 threads) |
| Tresor | Sun & Cribbs, bioRxiv 2025 `10.1101/2025.03.15.643015` | verify | PCR as a tree; per-stage (synthesis/PCR/sequencing) error rates |
| InSilicoSeq 2.0 | Gourlé et al. 2019 `10.1093/bioinformatics/bty630` | MIT | Per-cycle quality KDE / Markov models |
| seqgendiff | Gerard 2020 `10.1186/s12859-020-3450-9` | GPL (paper only) | Binomial thinning of real counts for plasmode DE |
| SPsimSeq / compcodeR / ComBat-seq | Assefa 2020; Soneson 2014; Zhang 2020 `10.1093/nargab/lqaa078` | GPL (paper only) | Copula gene correlation; FC = 1.5 + Exp(1); NB batch shifts mean + dispersion |
| countsimQC / SimBench | Soneson & Robinson 2018 `10.1093/bioinformatics/btx631`; Cao 2021 `10.1038/s41467-021-27130-w` | oracle | Count-level realism (mean–dispersion, library size, zero fraction) |
| DeepChopper / Breakinator | Li 2026 `10.1038/s41467-026-68571-5`; bioRxiv 2025 `10.1101/2025.07.15.664946` | verify | dRNA internal-adapter chimeras; foldback artifacts |
| Longbow | Al'Khafaji 2024 `10.1038/s41587-023-01815-7` | BSD-3 (verify) | Kinnex/MAS-seq failure classes (skipped adapters, truncated arrays) |
| LongBench | bioRxiv 2025 `10.1101/2025.09.11.675724` | open data | Matched ONT dRNA/cDNA, Kinnex, Illumina + spike-ins for fitting/validation |
| saseR | Segers 2026 `10.1186/s13059-026-03973-8` | verify | Second outlier oracle next to FRASER 2.0 / OUTRIDER |

Model decisions taken in `v0.2` (sources above and §3):

- **Counts:** multinomial molecule draws per sample (`v0.1` used deterministic stratified quantiles, i.e. no Poisson noise); cohort counts follow `NB(mu, alpha(mu))` with `alpha(mu) = a0 + a1/mu` (DESeq2 parametric trend), library size and latent confounders (`h_i ~ N(0, I_q)`), DE fold change `1.5 + Exp(1)` with random sign.
- **Outliers are injected into reads, never only into truth tables:** OUTRIDER-style expression outliers (`|z|` sweep 2–6) and FRASER 2.0 Intron-Jaccard splicing outliers are realised as per-sample molecule weights before sampling; truth rows are written from what was simulated.
- **NMD and allelic imbalance:** PTC > 50–55 nt upstream of the last exon junction triggers NMD (Lindeboom 2016); remaining fraction `r` gives alt-allele fraction `r / (1 + r)`; poison exons `Psi_obs = Psi r / (Psi r + 1 - Psi)`. Implemented as `kind = "poison_exon"` (gene molecules scale by `1 - Psi (1 - r)`; preset SCN1A 20N, Tang et al. 2025 *JCI Insight* PMID 39946203).
- **Readthrough:** DoG coverage `c(d) = c_TES exp(-d/L)`, `L ~ LogNormal(ln 10 kb, 0.8)`; readthrough chimeras splice the upstream penultimate exon to downstream exon 2 at 1–5% of the upstream gene.
- **Libraries:** dUTP (`reverse`) / `forward` / `unstranded` strand protocols and single-end; ONT cDNA reads are unstranded, dRNA and HiFi FLNC sense.

Benchmark-design pitfalls we guard against (Gemini 4 brainstorm, cross-checked with the literature): generative-twin circularity (simulating exactly the NB/Beta-Binomial likelihood a caller fits — add heavy-tailed residuals), closed-world GTF (simulate unannotated isoforms the aligner's GTF lacks), literal CIGAR equivalence at NAGNAG/tandem repeats, uncoupled outlier layers (a cryptic donor should jointly produce FRASER, ASE and OUTRIDER signal), and scoring metrics that consume truth (removed from `sim-score` in `v0.2`: VCF self-scoring and truth-ranked outlier AUPRC).

## 5. Licence & Clean-Room Compliance Notes

- All GPL-2.0 / GPL-3.0 simulators (`RSEM`, `ART`, `art_modern`, `BEERS2`, `CAMPAREE`, `ASimulatoR`, `splice_sim`, `NanoSim`/`Trans-NanoSim`, `PBSIM3`, `Badread`, `SQANTI-SIM`, `AsaruSim`) were audited strictly via their published papers and mathematical equations. **Zero lines of GPL/LGPL source code were copied, ported, or translated.**
- All `pulsar-sim` code is original clean-room Rust under `MIT OR Apache-2.0`, enforced via `cargo deny check`.

### Gemini 4 Carbon brainstorm on long-read realism (2026-11-12, `agy` CLI)

`agy --sandbox --model "Gemini 4 Carbon (High)" -p "<H4 failure summary>"` was run from an empty directory with no tools; the answer came from the model's own knowledge. Its ranked suggestions, and what we did with each:

- **Read length and spliced fraction:** restrict to poly(A)+ biotypes, give about 80% of each gene's TPM to its MANE/canonical isoform, and down-weight `retained_intron` isoforms. Implemented as GENCODE isoform weights in the GTF parser; see H4 in `results/H4_realism.md`.
- **Kinnex short-insert cutoff** below about 400 bp, and an RNA004 3′-anchored truncation hazard of about 0.0004 per bp. Not done.
- **Per-read error spread:** Beta or logit-normal per-read error priors for ONT, and ZMW-pass-dependent error for HiFi; extra error at homopolymers of 4 nt or more and at DRACH motifs. Not done; the simulator already applies a per-read error scale.
- **Quality scores:** snap HiFi qualities to Revio's discrete Phred bins, and drive RNA004 qualities with an AR(1) process (ρ ≈ 0.7) plus 25 nt end drops. Not done.
- **Benchmark pitfalls it named:** dropping diploid HG002 variants, which hides paralog and HLA mismapping (our H5–H8 runs use the HG002 VCF); simulating mRNA only, without pre-mRNA, poly(A) or Kinnex concatemers (the simulator already models pre-mRNA, poly(A) and chimeras); and comparing indel junctions without normalising them (the H8 scorer is now shift-invariant).

## 6. Comparison with `tralala-sim` (2026-11-12)

`../tralala-sim` (same author, Rust, pre-release v0.1) simulates diploid tandem-repeat haplotypes from data-only locus packs and hands each haplotype to a read simulator through TOML command adapters (PBSIM3, ReSeq2, NanoSim) or a built-in `native_basic` one. It is a DNA/WGS tool; `pulsar-sim` is a transcriptome tool with its own clean-room error models. Compared design by design:

| Area | tralala-sim | pulsar-sim | Decision |
|---|---|---|---|
| Read models | external simulators via argv templates; a determinism class (`exact` / `sorted_exact` / `none`) is recorded per adapter | native Rust models fitted on public runs (H4/H4b) | keep native: external GPL simulators stay black-box oracles (clean room, one static binary, ~200K pairs/s) |
| Provenance fingerprint | covers config (key-order invariant) **and input/model file content** (G18) | config TOML hash and streamed output hashes, but inputs only by path | **adopted:** `truth.prov.json` now has `input_sha256` for FASTA, GTF, VCF and expression table |
| Determinism | `threads=1` vs `8` byte-identical, double-run identical | same (H2 test `multithreaded_simulation_is_bitwise_deterministic_h2`, cohort test) | already equivalent |
| Golden regressions | golden parity files (G1–G16) and blessed argv fixtures (`TRALALA_BLESS=1`) | statistical gates (H4–H10) but no byte-level golden for a small run | open: add one blessed golden hash for a tiny synthetic run so unintended model changes show up in `check.sh` |
| Truth formats | `truth.vcf` + catalogues for ExpansionHunter/TRGT/LongTR/straglr/strkit | truth BAM/SAM, VCF, junction/event/ASE/outlier/DE TSVs | equivalent in spirit; formats differ by domain |
| Packaging | static musl binary, container, CITATION.cff, bioconda draft, one ADR per dependency | none of these | open maturity item (release work, no model impact) |
| Repeat loci | Markov-chain repeat units conditioned on exact length | not modelled | idea: repeat expansions that act through RNA (DMPK 3' UTR CTG, C9orf72 intronic G4C2 retention, FGF14 GAA) could take tralala haplotypes as the template for transcription; deferred until PULSAR has a repeat-aware track |

## 7. GeneFoundry / PubTator3 literature sweep (2026-11-13)

Queried through the GeneFoundry MCP (`pubtator_search_literature`, `pubtator_get_publication_passages`; corpus snapshot 2026-11-12). New relative to §1–§4.3:

| Paper (recommended citation) | Relevance | Action |
|---|---|---|
| Kozlova A et al. TNRSim - a simulator of truncated oxford nanopore direct RNA long reads for isoform analysis. Front Bioinform. 2026. PMID:42871251. doi:10.3389/fbinf.2026.1694068. | dRNA read truncation is "a key feature" existing simulators miss; benchmarks isoform quantifiers (oarfish best) | pulsar-sim already models 3'-anchored dRNA truncation (`sample_drna_truncation_fraction`); H4c shows the remaining RNA004 length gap comes from the expression model (transcripts too short), not truncation. Use TNRSim's empirical read-length comparisons as an external check |
| Varabyou A et al. Effects of transcriptional noise on estimates of gene and transcript expression in RNA sequencing experiments. Genome Res. 2020. PMID:33361112. doi:10.1101/gr.266213.120. | Simulations without noisy transcripts (erroneous splicing, intronic/intergenic transcription) overstate quantifier and assembler accuracy | **Gap:** pulsar-sim has `pre_mrna_fraction` (default 0) but no low-level stochastic splicing noise. Planned: per-intron noise junctions at nearby GT-AG sites, recorded in truth, calibrated on the unannotated-junction fraction of the Geuvadis runs |
| Misceo D et al. A Homozygous Deep Intronic SNX14 Variant Activates Pseudo-Exon Inclusion in a Patient with SCAR20. Genes (Basel). 2026. PMID:42074495. doi:10.3390/genes17040378. | Real DROP (OUTRIDER + FRASER 2.0) diagnosis of a homozygous deep-intronic pseudoexon with reduced transcript levels | Candidate validated preset next to TIMMDC1 (homozygous: both haplotypes, joint expression + splicing outlier) |
| Brooks TG et al. BEERS2: RNA-Seq simulation through high fidelity in silico modeling. Brief Bioinform. 2024. PMID:38605641. doi:10.1093/bib/bbae164. | Already in §1 (GPL, paper only) | — |
| Mestre-Tomás J et al. SQANTI-SIM: a simulator of controlled transcript novelty for lrRNA-seq benchmark. Genome Biol. 2023. PMID:38082294. doi:10.1186/s13059-023-03127-0. | Already in §1 | — |
| Hafezqorani S et al. Trans-NanoSim characterizes and simulates nanopore RNA-sequencing data. Gigascience. 2020. PMID:32520350. doi:10.1093/gigascience/giaa061. | Already in §1 | — |
| Su Y et al. Comprehensive assessment of mRNA isoform detection methods for long-read sequencing data. Nat Commun. 2024. PMID:38730241. doi:10.1038/s41467-024-48117-3. | Benchmark design: simulated + sequins + real per platform | Same three-tier design as H4/H5/H7 |
| Xie S et al. NanoSimFormer: an end-to-end Transformer-based nanopore signal simulator with basecaller guidance. Bioinformatics. 2026. PMID:42302398. doi:10.1093/bioinformatics/btag402. | Signal-level (POD5) simulation | Out of scope (§4.2) |
| Calvo-Roitberg E et al. SPARK: in silico simulations for benchmarking nascent RNA sequencing experiments. bioRxiv. 2025. PMID:41279502. doi:10.1101/2025.11.06.687082. | Nascent RNA (PRO-/TT-seq) | Out of scope; DoG/readthrough model already covers downstream transcription |

Searches with no on-topic hits: aberrant-splicing outlier simulation benchmarks, ASE + NMD simulation, readthrough simulation. Simulating outliers into reads at the read level for FRASER/OUTRIDER-style tools stays uncommon in the literature, so this remains pulsar-sim's niche.
