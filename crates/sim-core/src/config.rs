//! Configuration, presets, error types, and deterministic seed derivation for `sim-core`.

use std::path::PathBuf;

use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use thiserror::Error;

use crate::events::{EventSpec, validate_specs};
use crate::libprep::LibPrep;
use crate::library::Strandedness;

/// Errors arising during configuration validation, simulation, or scoring.
#[derive(Debug, Error)]
pub enum SimError {
    /// I/O error reading or writing simulation files.
    #[error("I/O error at {path}: {source}")]
    Io {
        /// Path associated with the I/O failure.
        path: String,
        /// Underlying OS error.
        source: std::io::Error,
    },
    /// TOML or JSON serialization/deserialization error.
    #[error("config serialization error: {0}")]
    Serialization(String),
    /// Invalid configuration or input data.
    #[error("invalid simulation input: {0}")]
    InvalidInput(String),
    /// Internal CIGAR, coordinate, or sequence replay invariant violation.
    #[error("truth invariant violation on read {qname}: {detail}")]
    InvariantViolation {
        /// Read identifier that failed self-verification.
        qname: String,
        /// Detailed invariant failure message.
        detail: String,
    },
    /// A sampled read has no reference-anchored base (e.g. it lies wholly inside a haplotype
    /// insertion); the engine redraws such molecules instead of aborting.
    #[error("read {0} has no reference-mapped bases")]
    UnanchoredRead(String),
}

/// Supported sequencing read simulation modes.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "kebab-case")]
pub enum ReadMode {
    /// Illumina paired-end short reads (`2x150 bp` default).
    #[default]
    Sr,
    /// Oxford Nanopore cDNA long reads.
    OntCdna,
    /// Oxford Nanopore direct RNA (`dRNA004`) long reads.
    OntDrna,
    /// `PacBio` `HiFi` / Kinnex full-length long reads.
    Hifi,
}

impl ReadMode {
    /// Parse a CLI mode string (`sr`, `ont-cdna`, `ont-drna`, `hifi`).
    pub fn parse_str(raw: &str) -> Result<Self, SimError> {
        match raw.trim() {
            "sr" => Ok(Self::Sr),
            "ont-cdna" => Ok(Self::OntCdna),
            "ont-drna" => Ok(Self::OntDrna),
            "hifi" => Ok(Self::Hifi),
            other => Err(SimError::InvalidInput(format!(
                "unknown read_mode '{other}', expected sr|ont-cdna|ont-drna|hifi"
            ))),
        }
    }

    /// Canonical lowercase identifier.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Sr => "sr",
            Self::OntCdna => "ont-cdna",
            Self::OntDrna => "ont-drna",
            Self::Hifi => "hifi",
        }
    }

    /// SAM `@RG PL:` platform tag for this read mode.
    #[must_use]
    pub const fn sam_platform(self) -> &'static str {
        match self {
            Self::Sr => "ILLUMINA",
            Self::OntCdna | Self::OntDrna => "ONT",
            Self::Hifi => "PACBIO",
        }
    }
}

/// Oxford Nanopore direct-RNA chemistry selecting the `ont-drna` error and quality model.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "kebab-case")]
pub enum DrnaChemistry {
    /// `SQK-RNA002` (R9.4.1 pore), fitted on `SG-NEx`.
    Rna002,
    /// `SQK-RNA004` (`RNA` pore), fitted on ONT open data `UHRR_HG002_2026.06` (Dorado HAC). Other
    /// labs' basecaller setups differ from it by more than the simulator error (`H4b`).
    #[default]
    Rna004,
}

/// `PacBio` Revio quality binning regime (a run/software property, `H4b`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "kebab-case")]
pub enum HifiQualityBins {
    /// Bins up to `Q40` (2 of 3 public Kinnex Revio runs; default by leave-one-out).
    #[default]
    RevioQ40,
    /// Bins up to `Q50` (the HG002 Kinnex Revio run).
    RevioQ50,
}

impl HifiQualityBins {
    /// Parse `revio-q40` / `revio-q50`.
    pub fn parse_str(raw: &str) -> Result<Self, SimError> {
        match raw.trim() {
            "revio-q40" => Ok(Self::RevioQ40),
            "revio-q50" => Ok(Self::RevioQ50),
            other => Err(SimError::InvalidInput(format!(
                "unknown hifi_quality_bins '{other}', expected revio-q40|revio-q50"
            ))),
        }
    }
}

impl DrnaChemistry {
    /// Parse `rna002` / `rna004`.
    pub fn parse_str(raw: &str) -> Result<Self, SimError> {
        match raw.trim() {
            "rna002" => Ok(Self::Rna002),
            "rna004" => Ok(Self::Rna004),
            other => Err(SimError::InvalidInput(format!(
                "unknown drna_chemistry '{other}', expected rna002|rna004"
            ))),
        }
    }
}

impl DrnaChemistry {
    /// Per-aligned-base `[sub, ins, del]` event rates, deletion multiplier at homopolymer
    /// length `>= 6`, and supplementary/primary (internal-adapter chimera) rate, minimap2-aligned.
    const fn error_model(self) -> [f64; 5] {
        match self {
            // SG-NEx `K562_directRNA_replicate6.bam` (RNA002, chr22): deletion bases > mismatches
            // > insertions; p_del 2.75x at hp >= 6; 2.6% supplementary/primary.
            Self::Rna002 => [0.044, 0.019, 0.038, 2.75, 0.026],
            // ONT open data `HG002_RNA004_PolyA_1` (Dorado HAC, minimap2 `-ax splice -uf -k14`,
            // GRCh38, 25k fit-half reads): 0.72% sub (incl. ~0.05% HG002 germline), 0.31% ins,
            // 0.74% del events; p_del at hp 1..>=6 = 0.55/0.62/0.88/1.43/2.23/4.26% (linear LSQ
            // multiplier 5.7 on the hp-1 rate); 0.44% supplementary/primary.
            Self::Rna004 => [0.0067, 0.0031, 0.0055, 5.7, 0.0044],
        }
    }
}

/// Built-in adversarial scenario presets covering `#14` and `#22`–`#30`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum ScenarioPreset {
    /// Short-read `1..=5 bp` insertions and deletions near splice junctions (`#22`).
    ShortIndelGrid,
    /// Discordant / large-insert paired-end mates across multi-exon genes (`#23`).
    ShortDiscordantMates,
    /// Strict `NM:i` vs intron `N` semantics with SNVs + indels (`#24`).
    ShortNmSemantics,
    /// Long-read ultra-short micro-exons (`6..=27 bp`) flanked by nearby indels (`#25`).
    LongMicroexonIndel,
    /// Unannotated skipped cassette exon (`Psi = 0`) vs annotated reference (`#26`).
    LongCassetteSkip,
    /// Rare `NAGNAG` (`+-3 bp`) tandem acceptor usage (`#27`).
    LongNagnagRare,
    /// Strand-specific `ADAR` (`A->G`/`T->C`) and `APOBEC` (`C->T`/`G->A`) clusters (`#28`).
    AdarEditingStrand,
    /// Balanced (`Beta(50,50)`) vs skewed ASE null-FDR calibration (`#29`).
    AseFdrNull,
    /// Dense heterozygous SNV/indel hub for MEC haplotype phasing (`#30`).
    MecHubPhase,
    /// Multi-sample `FRASER 2.0`-style zero-sum splicing outlier cohort (`#14`).
    CohortOutlier,
    /// `SMN1`/`SMN2` paralog locus: 100%-identical Exons 1–6 / Introns 1–6, `c.840C>T` 85% E7 skip, CN `0..4`.
    Smn1Smn2,
}

impl ScenarioPreset {
    /// All 11 canonical adversarial presets.
    pub const ALL: [Self; 11] = [
        Self::ShortIndelGrid,
        Self::ShortDiscordantMates,
        Self::ShortNmSemantics,
        Self::LongMicroexonIndel,
        Self::LongCassetteSkip,
        Self::LongNagnagRare,
        Self::AdarEditingStrand,
        Self::AseFdrNull,
        Self::MecHubPhase,
        Self::CohortOutlier,
        Self::Smn1Smn2,
    ];

    /// Parse a preset name from CLI input.
    pub fn parse_str(raw: &str) -> Result<Self, SimError> {
        match raw.trim() {
            "short-indel-grid" => Ok(Self::ShortIndelGrid),
            "short-discordant-mates" => Ok(Self::ShortDiscordantMates),
            "short-nm-semantics" => Ok(Self::ShortNmSemantics),
            "long-microexon-indel" => Ok(Self::LongMicroexonIndel),
            "long-cassette-skip" => Ok(Self::LongCassetteSkip),
            "long-nagnag-rare" => Ok(Self::LongNagnagRare),
            "adar-editing-strand" => Ok(Self::AdarEditingStrand),
            "ase-fdr-null" => Ok(Self::AseFdrNull),
            "mec-hub-phase" => Ok(Self::MecHubPhase),
            "cohort-outlier" => Ok(Self::CohortOutlier),
            "smn1-smn2" | "smn1_smn2" => Ok(Self::Smn1Smn2),
            other => Err(SimError::InvalidInput(format!(
                "unknown scenario preset '{other}'"
            ))),
        }
    }

    /// Canonical kebab-case preset name.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::ShortIndelGrid => "short-indel-grid",
            Self::ShortDiscordantMates => "short-discordant-mates",
            Self::ShortNmSemantics => "short-nm-semantics",
            Self::LongMicroexonIndel => "long-microexon-indel",
            Self::LongCassetteSkip => "long-cassette-skip",
            Self::LongNagnagRare => "long-nagnag-rare",
            Self::AdarEditingStrand => "adar-editing-strand",
            Self::AseFdrNull => "ase-fdr-null",
            Self::MecHubPhase => "mec-hub-phase",
            Self::CohortOutlier => "cohort-outlier",
            Self::Smn1Smn2 => "smn1-smn2",
        }
    }
}

/// Complete deterministic configuration for a `pulsar-sim` run.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields, default)]
#[allow(clippy::struct_excessive_bools, reason = "flat serde TOML schema")]
pub struct SimConfig {
    /// Master deterministic PRNG seed.
    pub seed: u64,
    /// Number of worker threads for parallel molecule simulation.
    pub threads: usize,
    /// Sample identifier written to VCF and SAM headers.
    pub sample_id: String,
    /// Sequencing platform mode (`sr`, `ont-cdna`, `ont-drna`, `hifi`).
    pub read_mode: ReadMode,
    /// Optional built-in adversarial scenario preset.
    pub scenario: Option<ScenarioPreset>,
    /// Total number of RNA molecules (fragments or long reads) to simulate.
    pub read_count: usize,
    /// Read length in bases for short-read mode (`2 x read_len` when `paired`).
    pub read_len: usize,
    /// Paired-end (`true`) or single-end (`false`) short-read library.
    pub paired: bool,
    /// Library strand protocol (`reverse` = dUTP, `forward`, `unstranded`).
    pub strandedness: Strandedness,
    /// Mean cDNA fragment length for paired-end short reads.
    pub frag_len_mean: f64,
    /// Standard deviation of cDNA fragment length for paired-end short reads.
    pub frag_len_sd: f64,
    /// Optional path to a reference FASTA file.
    pub fasta_path: Option<PathBuf>,
    /// Optional path to a GTF annotation file.
    pub gtf_path: Option<PathBuf>,
    /// Optional path to a phased VCF file.
    pub vcf_path: Option<PathBuf>,
    /// Optional baseline abundance table (`gene_id`/`tx_id` + `TPM`; salmon `quant.sf`, RSEM).
    pub expression_tsv: Option<PathBuf>,
    /// Output directory where FASTQ and ground-truth files are written.
    pub out_dir: PathBuf,
    /// Write `R1.fq.gz`/`R2.fq.gz` (parallel BGZF) instead of plain `R1.fq`/`R2.fq`.
    pub fastq_gz: bool,
    /// Also write the uncompressed `truth.sam` next to `truth.bam`.
    pub write_sam: bool,
    /// Whether to generate a built-in synthetic multi-gene genome and GTF.
    pub synthetic_genome: bool,
    /// Number of heterozygous SNPs to synthesize when no VCF is supplied.
    pub synthetic_snp_count: usize,
    /// Number of heterozygous `1-5 bp` indels to synthesize when no VCF is supplied.
    pub synthetic_indel_count: usize,
    /// Base substitution sequencing error rate per nucleotide.
    pub sub_rate: f64,
    /// Base insertion sequencing error rate per nucleotide.
    pub ins_rate: f64,
    /// Base deletion sequencing error rate per nucleotide.
    pub del_rate: f64,
    /// Multiplier applied to indel error rates inside homopolymers (`>= 4 bp`).
    pub homopolymer_indel_multiplier: f64,
    /// Fraction of expressed transcripts exhibiting skewed allele-specific expression.
    pub ase_skew_fraction: f64,
    /// Number of cassette exon-skipping isoforms (`SE`) to inject.
    pub exon_skip_count: usize,
    /// Number of `NAGNAG` (`+-3 nt`) tandem acceptor isoforms to inject.
    pub nagnag_count: usize,
    /// Number of micro-exon (`6..=27 nt`) isoforms to inject.
    pub micro_exon_count: usize,
    /// Number of novel canonical (`A5SS`/`A3SS`/`MXE`) splice isoforms to inject.
    pub novel_canonical_count: usize,
    /// Number of variant-activated deep-intronic cryptic pseudoexon isoforms to inject.
    pub cryptic_pseudoexon_count: usize,
    /// Number of retained-intron (`RI`) isoforms to inject.
    pub intron_retention_count: usize,
    /// Per-base ADAR `A-to-I` (`A->G` on `+`, `T->C` on `-`) editing rate on RNA.
    pub adar_atoi_rate: f64,
    /// Per-base APOBEC `C-to-U` (`C->T` on `+`, `G->A` on `-`) editing rate on RNA.
    pub apobec_ctou_rate: f64,
    /// Emit `U` instead of `T` in FASTQ sequences for direct RNA (`ont-drna`) when enabled.
    pub uracil_alphabet: bool,
    /// Disable nonsense-mediated decay (`NMD`) degradation (e.g. cycloheximide mode).
    pub nmd_inhibition: bool,
    /// Number of genes regulated under parental imprinting / monoallelic expression.
    pub monoallelic_gene_count: usize,
    /// Number of non-toxic genes exhibiting case-vs-control differential expression.
    pub de_gene_count: usize,
    /// Fraction of molecules originating from unspliced nascent pre-mRNA (`CAMPAREE`/`BEERS2`).
    pub pre_mrna_fraction: f64,
    /// Fraction of chimeric molecules: cDNA ligation chimeras (`ont-cdna`/`sr`), internal-adapter
    /// read-through (`ont-drna`), or Kinnex/MAS-seq unsplit segments (`hifi`).
    pub chimera_rate: f64,
    /// Fraction of reads that are PCR duplicates of preceding fragments (`BEERS2`/`TKSM`).
    pub pcr_dup_rate: f64,
    /// Quadratic fragment/isoform GC survival curve strength around `GC = 0.50` (`Polyester`).
    pub gc_bias_strength: f64,
    /// Illumina `RTA3` (`NovaSeq`) 4-level quality binning (`Q2/Q12/Q23/Q37`) in `sr` mode.
    pub quality_binning: bool,
    /// 2-colour SBS chemistry (NovaSeq/NextSeq): adapter read-through ends in poly-G (no signal = G).
    pub two_colour_chemistry: bool,
    /// dUTP second-strand leakage: probability a `reverse`-stranded fragment reads sense.
    pub antisense_rate: f64,
    /// `ont-cdna` oligo-dT internal priming probability at A-rich transcript stretches.
    pub internal_priming_rate: f64,
    /// `hifi` Kinnex/MAS-seq truncated-array rate (segment loses its 3' end and poly(A)).
    pub kinnex_truncation_rate: f64,
    /// Splicing-noise scale (`splice_noise`): `1.0` = the platform rate fitted on real data, `0` = off.
    pub splice_noise: f64,
    /// `ont-drna` chemistry (`rna002` | `rna004`); selects error rates and the quality profile.
    pub drna_chemistry: DrnaChemistry,
    /// `hifi` Revio quality binning (`revio-q40` | `revio-q50`); selects the quality profile.
    pub hifi_quality_bins: HifiQualityBins,
    /// Spec-driven biological events (`[[event]]` tables), applied in order.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub event: Vec<EventSpec>,
    /// Write `aligner.gtf` without event isoforms and with this fraction of multi-exon isoforms hidden.
    pub aligner_gtf_hide_fraction: Option<f64>,
    /// Opt-in library-prep artefacts (`[libprep]`): start / GC bias, PCR families, UMIs.
    #[serde(skip_serializing_if = "LibPrep::is_off")]
    pub libprep: LibPrep,
    /// RNA degradation before poly(A) capture (`sr`): fragment-start density `exp(-k d)`, `d` kb from the 3' end.
    pub degradation_per_kb: Option<f64>,
    /// Couple LR per-base errors to `P(err | Q, HP)` and depress flanking quals on HP indels.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub qual_coupled_errors: bool,
}

impl Default for SimConfig {
    fn default() -> Self {
        Self {
            seed: 42,
            threads: 1,
            sample_id: String::from("SIM001"),
            read_mode: ReadMode::Sr,
            scenario: None,
            read_count: 200,
            read_len: 150,
            paired: true,
            strandedness: Strandedness::Reverse,
            frag_len_mean: 320.0,
            frag_len_sd: 35.0,
            fasta_path: None,
            gtf_path: None,
            vcf_path: None,
            expression_tsv: None,
            out_dir: PathBuf::from("sim_out"),
            fastq_gz: false,
            write_sam: true,
            synthetic_genome: true,
            synthetic_snp_count: 24,
            synthetic_indel_count: 8,
            // `sr` substitutions follow the emitted quality; indels fitted on ERR188383 (STAR):
            // 0 insertions and 10 deletions in 5.9e5 aligned bases.
            sub_rate: 0.002,
            ins_rate: 0.000_01,
            del_rate: 0.000_02,
            homopolymer_indel_multiplier: 3.0,
            ase_skew_fraction: 0.30,
            exon_skip_count: 2,
            nagnag_count: 2,
            micro_exon_count: 2,
            novel_canonical_count: 2,
            cryptic_pseudoexon_count: 2,
            intron_retention_count: 2,
            // Per exonic base; ~1e-4 matches thousands of detectable mRNA editing sites per
            // sample (REDIportal-scale), not the old 1.5% of all exonic bases.
            adar_atoi_rate: 2e-4,
            apobec_ctou_rate: 2e-5,
            uracil_alphabet: false,
            nmd_inhibition: false,
            monoallelic_gene_count: 1,
            de_gene_count: 2,
            pre_mrna_fraction: 0.0,
            chimera_rate: 0.0,
            pcr_dup_rate: 0.0,
            gc_bias_strength: 0.0,
            quality_binning: false,
            two_colour_chemistry: false,
            antisense_rate: 0.01,
            internal_priming_rate: 0.0,
            kinnex_truncation_rate: 0.0,
            splice_noise: 0.0,
            drna_chemistry: DrnaChemistry::Rna004,
            hifi_quality_bins: HifiQualityBins::RevioQ40,
            event: Vec::new(),
            aligner_gtf_hide_fraction: None,
            libprep: LibPrep::default(),
            degradation_per_kb: None,
            qual_coupled_errors: false,
        }
    }
}

impl SimConfig {
    /// Construct a preset configuration tailored to a specific `ReadMode`.
    #[must_use]
    pub fn for_mode(mode: ReadMode) -> Self {
        let mut cfg = Self {
            read_mode: mode,
            splice_noise: crate::splice_noise::DEFAULT_SPLICE_NOISE,
            ..Self::default()
        };
        cfg.strandedness = match mode {
            ReadMode::Sr => Strandedness::Reverse,
            ReadMode::OntCdna => Strandedness::Unstranded,
            ReadMode::OntDrna | ReadMode::Hifi => Strandedness::Forward,
        };
        // Nascent pre-mRNA share fitted on the H13 training runs' intronic read share (Geuvadis 3.1%, SG-NEx
        // cDNA 4.0%; `simbench_premrna_fit.sh`); RNA004 and HiFi fits were rejected on held-out runs.
        cfg.pre_mrna_fraction = match mode {
            ReadMode::Sr => 0.0472,
            ReadMode::OntCdna => 0.0654,
            ReadMode::OntDrna | ReadMode::Hifi => 0.0,
        };
        match mode {
            ReadMode::Sr => {}
            // SG-NEx `K562_directcDNA_replicate4.bam` (minimap2, chr22): per aligned base 3.6% sub,
            // 1.9% ins, 2.9% del events; p_del rises 3.9x from homopolymer length 1 to >= 6;
            // 15.9% supplementary/primary (chimeras); 1.7% excess A-rich 3' ends (internal priming).
            ReadMode::OntCdna => {
                cfg.sub_rate = 0.034;
                cfg.ins_rate = 0.016;
                cfg.del_rate = 0.023;
                cfg.homopolymer_indel_multiplier = 3.9;
                cfg.chimera_rate = 0.159;
                cfg.internal_priming_rate = 0.02;
            }
            ReadMode::OntDrna => cfg.set_drna_chemistry(DrnaChemistry::Rna004),
            // PacBio Kinnex full-length RNA Revio FLNC (minimap2 `splice:hq`, GRCh38): HG002 0.106%
            // mismatches of which ~0.06% are germline (`ponytail:` estimate, not VCF-masked).
            // Indels are the equal-weight mean of 3 independent Revio runs (HG002, SCRI heart, UHRR;
            // H4b leave-one-out beat the HG002-only fit): 0.066% ins, p_del at hp 1 = 0.0217%
            // (curve in `read_gen::HIFI_HP_DEL`); HG002 alone deletes ~1.6x more. The linear
            // multiplier (unused by the curve) stays 11.2; 2.1% supplementary/primary (HG002).
            ReadMode::Hifi => {
                cfg.sub_rate = 0.000_5;
                cfg.ins_rate = 0.000_66;
                cfg.del_rate = 0.000_217;
                cfg.homopolymer_indel_multiplier = 11.2;
                cfg.chimera_rate = 0.021;
            }
        }
        cfg
    }

    /// Select the `ont-drna` chemistry; in `ont-drna` mode also loads its fitted error rates.
    pub const fn set_drna_chemistry(&mut self, chem: DrnaChemistry) {
        self.drna_chemistry = chem;
        if matches!(self.read_mode, ReadMode::OntDrna) {
            let [sub, ins, del, hp, chimera] = chem.error_model();
            self.sub_rate = sub;
            self.ins_rate = ins;
            self.del_rate = del;
            self.homopolymer_indel_multiplier = hp;
            self.chimera_rate = chimera;
        }
    }

    /// Same biology and sample, re-targeted to `mode`'s platform error/length/strand defaults.
    #[must_use]
    pub fn with_platform(&self, mode: ReadMode) -> Self {
        let mut p = Self::for_mode(mode);
        p.set_drna_chemistry(self.drna_chemistry);
        // Library artifact rates: a user override on the base config wins, else the platform's.
        let base = Self::for_mode(self.read_mode);
        let pick = |mine: f64, base_default: f64, platform: f64| {
            if (mine - base_default).abs() < f64::EPSILON {
                platform
            } else {
                mine
            }
        };
        Self {
            read_mode: mode,
            strandedness: p.strandedness,
            sub_rate: p.sub_rate,
            ins_rate: p.ins_rate,
            del_rate: p.del_rate,
            homopolymer_indel_multiplier: p.homopolymer_indel_multiplier,
            chimera_rate: pick(self.chimera_rate, base.chimera_rate, p.chimera_rate),
            internal_priming_rate: pick(
                self.internal_priming_rate,
                base.internal_priming_rate,
                p.internal_priming_rate,
            ),
            ..self.clone()
        }
    }

    /// Construct a configuration for one of the 10 built-in adversarial presets.
    #[must_use]
    pub fn for_scenario(preset: ScenarioPreset) -> Self {
        let mut cfg = match preset {
            ScenarioPreset::LongMicroexonIndel
            | ScenarioPreset::LongCassetteSkip
            | ScenarioPreset::LongNagnagRare => Self::for_mode(ReadMode::OntDrna),
            _ => Self::for_mode(ReadMode::Sr),
        };
        // Adversarial presets are controlled cases: no background splicing noise or nascent RNA.
        cfg.splice_noise = 0.0;
        cfg.pre_mrna_fraction = 0.0;
        cfg.scenario = Some(preset);
        cfg.sample_id = format!("SIM_{}", preset.as_str().replace('-', "_"));
        apply_scenario_overrides(&mut cfg, preset);
        cfg
    }

    /// Parse and validate a `SimConfig` from a TOML string.
    pub fn from_toml_str(raw: &str) -> Result<Self, SimError> {
        let cfg: Self = toml::from_str(raw).map_err(|e| SimError::Serialization(e.to_string()))?;
        cfg.validate()?;
        Ok(cfg)
    }

    /// Serialize the configuration to a canonical model TOML string (independent of `threads` and `out_dir`).
    pub fn to_toml_string(&self) -> Result<String, SimError> {
        let mut canonical = self.clone();
        canonical.threads = 1;
        canonical.out_dir = PathBuf::from("sim_out");
        canonical.fastq_gz = false;
        canonical.write_sam = true;
        toml::to_string_pretty(&canonical).map_err(|e| SimError::Serialization(e.to_string()))
    }

    /// Compute the hex-encoded SHA-256 digest of the serialized TOML config.
    pub fn config_sha256(&self) -> Result<String, SimError> {
        let serialized = self.to_toml_string()?;
        let digest = Sha256::digest(serialized.as_bytes());
        Ok(hex_encode(&digest))
    }

    /// Apply learned empirical sequencing and fragment length parameters from `profile`.
    pub fn apply_profile(&mut self, profile: &crate::profile::EmpiricalProfile) {
        self.read_len = profile.read_len.max(30);
        self.frag_len_mean = profile.frag_len_mean;
        self.frag_len_sd = profile.frag_len_sd;
        self.sub_rate = profile.sub_rate.clamp(0.0, 1.0);
        self.ins_rate = profile.ins_rate.clamp(0.0, 1.0);
        self.del_rate = profile.del_rate.clamp(0.0, 1.0);
        self.homopolymer_indel_multiplier = profile.homopolymer_indel_multiplier.max(0.0);
        self.pre_mrna_fraction = profile.pre_mrna_fraction.clamp(0.0, 1.0);
        self.chimera_rate = profile.chimera_rate.clamp(0.0, 1.0);
        self.pcr_dup_rate = profile.pcr_dup_rate.clamp(0.0, 1.0);
        self.gc_bias_strength = profile.gc_bias_strength.max(0.0);
    }

    /// Validate numerical ranges in the configuration.
    pub fn validate(&self) -> Result<(), SimError> {
        if self.threads == 0 || self.read_count == 0 || self.read_len < 30 {
            return Err(SimError::InvalidInput(String::from(
                "threads and read_count must be >= 1, read_len >= 30",
            )));
        }
        let hide = self.aligner_gtf_hide_fraction.unwrap_or(0.0);
        for (name, rate) in [
            ("sub_rate", self.sub_rate),
            ("ins_rate", self.ins_rate),
            ("del_rate", self.del_rate),
            ("ase_skew_fraction", self.ase_skew_fraction),
            ("adar_atoi_rate", self.adar_atoi_rate),
            ("apobec_ctou_rate", self.apobec_ctou_rate),
            ("pre_mrna_fraction", self.pre_mrna_fraction),
            ("chimera_rate", self.chimera_rate),
            ("pcr_dup_rate", self.pcr_dup_rate),
            ("antisense_rate", self.antisense_rate),
            ("internal_priming_rate", self.internal_priming_rate),
            ("kinnex_truncation_rate", self.kinnex_truncation_rate),
            ("aligner_gtf_hide_fraction", hide),
        ] {
            if !(0.0..=1.0).contains(&rate) {
                return Err(SimError::InvalidInput(format!(
                    "{name} must be in [0.0, 1.0], got {rate}"
                )));
            }
        }
        let k = self.degradation_per_kb.unwrap_or(0.0);
        if self.homopolymer_indel_multiplier < 0.0
            || self.gc_bias_strength < 0.0
            || !(k.is_finite() && k >= 0.0)
        {
            return Err(SimError::InvalidInput(String::from(
                "homopolymer_indel_multiplier, gc_bias_strength, degradation_per_kb must be >= 0.0",
            )));
        }
        self.libprep.validate(self)?;
        validate_specs(&self.event)
    }
}

fn apply_scenario_overrides(cfg: &mut SimConfig, preset: ScenarioPreset) {
    match preset {
        ScenarioPreset::ShortIndelGrid => {
            cfg.synthetic_indel_count = 16;
            cfg.ins_rate = 0.003;
            cfg.del_rate = 0.003;
        }
        ScenarioPreset::ShortDiscordantMates => {
            cfg.frag_len_mean = 520.0;
            cfg.frag_len_sd = 85.0;
        }
        ScenarioPreset::ShortNmSemantics => {
            cfg.synthetic_snp_count = 32;
            cfg.synthetic_indel_count = 12;
        }
        ScenarioPreset::LongMicroexonIndel => {
            cfg.micro_exon_count = 4;
            cfg.synthetic_indel_count = 14;
        }
        ScenarioPreset::LongCassetteSkip => cfg.exon_skip_count = 4,
        ScenarioPreset::LongNagnagRare => cfg.nagnag_count = 4,
        ScenarioPreset::AdarEditingStrand => {
            cfg.adar_atoi_rate = 0.045;
            cfg.apobec_ctou_rate = 0.015;
        }
        ScenarioPreset::AseFdrNull => cfg.ase_skew_fraction = 0.0,
        ScenarioPreset::MecHubPhase => {
            cfg.synthetic_snp_count = 48;
            cfg.synthetic_indel_count = 12;
        }
        // Cohort outliers are injected by `pulsar-sim cohort` (`CohortDesign`), not per sample.
        ScenarioPreset::CohortOutlier => {}
        ScenarioPreset::Smn1Smn2 => {
            cfg.synthetic_snp_count = 0;
            cfg.synthetic_indel_count = 0;
            cfg.adar_atoi_rate = 0.0;
            cfg.apobec_ctou_rate = 0.0;
            cfg.ase_skew_fraction = 0.0;
            cfg.monoallelic_gene_count = 0;
            cfg.de_gene_count = 0;
        }
    }
}

/// Format a byte slice as lowercase hexadecimal.
#[must_use]
pub fn hex_encode(bytes: &[u8]) -> String {
    const LUT: &[u8; 16] = b"0123456789abcdef";
    let mut out = String::with_capacity(bytes.len() * 2);
    for &b in bytes {
        out.push(char::from(LUT[usize::from(b >> 4)]));
        out.push(char::from(LUT[usize::from(b & 0x0F)]));
    }
    out
}

/// Derive a deterministic 32-byte `ChaCha8Rng` seed from `(master_seed, stage, sample_id, item_id)`.
#[must_use]
pub fn derive_rng_seed(master_seed: u64, stage: &str, sample_id: &str, item_id: u64) -> [u8; 32] {
    let mut hasher = Sha256::new();
    hasher.update(master_seed.to_le_bytes());
    hasher.update(stage.as_bytes());
    hasher.update([0xFF]);
    hasher.update(sample_id.as_bytes());
    hasher.update([0xFF]);
    hasher.update(item_id.to_le_bytes());
    let digest = hasher.finalize();
    let mut seed = [0u8; 32];
    seed.copy_from_slice(&digest);
    seed
}
