//! Reference genome, transcript exon chains, and alternative splicing event injectors.

use std::collections::BTreeMap;

use rand::Rng;
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;
use serde::{Deserialize, Serialize};

use crate::config::{SimConfig, derive_rng_seed};

/// Genomic strand orientation (`+` or `-`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum Strand {
    /// Forward (`+`) genomic strand.
    Plus,
    /// Reverse (`-`) genomic strand.
    Minus,
}

impl Strand {
    /// Return the single-character symbol (`+` or `-`).
    #[must_use]
    pub const fn as_char(self) -> char {
        match self {
            Self::Plus => '+',
            Self::Minus => '-',
        }
    }
}

/// Half-open 0-based genomic exon interval `[start_0b, end_0b)`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct Exon {
    /// 0-based inclusive start coordinate on reference chromosome.
    pub start_0b: usize,
    /// 0-based exclusive end coordinate on reference chromosome.
    pub end_0b: usize,
}

impl Exon {
    /// Exon length in bases.
    #[must_use]
    pub const fn len(self) -> usize {
        self.end_0b.saturating_sub(self.start_0b)
    }

    /// Whether the exon interval is empty.
    #[must_use]
    pub const fn is_empty(self) -> bool {
        self.end_0b <= self.start_0b
    }
}

/// Structural splicing event category of a transcript isoform.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SpliceEventKind {
    /// Canonical GTF annotated isoform.
    Annotated,
    /// Skipped cassette exon (`SE`, including unannotated `Psi = 0` skips).
    ExonSkip,
    /// Alternative 5' donor site (`A5SS`).
    Alt5SS,
    /// Alternative 3' acceptor site (`A3SS`).
    Alt3SS,
    /// Mutually exclusive exons (`MXE`).
    MutuallyExclusive,
    /// Intron retention (`RI`).
    IntronRetention,
    /// Tandem acceptor `NAGNAG` (`+-3 bp` shift).
    NagNag,
    /// Ultra-short micro-exon (`6..=27 bp`).
    MicroExon,
    /// Variant-activated deep-intronic cryptic pseudoexon (`+200..+5000 bp`).
    CrypticPseudoexon,
    /// Unspliced downstream-of-gene (`DoG`) readthrough transcription past the TES.
    DownstreamOfGene,
    /// Poison exon included (NMD target when it creates a PTC), `poison_exon` events.
    PoisonExon,
    /// Spliced readthrough chimera joining two adjacent same-strand genes.
    ReadthroughChimera,
    /// Gene fusion: a 5' partner head joined to a 3' partner tail on another locus.
    Fusion,
    /// Per-molecule splicing noise (shifted site or skipped exon), not a biological event.
    SplicingNoise,
    /// Unspliced nascent pre-mRNA molecule (gene-body window), background, not an event.
    PreMrna,
    /// Unspliced genomic fragment of a contamination locus (`[[loci]]`, e.g. residual rRNA).
    Contamination,
}

impl SpliceEventKind {
    /// Short `snake_case` label written to truth tables.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Annotated => "annotated",
            Self::ExonSkip => "SE",
            Self::Alt5SS => "A5SS",
            Self::Alt3SS => "A3SS",
            Self::MutuallyExclusive => "MXE",
            Self::IntronRetention => "RI",
            Self::NagNag => "NAGNAG",
            Self::MicroExon => "micro_exon",
            Self::CrypticPseudoexon => "cryptic_pseudoexon",
            Self::DownstreamOfGene => "dog",
            Self::PoisonExon => "poison_exon",
            Self::ReadthroughChimera => "readthrough_chimera",
            Self::Fusion => "fusion",
            Self::SplicingNoise => "splicing_noise",
            Self::PreMrna => "pre_mrna",
            Self::Contamination => "contamination",
        }
    }

    /// Parse a truth-table `event_kind` label back into a `SpliceEventKind`.
    #[must_use]
    pub fn parse_str(raw: &str) -> Self {
        match raw.trim() {
            "SE" => Self::ExonSkip,
            "A5SS" => Self::Alt5SS,
            "A3SS" => Self::Alt3SS,
            "MXE" => Self::MutuallyExclusive,
            "RI" => Self::IntronRetention,
            "NAGNAG" => Self::NagNag,
            "micro_exon" => Self::MicroExon,
            "cryptic_pseudoexon" => Self::CrypticPseudoexon,
            "dog" => Self::DownstreamOfGene,
            "poison_exon" => Self::PoisonExon,
            "readthrough_chimera" => Self::ReadthroughChimera,
            "fusion" => Self::Fusion,
            "splicing_noise" => Self::SplicingNoise,
            "pre_mrna" => Self::PreMrna,
            "contamination" => Self::Contamination,
            _ => Self::Annotated,
        }
    }
}

/// Transcript isoform with ordered genomic exons (`start_0b < end_0b`, sorted ascending).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Transcript {
    /// Unique transcript identifier.
    pub tx_id: String,
    /// Parent gene identifier.
    pub gene_id: String,
    /// Reference chromosome name.
    pub chrom: String,
    /// Transcription strand.
    pub strand: Strand,
    /// Ordered non-overlapping genomic exons in ascending reference coordinates.
    pub exons: Vec<Exon>,
    /// Splicing event classification.
    pub event_kind: SpliceEventKind,
    /// Baseline inclusion fraction `Psi` in `[0.0, 1.0]`.
    pub baseline_psi: f64,
    /// Maternal `H1` inclusion probability `Psi_H1` in `[0.0, 1.0]`.
    #[serde(default = "default_unit_prob")]
    pub psi_h1: f64,
    /// Paternal `H2` inclusion probability `Psi_H2` in `[0.0, 1.0]`.
    #[serde(default = "default_unit_prob")]
    pub psi_h2: f64,
    /// Nonsense-mediated decay (`NMD`) survival fraction in `(0.0, 1.0]`.
    #[serde(default = "default_unit_prob")]
    pub nmd_survival: f64,
    /// Allele-specific NMD survival multipliers `(H1, H2)` (e.g. a PTC on one haplotype).
    #[serde(default = "default_unit_pair")]
    pub hap_survival: (f64, f64),
    /// Whether this isoform is present in the reference GTF annotation (`false` for novel skips).
    pub is_annotated: bool,
}

const fn default_unit_prob() -> f64 {
    1.0
}

const fn default_unit_pair() -> (f64, f64) {
    (1.0, 1.0)
}

impl Transcript {
    /// Total spliced transcript length in bases.
    #[must_use]
    pub fn spliced_len(&self) -> usize {
        self.exons.iter().map(|e| e.len()).sum()
    }

    /// Extract the ordered intron intervals `(intron_start_0b, intron_end_0b)` between consecutive exons.
    #[must_use]
    pub fn introns(&self) -> Vec<(usize, usize)> {
        self.exons
            .windows(2)
            .map(|w| (w[0].end_0b, w[1].start_0b))
            .collect()
    }
}

/// Reference chromosome sequence (`A`, `C`, `G`, `T` in uppercase ASCII).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Chrom {
    /// Chromosome identifier (e.g. `chr1`).
    pub name: String,
    /// Uppercase ASCII nucleotide sequence.
    pub seq: Vec<u8>,
}

/// Complete reference genome and transcriptome annotation.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ReferenceData {
    /// Reference chromosomes.
    pub chroms: Vec<Chrom>,
    /// Annotated and injected alternative transcript isoforms.
    pub transcripts: Vec<Transcript>,
    /// Genomic CDS span `[start_0b, end_0b)` per transcript id (GTF `CDS` lines; fusion frame).
    #[serde(default)]
    pub cds: BTreeMap<String, (usize, usize)>,
}

impl ReferenceData {
    /// Look up a chromosome sequence by name.
    #[must_use]
    pub fn chrom_seq(&self, name: &str) -> Option<&[u8]> {
        self.chroms
            .iter()
            .find(|c| c.name == name)
            .map(|c| c.seq.as_slice())
    }
}

/// Build a deterministic synthetic multi-gene diploid-ready reference genome and transcriptome.
#[must_use]
pub fn build_synthetic_reference(cfg: &SimConfig) -> ReferenceData {
    if cfg.scenario == Some(crate::config::ScenarioPreset::Smn1Smn2) {
        return crate::smn::build_smn_reference(cfg);
    }
    let mut rng = ChaCha8Rng::from_seed(derive_rng_seed(cfg.seed, "genome", &cfg.sample_id, 0));
    let mut chr1 = generate_chrom_sequence(&mut rng, 18_000);
    let mut chr2 = generate_chrom_sequence(&mut rng, 16_000);

    let mut transcripts = Vec::new();
    seed_canonical_genes(&mut chr1, &mut chr2, &mut transcripts);
    inject_alternative_isoforms(cfg, &mut chr1, &mut chr2, &mut transcripts);

    ReferenceData {
        chroms: vec![
            Chrom {
                name: String::from("chr1"),
                seq: chr1,
            },
            Chrom {
                name: String::from("chr2"),
                seq: chr2,
            },
        ],
        transcripts,
        cds: BTreeMap::new(),
    }
}

fn generate_chrom_sequence<R: Rng + ?Sized>(rng: &mut R, len: usize) -> Vec<u8> {
    const BASES: &[u8; 4] = b"ACGT";
    let mut seq = Vec::with_capacity(len);
    while seq.len() < len {
        let roll: u8 = rng.gen_range(0..100);
        if roll < 6 && seq.len() + 6 < len {
            let hp_base = BASES[rng.gen_range(0..4)];
            let run_len = rng.gen_range(4..=6);
            seq.extend(std::iter::repeat_n(hp_base, run_len));
        } else if roll < 14 && seq.len() + 6 < len {
            seq.extend_from_slice(b"TAGTCA");
        } else {
            seq.push(BASES[rng.gen_range(0..4)]);
        }
    }
    seq.truncate(len);
    seq
}

fn stamp_intron_motif(
    seq: &mut [u8],
    start_0b: usize,
    end_0b: usize,
    strand: Strand,
    gc_donor: bool,
) {
    if end_0b <= start_0b + 4 || end_0b > seq.len() {
        return;
    }
    match strand {
        Strand::Plus => {
            seq[start_0b] = b'G';
            seq[start_0b + 1] = if gc_donor { b'C' } else { b'T' };
            seq[end_0b - 2] = b'A';
            seq[end_0b - 1] = b'G';
        }
        Strand::Minus => {
            seq[start_0b] = b'C';
            seq[start_0b + 1] = b'T';
            seq[end_0b - 2] = if gc_donor { b'G' } else { b'A' };
            seq[end_0b - 1] = b'C';
        }
    }
}

fn seed_canonical_genes(chr1: &mut [u8], chr2: &mut [u8], out: &mut Vec<Transcript>) {
    let specs = [
        ("GENE1", "chr1", Strand::Plus, 400usize),
        ("GENE2", "chr1", Strand::Minus, 4_800usize),
        ("GENE3", "chr1", Strand::Plus, 9_200usize),
        ("GENE4", "chr2", Strand::Plus, 500usize),
        ("GENE5", "chr2", Strand::Minus, 5_000usize),
        ("GENE6", "chr2", Strand::Plus, 9_600usize),
    ];
    for (idx, (gene_id, chrom_name, strand, base)) in specs.into_iter().enumerate() {
        let exons = vec![
            Exon {
                start_0b: base,
                end_0b: base + 260,
            },
            Exon {
                start_0b: base + 600,
                end_0b: base + 840,
            },
            Exon {
                start_0b: base + 1_250,
                end_0b: base + 1_510,
            },
            Exon {
                start_0b: base + 1_900,
                end_0b: base + 2_260,
            },
        ];
        let seq = if chrom_name == "chr1" {
            &mut *chr1
        } else {
            &mut *chr2
        };
        for (w_idx, w) in exons.windows(2).enumerate() {
            let gc = idx == 2 && w_idx == 1;
            stamp_intron_motif(seq, w[0].end_0b, w[1].start_0b, strand, gc);
        }
        stamp_editing_cluster(seq, base + 40, strand);
        out.push(Transcript {
            tx_id: format!("{gene_id}.1"),
            gene_id: String::from(gene_id),
            chrom: String::from(chrom_name),
            strand,
            exons,
            event_kind: SpliceEventKind::Annotated,
            baseline_psi: 0.70,
            psi_h1: 0.70,
            psi_h2: 0.70,
            nmd_survival: 1.0,
            hap_survival: (1.0, 1.0),
            is_annotated: true,
        });
    }
}

fn stamp_editing_cluster(seq: &mut [u8], offset: usize, strand: Strand) {
    let pattern: &[u8] = match strand {
        Strand::Plus => b"TTAGTAGTAGCTCATCAG",
        Strand::Minus => b"CTACTACTAATGATGAGC",
    };
    if offset + pattern.len() <= seq.len() {
        seq[offset..offset + pattern.len()].copy_from_slice(pattern);
    }
}

fn inject_alternative_isoforms(
    cfg: &SimConfig,
    chr1: &mut [u8],
    chr2: &mut [u8],
    txs: &mut Vec<Transcript>,
) {
    let base_txs = txs.clone();
    inject_se_and_ri(cfg, &base_txs, txs);
    inject_nagnag_and_microexons(cfg, chr1, chr2, &base_txs, txs);
    inject_canonical_events(cfg, chr1, chr2, &base_txs, txs);
    inject_cryptic_events(cfg, chr1, chr2, &base_txs, txs);
}

fn inject_se_and_ri(cfg: &SimConfig, base_txs: &[Transcript], out: &mut Vec<Transcript>) {
    for (idx, base) in base_txs.iter().take(cfg.exon_skip_count).enumerate() {
        if base.exons.len() >= 3 {
            let mut exons = base.exons.clone();
            exons.remove(1);
            let psi = if idx == 0 { 0.0 } else { 0.35 };
            out.push(Transcript {
                tx_id: format!("{}.SE{}", base.gene_id, idx + 1),
                gene_id: base.gene_id.clone(),
                chrom: base.chrom.clone(),
                strand: base.strand,
                exons,
                event_kind: SpliceEventKind::ExonSkip,
                baseline_psi: psi,
                psi_h1: psi,
                psi_h2: psi,
                nmd_survival: 1.0,
                hap_survival: (1.0, 1.0),
                is_annotated: idx != 0,
            });
        }
    }
    for (idx, base) in base_txs.iter().take(cfg.intron_retention_count).enumerate() {
        if base.exons.len() >= 2 {
            let mut exons = base.exons.clone();
            exons[0].end_0b = exons[1].end_0b;
            exons.remove(1);
            out.push(Transcript {
                tx_id: format!("{}.RI{}", base.gene_id, idx + 1),
                gene_id: base.gene_id.clone(),
                chrom: base.chrom.clone(),
                strand: base.strand,
                exons,
                event_kind: SpliceEventKind::IntronRetention,
                baseline_psi: 0.20,
                psi_h1: 0.20,
                psi_h2: 0.20,
                nmd_survival: 1.0,
                hap_survival: (1.0, 1.0),
                is_annotated: false,
            });
        }
    }
}

fn inject_nagnag_and_microexons(
    cfg: &SimConfig,
    chr1: &mut [u8],
    chr2: &mut [u8],
    base_txs: &[Transcript],
    out: &mut Vec<Transcript>,
) {
    for (idx, base) in base_txs.iter().take(cfg.nagnag_count).enumerate() {
        if base.exons.len() >= 2 {
            let mut exons = base.exons.clone();
            exons[1].start_0b += 3;
            let seq = pick_chrom(chr1, chr2, &base.chrom);
            stamp_intron_motif(seq, exons[0].end_0b, exons[1].start_0b, base.strand, false);
            out.push(Transcript {
                tx_id: format!("{}.NAGNAG{}", base.gene_id, idx + 1),
                gene_id: base.gene_id.clone(),
                chrom: base.chrom.clone(),
                strand: base.strand,
                exons,
                event_kind: SpliceEventKind::NagNag,
                baseline_psi: 0.25,
                psi_h1: 0.25,
                psi_h2: 0.25,
                nmd_survival: 1.0,
                hap_survival: (1.0, 1.0),
                is_annotated: false,
            });
        }
    }
    for (idx, base) in base_txs.iter().take(cfg.micro_exon_count).enumerate() {
        if base.exons.len() >= 2 {
            let micro_len = 9 + (idx % 3) * 6; // 9, 15, or 21 bp (frame-preserving 3k in 6..=27 bp)
            let mid = usize::midpoint(base.exons[0].end_0b, base.exons[1].start_0b);
            let mut exons = base.exons.clone();
            exons.insert(
                1,
                Exon {
                    start_0b: mid,
                    end_0b: mid + micro_len,
                },
            );
            let seq = pick_chrom(chr1, chr2, &base.chrom);
            stamp_intron_motif(seq, exons[0].end_0b, exons[1].start_0b, base.strand, false);
            stamp_intron_motif(seq, exons[1].end_0b, exons[2].start_0b, base.strand, false);
            out.push(Transcript {
                tx_id: format!("{}.MICRO{}", base.gene_id, idx + 1),
                gene_id: base.gene_id.clone(),
                chrom: base.chrom.clone(),
                strand: base.strand,
                exons,
                event_kind: SpliceEventKind::MicroExon,
                baseline_psi: 0.30,
                psi_h1: 0.30,
                psi_h2: 0.30,
                nmd_survival: 1.0,
                hap_survival: (1.0, 1.0),
                is_annotated: true,
            });
        }
    }
}

fn pick_chrom<'a>(chr1: &'a mut [u8], chr2: &'a mut [u8], name: &str) -> &'a mut [u8] {
    if name == "chr1" { chr1 } else { chr2 }
}

fn inject_canonical_events(
    cfg: &SimConfig,
    chr1: &mut [u8],
    chr2: &mut [u8],
    base_txs: &[Transcript],
    out: &mut Vec<Transcript>,
) {
    let kinds = [
        SpliceEventKind::Alt5SS,
        SpliceEventKind::Alt3SS,
        SpliceEventKind::MutuallyExclusive,
    ];
    for (idx, base) in base_txs.iter().take(cfg.novel_canonical_count).enumerate() {
        if base.exons.len() >= 3 {
            let kind = kinds[idx % kinds.len()];
            let mut exons = base.exons.clone();
            match kind {
                SpliceEventKind::Alt5SS => exons[0].end_0b += 18,
                SpliceEventKind::Alt3SS => exons[1].start_0b -= 15,
                _ => {
                    exons[1].start_0b += 45;
                    exons[1].end_0b += 45;
                }
            }
            let seq = if base.chrom == "chr1" {
                &mut *chr1
            } else {
                &mut *chr2
            };
            stamp_intron_motif(seq, exons[0].end_0b, exons[1].start_0b, base.strand, false);
            stamp_intron_motif(seq, exons[1].end_0b, exons[2].start_0b, base.strand, false);
            out.push(Transcript {
                tx_id: format!("{}.{}_{}", base.gene_id, kind.as_str(), idx + 1),
                gene_id: base.gene_id.clone(),
                chrom: base.chrom.clone(),
                strand: base.strand,
                exons,
                event_kind: kind,
                baseline_psi: 0.25,
                psi_h1: 0.25,
                psi_h2: 0.25,
                nmd_survival: 1.0,
                hap_survival: (1.0, 1.0),
                is_annotated: false,
            });
        }
    }
}

fn inject_cryptic_events(
    cfg: &SimConfig,
    chr1: &mut [u8],
    chr2: &mut [u8],
    base_txs: &[Transcript],
    out: &mut Vec<Transcript>,
) {
    let survival = if cfg.nmd_inhibition { 1.0 } else { 0.22 };
    for (idx, base) in base_txs
        .iter()
        .take(cfg.cryptic_pseudoexon_count)
        .enumerate()
    {
        if base.exons.len() >= 3 {
            let pseudo_start = base.exons[1].end_0b + 140;
            let pseudo_end = pseudo_start + 79; // 79-bp TIMMDC1-like frameshift toxic pseudoexon
            let mut exons = base.exons.clone();
            exons.insert(
                2,
                Exon {
                    start_0b: pseudo_start,
                    end_0b: pseudo_end,
                },
            );
            let seq = if base.chrom == "chr1" {
                &mut *chr1
            } else {
                &mut *chr2
            };
            stamp_intron_motif(seq, exons[1].end_0b, exons[2].start_0b, base.strand, false);
            stamp_intron_motif(seq, exons[2].end_0b, exons[3].start_0b, base.strand, false);
            stamp_premature_stop_codon(seq, pseudo_start, pseudo_end, base.strand);
            out.push(Transcript {
                tx_id: format!("{}.CRYPTIC{}", base.gene_id, idx + 1),
                gene_id: base.gene_id.clone(),
                chrom: base.chrom.clone(),
                strand: base.strand,
                exons,
                event_kind: SpliceEventKind::CrypticPseudoexon,
                baseline_psi: 0.22,
                psi_h1: 0.85,
                psi_h2: 0.02,
                nmd_survival: survival,
                hap_survival: (1.0, 1.0),
                is_annotated: false,
            });
        }
    }
}

fn stamp_premature_stop_codon(
    seq: &mut [u8],
    pseudo_start: usize,
    pseudo_end: usize,
    strand: Strand,
) {
    if pseudo_end <= pseudo_start + 20 || pseudo_end > seq.len() {
        return;
    }
    match strand {
        Strand::Plus => {
            // In-frame premature stop codon (`TGA`), 63 nt (> 50 nt EJC rule) upstream of junction
            seq[pseudo_start + 13..pseudo_start + 16].copy_from_slice(b"TGA");
        }
        Strand::Minus => {
            // Reverse-complement `TGA` (`TCA`), 63 nt (> 50 nt EJC rule) upstream on minus strand
            seq[pseudo_end - 16..pseudo_end - 13].copy_from_slice(b"TCA");
        }
    }
}
