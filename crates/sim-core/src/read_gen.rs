//! Shared read/truth record types and per-read sequencing helpers (errors, quality, poly(A)).

use rand::Rng;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::cigar::{AlignmentMeta, ReadBaseStep, TruthAlignment, format_cigar};
use crate::config::{DrnaChemistry, ReadMode, SimConfig, SimError};
use crate::engine::{RunPlan, RunTruth};
use crate::events::{DogTruth, EventTruth};
use crate::fusion::FusionTruth;
use crate::genome::{ReferenceData, SpliceEventKind, Strand, Transcript};
use crate::haplotype::{
    AsjTruth, DifferentialGeneTruth, GeneAseTruth, Haplotype, JunctionTruth, PhasedVariant,
    RnaEditingSite, SpliceOutlierTruth, TxBase, exon_variants,
};
#[cfg(test)]
use crate::homopolymer::{homopolymer_multiplier, homopolymer_mults};
use crate::homopolymer::{homopolymer_run_at, homopolymer_run_mults};
use crate::math::{sample_indel_len, sample_polya_len, usize_to_f64};
use crate::quality::{
    depress_hp_flank_qual, phred_error_prob, qual_error_weight, sample_quality_track,
};
use crate::sites::SiteIndex;

/// Single FASTQ read record.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct FastqRecord {
    /// Read identifier (without leading `@`).
    pub name: String,
    /// Nucleotide sequence (`A/C/G/T` or `A/C/G/U` when `uracil_alphabet` is active).
    pub seq: Vec<u8>,
    /// Phred+33 ASCII quality string.
    pub qual: Vec<u8>,
}

/// Per-molecule ground-truth summary row written to `truth_reads.tsv`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct TruthReadRow {
    pub qname: String,
    pub sample_id: String,
    pub gene_id: String,
    pub tx_id: String,
    pub chrom: String,
    pub strand: Strand,
    pub haplotype: u8,
    pub phase_set: u32,
    pub r1_pos_0b: usize,
    pub r1_cigar: String,
    pub r1_nm: u32,
    pub r2_pos_0b: Option<usize>,
    pub r2_cigar: String,
    pub r2_nm: u32,
    pub event_kind: SpliceEventKind,
    pub edited_loci_count: usize,
    pub trunc_permille: u16,
    /// Library/sequencing artifact injected into this molecule (`none` if clean).
    pub artifact: ReadArtifact,
}

/// Library-prep / sequencing artifact recorded per molecule in `truth_reads.tsv`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum ReadArtifact {
    /// Clean molecule.
    #[default]
    None,
    /// Illumina insert shorter than the read: adapter (+ poly-G) soft-clipped at the 3' end.
    AdapterReadthrough,
    /// dUTP second-strand leakage: a reverse-stranded library fragment read sense.
    Antisense,
    /// Oligo-dT internal priming: read 3' end placed at an A-rich transcript stretch.
    InternalPriming,
    /// Ligation chimera / dRNA internal adapter / Kinnex unsplit segment (soft-clipped partner).
    Chimera,
    /// Kinnex/MAS-seq truncated array: segment lost its 3' end and poly(A).
    KinnexTruncated,
}

impl ReadArtifact {
    /// Canonical `snake_case` label.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::None => "none",
            Self::AdapterReadthrough => "adapter_readthrough",
            Self::Antisense => "antisense",
            Self::InternalPriming => "internal_priming",
            Self::Chimera => "chimera",
            Self::KinnexTruncated => "kinnex_truncated",
        }
    }
}

/// Complete output bundle produced by a `pulsar-sim` simulation run.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SimRunOutput {
    pub reference: ReferenceData,
    pub r1_fastq: Vec<FastqRecord>,
    pub r2_fastq: Vec<FastqRecord>,
    pub alignments: Vec<TruthAlignment>,
    pub truth_reads: Vec<TruthReadRow>,
    pub variants: Vec<PhasedVariant>,
    pub editing_sites: Vec<RnaEditingSite>,
    pub ase_truth: Vec<GeneAseTruth>,
    pub asj_truth: Vec<AsjTruth>,
    pub junction_truth: Vec<JunctionTruth>,
    pub outlier_truth: Vec<SpliceOutlierTruth>,
    pub de_truth: Vec<DifferentialGeneTruth>,
    pub event_truth: Vec<EventTruth>,
    pub dog_truth: Vec<DogTruth>,
    pub fusion_truth: Vec<FusionTruth>,
}

impl SimRunOutput {
    /// Truth-only output (no read records) for streamed runs.
    #[must_use]
    pub fn from_truth(plan: &RunPlan, truth: RunTruth) -> Self {
        let mut out = Self::empty(plan);
        out.set_truth(truth);
        out
    }

    pub(crate) fn empty(plan: &RunPlan) -> Self {
        Self {
            reference: plan.reference.clone(),
            r1_fastq: Vec::new(),
            r2_fastq: Vec::new(),
            alignments: Vec::new(),
            truth_reads: Vec::new(),
            variants: plan.variants.clone(),
            editing_sites: Vec::new(),
            ase_truth: Vec::new(),
            asj_truth: Vec::new(),
            junction_truth: Vec::new(),
            outlier_truth: Vec::new(),
            de_truth: plan.de_truth.clone(),
            event_truth: Vec::new(),
            dog_truth: Vec::new(),
            fusion_truth: Vec::new(),
        }
    }

    pub(crate) fn extend_from_chunk(&mut self, chunk: &[MoleculeResult]) {
        for mol in chunk {
            self.r1_fastq.push(mol.r1_fq.clone());
            self.r2_fastq.extend(mol.r2_fq.clone());
            self.alignments.extend(mol.alns.iter().cloned());
            self.truth_reads.push(mol.row.clone());
        }
    }

    pub(crate) fn set_truth(&mut self, truth: RunTruth) {
        self.editing_sites = truth.editing_sites;
        self.ase_truth = truth.ase_truth;
        self.asj_truth = truth.asj_truth;
        self.junction_truth = truth.junction_truth;
        self.outlier_truth = truth.outlier_truth;
        self.event_truth = truth.event_truth;
        self.dog_truth = truth.dog_truth;
        self.fusion_truth = truth.fusion_truth;
    }
}

/// Expressible transcript with its haplotype sampling probability (traces are built per molecule).
#[derive(Debug, Clone)]
pub struct PreparedTx {
    /// Transcript model.
    pub tx: Transcript,
    /// Probability that a molecule of this transcript originates from `H1`.
    pub hap_prob_h1: f64,
    /// Phase set identifier.
    pub phase_set: u32,
    /// GC fraction of the `H1` spliced sequence (`GC` bias).
    pub gc_frac: f64,
    /// Exponential decay length `L` of a downstream-of-gene readthrough transcript.
    pub dog_decay_len: Option<f64>,
}

/// All records emitted for one simulated molecule.
#[derive(Debug, Clone)]
pub struct MoleculeResult {
    /// R1 (or the single long read) FASTQ record in sequencing orientation.
    pub r1_fq: FastqRecord,
    /// R2 FASTQ record for paired-end runs.
    pub r2_fq: Option<FastqRecord>,
    /// Truth alignments (`[R1, R2]` for pairs).
    pub alns: Vec<TruthAlignment>,
    /// Truth summary row.
    pub row: TruthReadRow,
    /// `(editing_site_idx, edited)` observations.
    pub edited_site_hits: Vec<(usize, bool)>,
}

/// Zero-allocation `(spliced_len, gc_count)` of `tx` on haplotype `hap`.
fn haplotype_len_gc(
    tx: &Transcript,
    chrom_seq: &[u8],
    hap: Haplotype,
    sites: (&[PhasedVariant], &[RnaEditingSite], &SiteIndex),
    count_gc: bool,
) -> (usize, usize) {
    let gc_of = |s: &[u8]| {
        if count_gc {
            s.iter()
                .filter(|&&b| matches!(b, b'G' | b'C' | b'g' | b'c'))
                .count()
        } else {
            0
        }
    };
    let (mut len, mut gc) = (0usize, 0usize);
    for exon in &tx.exons {
        let end = exon.end_0b.min(chrom_seq.len());
        let mut pos = exon.start_0b;
        for var in exon_variants((tx, exon), end, hap, sites) {
            if var.pos_0b < pos {
                continue;
            }
            let seg = &chrom_seq[pos..var.pos_0b];
            len += seg.len() + var.alt_bases.len();
            gc += gc_of(seg) + gc_of(&var.alt_bases);
            pos = var.pos_0b + var.ref_len();
        }
        if pos < end {
            let seg = &chrom_seq[pos..end];
            len += seg.len();
            gc += gc_of(seg);
        }
    }
    (len, gc)
}

/// Prepare `reference.transcripts[idx]` (`None` when either haplotype is shorter than 40 bp).
pub(crate) fn prepare_one(
    reference: &ReferenceData,
    idx: usize,
    sites: (&[PhasedVariant], &[RnaEditingSite], &SiteIndex),
) -> Option<PreparedTx> {
    let tx = reference.transcripts.get(idx)?;
    let seq = reference.chrom_seq(&tx.chrom)?;
    let (h1_len, h1_gc) = haplotype_len_gc(tx, seq, Haplotype::H1, sites, true);
    if h1_len < 40 {
        return None;
    }
    let (h2_len, _) = haplotype_len_gc(tx, seq, Haplotype::H2, sites, false);
    if h2_len < 40 {
        return None;
    }
    Some(PreparedTx {
        tx: tx.clone(),
        hap_prob_h1: 0.5,
        phase_set: u32::try_from(idx.div_euclid(2) + 1).unwrap_or(1),
        gc_frac: usize_to_f64(h1_gc) / usize_to_f64(h1_len),
        dog_decay_len: None,
    })
}

pub(crate) fn prepare_transcripts(
    reference: &ReferenceData,
    sites: (&[PhasedVariant], &[RnaEditingSite], &SiteIndex),
) -> Result<Vec<PreparedTx>, SimError> {
    let prepared: Vec<Option<PreparedTx>> = reference
        .transcripts
        .par_iter()
        .enumerate()
        .map(|(idx, _)| prepare_one(reference, idx, sites))
        .collect();
    let out: Vec<PreparedTx> = prepared.into_iter().flatten().collect();
    if out.is_empty() {
        return Err(SimError::InvalidInput(String::from(
            "no valid transcripts with length >= 40 bp",
        )));
    }
    Ok(out)
}

pub(crate) fn make_aln_meta(
    qname: &str,
    p_tx: &PreparedTx,
    hap: Haplotype,
    mate_spec: (u16, &str, Option<usize>, i32),
) -> AlignmentMeta {
    let (flag, rnext, pnext_0b, tlen) = mate_spec;
    AlignmentMeta {
        qname: String::from(qname),
        flag,
        chrom: p_tx.tx.chrom.clone(),
        rnext: String::from(rnext),
        pnext_0b,
        tlen,
        xs_strand: p_tx.tx.strand,
        hp: hap.hp_tag(),
        ps: p_tx.phase_set,
        tx_id: p_tx.tx.tx_id.clone(),
        gene_id: p_tx.tx.gene_id.clone(),
    }
}

pub(crate) fn build_pair_truth_row(
    qname: &str,
    cfg: &SimConfig,
    p_tx: &PreparedTx,
    mate_pair: (&TruthAlignment, Option<&TruthAlignment>),
    meta: (Haplotype, usize, u16, ReadArtifact),
) -> TruthReadRow {
    let (first_aln, second_aln) = mate_pair;
    let (hap, edited_loci_count, trunc_permille, artifact) = meta;
    TruthReadRow {
        qname: String::from(qname),
        sample_id: cfg.sample_id.clone(),
        gene_id: p_tx.tx.gene_id.clone(),
        tx_id: p_tx.tx.tx_id.clone(),
        chrom: p_tx.tx.chrom.clone(),
        strand: p_tx.tx.strand,
        haplotype: hap.hp_tag(),
        phase_set: p_tx.phase_set,
        r1_pos_0b: first_aln.pos_0b,
        r1_cigar: format_cigar(&first_aln.cigar),
        r1_nm: first_aln.nm,
        r2_pos_0b: second_aln.map(|a| a.pos_0b),
        r2_cigar: second_aln.map_or_else(|| String::from("*"), |a| format_cigar(&a.cigar)),
        r2_nm: second_aln.map_or(0, |a| a.nm),
        event_kind: p_tx.tx.event_kind,
        edited_loci_count,
        trunc_permille,
        artifact,
    }
}

/// Cumulative percent of 1/2/3 bp read-error indels (rest >= 4 bp), per platform. RNA004 and `HiFi`
/// from the `fit_platforms` minimap2 alignments of public HG002 reads (germline indels not masked).
const fn indel_len_cdf(cfg: &SimConfig) -> [u8; 3] {
    match (cfg.read_mode, cfg.drna_chemistry) {
        (ReadMode::OntDrna, DrnaChemistry::Rna004) => [57, 79, 89],
        (ReadMode::Hifi, _) => [92, 97, 98],
        _ => [74, 88, 95],
    }
}

/// Fraction of `HiFi` (Kinnex FLNC) reads with no residual poly(A) soft clip.
const HIFI_UNCLIPPED_FRACTION: f64 = 0.31;

pub(crate) fn append_polya_soft_clip<R: Rng + ?Sized>(
    rng: &mut R,
    steps: &mut Vec<ReadBaseStep>,
    strand: Strand,
    mode: ReadMode,
) {
    // Kinnex FLNC is poly(A)-trimmed: 31% of real Revio HG002 FLNC reads align with no soft clip.
    if mode == ReadMode::Hifi && rng.gen_bool(HIFI_UNCLIPPED_FRACTION) {
        return;
    }
    let polya_len = sample_polya_len(rng).min(24);
    let qual = match mode {
        ReadMode::OntDrna | ReadMode::OntCdna => b'5',
        ReadMode::Sr => b'I',
        ReadMode::Hifi => b'~',
    };
    let tail_step = |base: u8| ReadBaseStep {
        ref_pos_0b: None,
        base,
        qual,
        is_soft_clip: true,
    };
    match strand {
        Strand::Plus => steps.extend(std::iter::repeat_n(tail_step(b'A'), polya_len)),
        Strand::Minus => {
            let mut prefix: Vec<ReadBaseStep> =
                std::iter::repeat_n(tail_step(b'T'), polya_len).collect();
            prefix.append(steps);
            *steps = prefix;
        }
    }
}

/// Depress the emitted quality of the last 2 non-soft-clip bases on a homopolymer indel.
fn depress_upstream_flank(out: &mut [ReadBaseStep], hp_len: usize) {
    let mut left = 2usize;
    for step in out.iter_mut().rev() {
        if step.is_soft_clip {
            continue;
        }
        step.qual = depress_hp_flank_qual(step.qual, hp_len);
        left -= 1;
        if left == 0 {
            break;
        }
    }
}

/// Per-base `(del_prob, ins_prob)` combining platform rates, HP multipliers, and optional Q weight.
fn base_indel_probs(
    cfg: &SimConfig,
    rates: (f64, f64),
    run_mults: (f64, f64),
    qual: u8,
) -> (f64, f64) {
    let (p_del, p_ins) = (rates.0 * run_mults.0, rates.1 * run_mults.1);
    if cfg.qual_coupled_errors && cfg.read_mode != ReadMode::Sr {
        let w = qual_error_weight(cfg, qual);
        ((p_del * w).min(0.75), (p_ins * w).min(0.75))
    } else {
        (p_del, p_ins)
    }
}

/// Tracking state for homopolymer-indel flanking quality depression.
struct FlankState {
    next: usize,
    hp_len: usize,
}

impl FlankState {
    fn on_hp_indel(&mut self, out: &mut [ReadBaseStep], enabled: bool, run_len: usize) {
        if enabled && run_len >= 2 {
            depress_upstream_flank(out, run_len);
            self.next = 2;
            self.hp_len = run_len;
        }
    }

    fn emit_qual(&mut self, qual: u8) -> u8 {
        if self.next > 0 {
            self.next -= 1;
            depress_hp_flank_qual(qual, self.hp_len)
        } else {
            qual
        }
    }
}

/// Emit an insertion run, depressing flanking and inserted qualities for homopolymer indels.
fn push_insertion<R: Rng + ?Sized>(
    rng: &mut R,
    out: &mut Vec<ReadBaseStep>,
    flank: &mut FlankState,
    ctx: (bool, [u8; 3], usize),
    base_qual: (u8, u8, u8),
) {
    let (lr_qual, len_cdf, run_len) = ctx;
    let (base, qual, emit_qual) = base_qual;
    let ins_len = sample_indel_len(rng, len_cdf);
    flank.on_hp_indel(out, lr_qual, run_len);
    let ins_qual = if lr_qual && run_len >= 2 {
        depress_hp_flank_qual(qual, run_len)
    } else {
        emit_qual
    };
    let ins_step = ReadBaseStep {
        ref_pos_0b: None,
        base,
        qual: ins_qual,
        is_soft_clip: false,
    };
    out.extend(std::iter::repeat_n(ins_step, ins_len));
}

/// Apply per-base sequencing errors to a haplotype slice; returns genome-ordered read steps.
///
/// `read = (slice, reverse, mate2)`: `reverse` reads right-to-left in genome order (cycle 0 is the
/// last base); `mate2` selects the R2 quality profile. In `sr` mode substitutions are drawn from the
/// emitted quality (`p = 10^(-Q/10)`, measured rates for Q <= 10), so the qualities are calibrated.
pub(crate) fn mutate_slice_to_steps<R: Rng + ?Sized>(
    rng: &mut R,
    cfg: &SimConfig,
    read: (&[TxBase], bool, bool),
    editing_sites: &[RnaEditingSite],
    ed_hits: &mut Vec<(usize, bool)>,
) -> Vec<ReadBaseStep> {
    let (slice, reverse, mate2) = read;
    let total = slice.len();
    let cycles = if cfg.read_mode == ReadMode::Sr {
        cfg.read_len.min(total)
    } else {
        total
    };
    let mut track = sample_quality_track(rng, cfg, mate2, cycles);
    track.resize(total.max(cycles), track.last().copied().unwrap_or(b'I'));
    let (scale, indel_scale) = per_read_error_scales(rng, cfg);
    let indel_rates = (cfg.del_rate * indel_scale, cfg.ins_rate * indel_scale);
    let len_cdf = indel_len_cdf(cfg);
    let lr_qual = cfg.qual_coupled_errors && cfg.read_mode != ReadMode::Sr;
    let mut out = Vec::with_capacity(total + 8);
    let (mut skip_del, mut run_end, mut run_len, mut run_mults) =
        (0usize, 0usize, 1usize, (1.0, 1.0));
    let mut flank = FlankState { next: 0, hp_len: 1 };
    for (idx, item) in slice.iter().enumerate() {
        if skip_del > 0 && idx + 3 < total && item.ref_pos_0b.is_some() {
            skip_del -= 1;
            continue;
        }
        let at_end = idx < 4 || idx + 6 >= total;
        if !at_end && idx >= run_end {
            (run_end, run_mults) = homopolymer_run_mults(cfg, slice, idx);
            run_len = if lr_qual {
                homopolymer_run_at(slice, idx).1
            } else {
                1
            };
        }
        let qual = track[if reverse { total - 1 - idx } else { idx }];
        let (p_del, p_ins) = base_indel_probs(cfg, indel_rates, run_mults, qual);
        if !at_end && item.ref_pos_0b.is_some() && rng.gen_range(0.0..1.0) < p_del {
            skip_del = sample_indel_len(rng, len_cdf) - 1;
            flank.on_hp_indel(&mut out, lr_qual, run_len);
            continue;
        }
        let base = emit_base(rng, (cfg, scale), item, qual, (editing_sites, ed_hits));
        let emit_qual = flank.emit_qual(qual);
        out.push(ReadBaseStep {
            ref_pos_0b: item.ref_pos_0b,
            base,
            qual: emit_qual,
            is_soft_clip: false,
        });
        if !at_end && rng.gen_range(0.0..1.0) < p_ins {
            push_insertion(
                rng,
                &mut out,
                &mut flank,
                (lr_qual, len_cdf, run_len),
                (base, qual, emit_qual),
            );
        }
    }
    ensure_anchored(&mut out, slice);
    out
}

fn ensure_anchored(out: &mut Vec<ReadBaseStep>, slice: &[TxBase]) {
    if out.iter().all(|s| s.ref_pos_0b.is_none()) && !slice.is_empty() {
        out.push(ReadBaseStep {
            ref_pos_0b: slice[0].ref_pos_0b,
            base: slice[0].base,
            qual: b'I',
            is_soft_clip: false,
        });
    }
}

/// RNA editing then a sequencing substitution (quality-calibrated in `sr` and when `qual_coupled_errors`).
fn emit_base<R: Rng + ?Sized>(
    rng: &mut R,
    rate: (&SimConfig, f64),
    item: &TxBase,
    qual: u8,
    editing: (&[RnaEditingSite], &mut Vec<(usize, bool)>),
) -> u8 {
    let (editing_sites, ed_hits) = editing;
    let (cfg, scale) = rate;
    let mut base = item.base;
    if let Some(ed_idx) = item.editing_site_idx {
        let edited = rng.gen_range(0.0..1.0) < editing_sites[ed_idx].phi_truth;
        if edited {
            base = editing_sites[ed_idx].edited_base;
        }
        ed_hits.push((ed_idx, edited));
    }
    let p_sub = if cfg.read_mode == ReadMode::Sr {
        sr_sub_prob_scaled(qual, cfg.sub_rate)
    } else if cfg.qual_coupled_errors {
        (cfg.sub_rate * scale * qual_error_weight(cfg, qual)).min(0.75)
    } else {
        (cfg.sub_rate * scale).min(1.0)
    };
    if rng.gen_range(0.0..1.0) < p_sub {
        base = substitute_base(base, rng.gen_range(0..3));
    }
    base
}

/// Measured per-base mismatch rate of aligned `[Q2, Q3..=Q10]` bases (germline sites excluded) in four
/// Geuvadis `HiSeq` 2000 runs (`scripts/cluster/h4d_sr.py qerr`): Q2 is a "do not trust" marker,
/// not `p = 0.63`, and the sparse Q3-Q10 bins sit near 12%. Q11+ stays Phred-calibrated.
const SR_LOW_Q_ERR: [f64; 2] = [0.1436, 0.1177];

/// Baseline `sr` `sub_rate` at which `sr_sub_prob` is calibrated without scaling.
const DEFAULT_SR_SUB_RATE: f64 = 0.002;

/// `sr` substitution probability scaled when `cfg.sub_rate` overrides the default.
fn sr_sub_prob_scaled(qual: u8, sub_rate: f64) -> f64 {
    let base = sr_sub_prob(qual);
    if (sub_rate - DEFAULT_SR_SUB_RATE).abs() <= f64::EPSILON {
        base
    } else {
        (base * (sub_rate / DEFAULT_SR_SUB_RATE)).clamp(0.0, 1.0)
    }
}

/// `sr` substitution probability of a base with Phred+33 quality byte `qual`.
fn sr_sub_prob(qual: u8) -> f64 {
    match qual.saturating_sub(33) {
        0..=2 => SR_LOW_Q_ERR[0],
        3..=10 => SR_LOW_Q_ERR[1],
        _ => phred_error_prob(qual),
    }
}

/// RNA004 per-read log-normal SDs of the (substitution, indel) error scales, fitted by Monte Carlo
/// on the per-read counts of the pooled same-lab HAC runs (`h4c_err_fit.py`, H4c `C3b`): real
/// per-read indel rates are much narrower than mismatch rates.
const RNA004_ERR_SIGMA: (f64, f64) = (0.7, 0.45);

/// Mean-one `(substitution, indel)` per-read error-rate multipliers: RNA004 draws two log-normals
/// with their own SD from one shared latent; other modes share one multiplier.
fn per_read_error_scales<R: Rng + ?Sized>(rng: &mut R, cfg: &SimConfig) -> (f64, f64) {
    if cfg.read_mode != ReadMode::OntDrna || cfg.drna_chemistry != DrnaChemistry::Rna004 {
        let s = per_read_error_scale(rng, cfg);
        return (s, s);
    }
    let (sub, indel) = RNA004_ERR_SIGMA;
    let e = crate::math::sample_std_normal(rng);
    let scale = |sigma: f64| (sigma * e - 0.5 * sigma * sigma).exp();
    (scale(sub), scale(indel))
}

/// Mean-one log-normal per-read error-rate multiplier (read-to-read accuracy heterogeneity).
///
/// `sigma` = observed per-read log-SD of mismatch rate minus binomial noise: SG-NEx
/// `K562_directRNA_replicate6` 0.47 -> 0.43, `K562_directcDNA_replicate4` 0.61 -> 0.58.
fn per_read_error_scale<R: Rng + ?Sized>(rng: &mut R, cfg: &SimConfig) -> f64 {
    let sigma: f64 = match cfg.read_mode {
        ReadMode::OntDrna => 0.43,
        ReadMode::OntCdna => 0.58,
        // Kinnex FLNC per-read log mismatch SD is 0.98 (`fit_platforms`); `ponytail:` that includes
        // HG002 germline-SNV variation, so 0.9 is used for sequencing error alone (not separated).
        ReadMode::Hifi => 0.9,
        ReadMode::Sr => return 1.0,
    };
    crate::math::sample_lognormal(rng, -0.5 * sigma * sigma, sigma)
}

const fn substitute_base(base: u8, choice: u8) -> u8 {
    match (base, choice % 3) {
        (b'A', 0) | (b'G' | b'T', 1) => b'C',
        (b'A', 1) | (b'C', 0) | (b'T', 2) => b'G',
        (b'A' | b'C', _) | (b'G', 2) => b'T',
        _ => b'A',
    }
}

#[cfg(test)]
#[path = "read_gen_tests.rs"]
mod tests;
