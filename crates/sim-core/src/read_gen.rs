//! Shared read/truth record types and per-read sequencing helpers (errors, quality, poly(A)).

use rand::Rng;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::cigar::{AlignmentMeta, ReadBaseStep, TruthAlignment, format_cigar};
use crate::config::{ReadMode, SimConfig, SimError};
use crate::engine::{RunPlan, RunTruth};
use crate::events::{DogTruth, EventTruth};
use crate::genome::{ReferenceData, SpliceEventKind, Strand, Transcript};
use crate::haplotype::{
    AsjTruth, DifferentialGeneTruth, GeneAseTruth, Haplotype, JunctionTruth, PhasedVariant,
    RnaEditingSite, SpliceOutlierTruth, TxBase, build_haplotype_transcript,
};
use crate::math::{
    f64_to_usize, sample_drna_truncation_fraction, sample_empirical_indel_len, sample_lognormal,
    sample_phred_ascii, sample_polya_len, usize_to_f64,
};
use crate::molecules::trace_gc_fraction;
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

pub(crate) fn prepare_transcripts(
    reference: &ReferenceData,
    sites: (&[PhasedVariant], &[RnaEditingSite], &SiteIndex),
) -> Result<Vec<PreparedTx>, SimError> {
    let prepared: Vec<Option<PreparedTx>> = reference
        .transcripts
        .par_iter()
        .enumerate()
        .map(|(idx, tx)| {
            let seq = reference.chrom_seq(&tx.chrom)?;
            let h1 = build_haplotype_transcript(tx, seq, Haplotype::H1, sites);
            let h2_len = build_haplotype_transcript(tx, seq, Haplotype::H2, sites).len();
            (h1.len() >= 40 && h2_len >= 40).then(|| PreparedTx {
                tx: tx.clone(),
                hap_prob_h1: 0.5,
                phase_set: u32::try_from(idx.div_euclid(2) + 1).unwrap_or(1),
                gc_frac: trace_gc_fraction(&h1),
                dog_decay_len: None,
            })
        })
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
    meta: (Haplotype, usize, u16),
) -> TruthReadRow {
    let (first_aln, second_aln) = mate_pair;
    let (hap, edited_loci_count, trunc_permille) = meta;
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
    }
}

pub(crate) fn select_long_read_span<R: Rng + ?Sized>(
    rng: &mut R,
    mode: ReadMode,
    tx_len: usize,
    strand: Strand,
) -> (usize, usize, u16) {
    if mode == ReadMode::OntDrna {
        let trunc_frac = sample_drna_truncation_fraction(rng);
        let keep_len = f64_to_usize((1.0 - trunc_frac) * usize_to_f64(tx_len)).clamp(60, tx_len);
        let actual_trunc = 1.0 - (usize_to_f64(keep_len) / usize_to_f64(tx_len));
        let permille = u16::try_from(f64_to_usize((actual_trunc * 1000.0).round())).unwrap_or(0);
        return match strand {
            Strand::Plus => (tx_len - keep_len, tx_len, permille),
            Strand::Minus => (0, keep_len, permille),
        };
    }
    let target = f64_to_usize(sample_lognormal(rng, 6.25, 0.25)).clamp(80, tx_len);
    let max_start = tx_len.saturating_sub(target);
    let start = if max_start == 0 {
        0
    } else {
        rng.gen_range(0..=max_start)
    };
    (start, start + target, 0)
}

pub(crate) fn append_polya_soft_clip<R: Rng + ?Sized>(
    rng: &mut R,
    steps: &mut Vec<ReadBaseStep>,
    strand: Strand,
    mode: ReadMode,
) {
    let polya_len = sample_polya_len(rng).min(24);
    let qual = match mode {
        ReadMode::OntDrna | ReadMode::OntCdna => b'5',
        ReadMode::Sr | ReadMode::Hifi => b'I',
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

pub(crate) fn mutate_slice_to_steps<R: Rng + ?Sized>(
    rng: &mut R,
    cfg: &SimConfig,
    read: (&[TxBase], bool),
    editing_sites: &[RnaEditingSite],
    ed_hits: &mut Vec<(usize, bool)>,
) -> Vec<ReadBaseStep> {
    // `reverse`: the read is sequenced right-to-left in genome order, so cycle 0 is the last base.
    let (slice, reverse) = read;
    let mut out = Vec::with_capacity(slice.len() + 8);
    let total = slice.len();
    let mut skip_del = 0usize;
    for (idx, item) in slice.iter().enumerate() {
        if skip_del > 0 && idx + 3 < total && item.ref_pos_0b.is_some() {
            skip_del -= 1;
            continue;
        }
        let at_end = idx < 4 || idx + 6 >= total;
        let hp_mult = if is_homopolymer_context(slice, idx) {
            cfg.homopolymer_indel_multiplier
        } else {
            1.0
        };
        if !at_end && item.ref_pos_0b.is_some() && rng.gen_range(0.0..1.0) < cfg.del_rate * hp_mult
        {
            skip_del = sample_empirical_indel_len(rng) - 1;
            continue;
        }
        let mut base = item.base;
        if let Some(ed_idx) = item.editing_site_idx {
            let edited = rng.gen_range(0.0..1.0) < editing_sites[ed_idx].phi_truth;
            if edited {
                base = editing_sites[ed_idx].edited_base;
            }
            ed_hits.push((ed_idx, edited));
        }
        if rng.gen_range(0.0..1.0) < cfg.sub_rate {
            base = substitute_base(base, rng.gen_range(0..3));
        }
        let cycle = if reverse { total - 1 - idx } else { idx };
        let qual = sample_phred_ascii(rng, cfg.read_mode, cycle, total);
        out.push(ReadBaseStep {
            ref_pos_0b: item.ref_pos_0b,
            base,
            qual,
            is_soft_clip: false,
        });
        if !at_end && rng.gen_range(0.0..1.0) < cfg.ins_rate * hp_mult {
            let ins_len = sample_empirical_indel_len(rng);
            for _ in 0..ins_len {
                out.push(ReadBaseStep {
                    ref_pos_0b: None,
                    base,
                    qual,
                    is_soft_clip: false,
                });
            }
        }
    }
    if out.iter().all(|s| s.ref_pos_0b.is_none()) && !slice.is_empty() {
        out.push(ReadBaseStep {
            ref_pos_0b: slice[0].ref_pos_0b,
            base: slice[0].base,
            qual: b'I',
            is_soft_clip: false,
        });
    }
    out
}

fn is_homopolymer_context(slice: &[TxBase], idx: usize) -> bool {
    idx + 4 <= slice.len()
        && slice[idx + 1..idx + 4]
            .iter()
            .all(|t| t.base == slice[idx].base)
}

const fn substitute_base(base: u8, choice: u8) -> u8 {
    match (base, choice % 3) {
        (b'A', 0) | (b'G' | b'T', 1) => b'C',
        (b'A', 1) | (b'C', 0) | (b'T', 2) => b'G',
        (b'A' | b'C', _) | (b'G', 2) => b'T',
        _ => b'A',
    }
}
