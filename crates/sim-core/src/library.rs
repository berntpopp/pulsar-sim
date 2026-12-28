//! Library-prep orientation (strandedness, single/paired-end) and per-molecule read emission.

use rand::Rng;
use serde::{Deserialize, Serialize};

use crate::cigar::{ReadBaseStep, TruthAlignment, cigar_ref_span, compose_and_verify_alignment};
use crate::config::{ReadMode, ScenarioPreset, SimConfig, SimError};
use crate::genome::Strand;
use crate::haplotype::{RnaEditingSite, TxBase};
use crate::libprep::UmiLocation;
use crate::long_read::select_long_read_span;
use crate::math::{f64_to_usize, sample_lognormal};
use crate::molecules::{SampledMolecule, append_chimera_soft_clip, to_fastq_record};
use crate::quality::sample_quality_track;
use crate::read_gen::{
    FastqRecord, MoleculeResult, PreparedTx, ReadArtifact, append_polya_soft_clip,
    build_pair_truth_row, make_aln_meta, mutate_slice_to_steps,
};
use crate::trace_window::TraceView;

/// `TruSeq` R1 / R2 3' adapter sequences read when the insert is shorter than the read.
const TRUSEQ_R1_ADAPTER: &[u8] = b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCA";
const TRUSEQ_R2_ADAPTER: &[u8] = b"AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT";
/// Shortest sequenced insert (bases); shorter inserts than `read_len` read into the adapter.
const MIN_INSERT: usize = 35;

/// Library strand protocol relative to the transcript (`RSeQC`/`salmon` nomenclature).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "kebab-case")]
pub enum Strandedness {
    /// `dUTP` / `TruSeq Stranded` (`fr-firststrand`, salmon `ISR`): R1 antisense to the transcript.
    #[default]
    Reverse,
    /// Ligation / `fr-secondstrand` (salmon `ISF`), ONT dRNA, `PacBio` FLNC: R1 sense.
    Forward,
    /// Unstranded (`fr-unstranded`, ONT cDNA): read orientation is a fair coin per molecule.
    Unstranded,
}

impl Strandedness {
    /// Parse a CLI value (`reverse`, `forward`, `unstranded`).
    pub fn parse_str(raw: &str) -> Result<Self, SimError> {
        match raw.trim() {
            "reverse" | "fr-firststrand" | "isr" => Ok(Self::Reverse),
            "forward" | "fr-secondstrand" | "isf" => Ok(Self::Forward),
            "unstranded" | "fr-unstranded" | "iu" => Ok(Self::Unstranded),
            other => Err(SimError::InvalidInput(format!(
                "unknown strandedness '{other}', expected reverse|forward|unstranded"
            ))),
        }
    }

    /// Draw whether R1 (or the single long read) is sense to the transcript.
    ///
    /// `antisense_rate` is the dUTP second-strand leakage of `Reverse` libraries.
    pub fn read1_is_sense<R: Rng + ?Sized>(self, rng: &mut R, antisense_rate: f64) -> bool {
        match self {
            Self::Forward => true,
            Self::Reverse => antisense_rate > 0.0 && rng.gen_bool(antisense_rate.clamp(0.0, 1.0)),
            Self::Unstranded => rng.gen_bool(0.5),
        }
    }
}

/// Sequence one sampled molecule's full haplotype trace on the configured platform.
pub(crate) fn sequence_molecule<R: Rng + ?Sized>(
    rng: &mut R,
    cfg: &SimConfig,
    p_tx: &PreparedTx,
    chrom_seq: &[u8],
    ctx: (
        &SampledMolecule,
        &[TxBase],
        Option<&[TxBase]>,
        &[RnaEditingSite],
    ),
) -> Result<MoleculeResult, SimError> {
    if cfg.read_mode == ReadMode::Sr {
        let (mol, trace, _, editing_sites) = ctx;
        return sequence_short(rng, cfg, p_tx, chrom_seq, (mol, trace, editing_sites));
    }
    sequence_long(rng, cfg, p_tx, chrom_seq, ctx)
}

fn sequence_long<R: Rng + ?Sized>(
    rng: &mut R,
    cfg: &SimConfig,
    p_tx: &PreparedTx,
    chrom_seq: &[u8],
    ctx: (
        &SampledMolecule,
        &[TxBase],
        Option<&[TxBase]>,
        &[RnaEditingSite],
    ),
) -> Result<MoleculeResult, SimError> {
    let (mol, trace, partner_trace, editing_sites) = ctx;
    let qname = format!("{}:L{:06}", cfg.sample_id, mol.mol_idx + 1);
    let span = select_long_read_span(rng, cfg, trace, p_tx.tx.strand);
    let sense = cfg.strandedness.read1_is_sense(rng, 0.0);
    let is_rev = (p_tx.tx.strand == Strand::Minus) == sense;
    let mut ed_hits = Vec::new();
    let mut steps = mutate_slice_to_steps(
        rng,
        cfg,
        (&trace[span.start..span.end], is_rev, false),
        editing_sites,
        &mut ed_hits,
    );
    let mut artifact = span.artifact;
    if let Some(p_tr) = partner_trace {
        append_chimera_soft_clip(rng, &mut steps, p_tr, p_tx.tx.strand, cfg.read_mode);
        artifact = ReadArtifact::Chimera;
    } else if artifact == ReadArtifact::None {
        append_polya_soft_clip(rng, &mut steps, p_tx.tx.strand, cfg.read_mode);
    }
    let mut flag = if is_rev { 0x10 } else { 0 };
    if mol.is_pcr_duplicate {
        flag |= 0x400;
    }
    let meta = make_aln_meta(&qname, p_tx, mol.haplotype, (flag, "*", None, 0));
    let aln = compose_and_verify_alignment(&steps, chrom_seq, &p_tx.tx.exons, meta)?;
    let edited_cnt = ed_hits.iter().filter(|(_, e)| *e).count();
    let row = build_pair_truth_row(
        &qname,
        cfg,
        p_tx,
        (&aln, None),
        (mol.haplotype, edited_cnt, span.trunc_permille, artifact),
    );
    let use_uracil = cfg.uracil_alphabet && cfg.read_mode == ReadMode::OntDrna;
    let fq = to_fastq_record(&qname, &aln.seq, &aln.qual, is_rev, use_uracil);
    Ok(MoleculeResult {
        r1_fq: fq,
        r2_fq: None,
        alns: vec![aln],
        row,
        edited_site_hits: ed_hits,
    })
}

pub(crate) fn sequence_short<R: Rng + ?Sized, T: TraceView + ?Sized>(
    rng: &mut R,
    cfg: &SimConfig,
    p_tx: &PreparedTx,
    chrom_seq: &[u8],
    ctx: (&SampledMolecule, &T, &[RnaEditingSite]),
) -> Result<MoleculeResult, SimError> {
    let (mol, trace, editing_sites) = ctx;
    let frag = draw_fragment(rng, cfg, p_tx, mol, trace);
    let ctx = (mol, trace, editing_sites, frag);
    if mol.is_pcr_duplicate {
        // Same fragment as the original (its stream drew it), own sequencing errors.
        let mut own = crate::libprep::dup_seq_rng(cfg, mol.mol_idx);
        return sequence_fragment(&mut own, cfg, p_tx, chrom_seq, ctx);
    }
    sequence_fragment(rng, cfg, p_tx, chrom_seq, ctx)
}

/// Fragment `(start, end)` on the trace and whether R1 reads sense: a molecule-level draw that a
/// PCR duplicate shares with its original.
type Fragment = (usize, usize, bool);

fn draw_fragment<R: Rng + ?Sized, T: TraceView + ?Sized>(
    rng: &mut R,
    cfg: &SimConfig,
    p_tx: &PreparedTx,
    mol: &SampledMolecule,
    trace: &T,
) -> Fragment {
    let trace_len = trace.trace_len();
    if let Some(k) = mol.hotspot {
        let (start, len) = crate::loci::hotspot_fragment(cfg, &p_tx.tx.tx_id, trace_len, k);
        let r1_sense = cfg.strandedness.read1_is_sense(rng, cfg.antisense_rate);
        return (start, start + len, r1_sense);
    }
    let frag_len = draw_frag_len(rng, cfg, trace_len);
    let start_max = trace_len.saturating_sub(frag_len);
    let frag_start = (start_max * usize::from(mol.rel_start_permille)).div_euclid(1000);
    let r1_sense = cfg.strandedness.read1_is_sense(rng, cfg.antisense_rate);
    if !cfg.libprep.biases_fragments() {
        return (frag_start, (frag_start + frag_len).min(trace_len), r1_sense);
    }
    let r1_left = (p_tx.tx.strand == Strand::Plus) == r1_sense;
    let (start, len) =
        crate::libprep::resample_fragment(rng, cfg, trace, (frag_start, frag_len), r1_left);
    (start, (start + len).min(trace_len), r1_sense)
}

fn sequence_fragment<R: Rng + ?Sized, T: TraceView + ?Sized>(
    rng: &mut R,
    cfg: &SimConfig,
    p_tx: &PreparedTx,
    chrom_seq: &[u8],
    ctx: (&SampledMolecule, &T, &[RnaEditingSite], Fragment),
) -> Result<MoleculeResult, SimError> {
    let (mol, trace, editing_sites, (frag_start, frag_end, r1_sense)) = ctx;
    let umi = crate::libprep::read_umi(cfg, mol.origin_idx, mol.mol_idx);
    let qname = crate::libprep::sr_qname(cfg, mol.mol_idx, umi.as_ref().map(|u| u.1.as_str()));
    let rlen = cfg.read_len;
    let r1_left = (p_tx.tx.strand == Strand::Plus) == r1_sense;
    let ins = rlen.min(frag_end - frag_start);
    let artifact = if cfg.strandedness == Strandedness::Reverse && r1_sense {
        ReadArtifact::Antisense
    } else if ins < rlen {
        ReadArtifact::AdapterReadthrough
    } else {
        ReadArtifact::None
    };
    let mut ed_hits = Vec::new();
    let window = trace.bases(frag_start..frag_end);
    let frag = (&*window, editing_sites);
    let mut read = |rev: bool, mate2: bool, hits: &mut Vec<(usize, bool)>| {
        sequence_mate(rng, cfg, frag, (ins, rlen, rev, mate2), hits)
    };
    let mates = if cfg.paired {
        let left = read(false, !r1_left, &mut ed_hits);
        let right = read(true, r1_left, &mut ed_hits);
        (left, Some(right))
    } else {
        (read(!r1_left, false, &mut ed_hits), None)
    };
    let (alns, mut r1_fq, mut r2_fq) =
        emit_short_records(&qname, mates, chrom_seq, p_tx, (mol, cfg, r1_left))?;
    if let Some((_, read)) = umi.filter(|_| cfg.libprep.umi_location == UmiLocation::Comment) {
        for fq in std::iter::once(&mut r1_fq).chain(r2_fq.as_mut()) {
            fq.name = format!("{} RX:Z:{read}", fq.name);
        }
    }
    let edited_cnt = ed_hits.iter().filter(|(_, e)| *e).count();
    let row = build_pair_truth_row(
        &qname,
        cfg,
        p_tx,
        (&alns[0], alns.get(1)),
        (mol.haplotype, edited_cnt, 0, artifact),
    );
    Ok(MoleculeResult {
        r1_fq,
        r2_fq,
        alns,
        row,
        edited_site_hits: ed_hits,
    })
}

/// Template bases read past the insert end so deletions do not shorten a fixed-cycle read.
const INDEL_PAD: usize = 8;

/// One fixed-cycle mate of `rlen` bases from the fragment's start (or end, when `rev`): indels shift
/// the read along the template instead of changing its length; a short insert reads into adapter.
fn sequence_mate<R: Rng + ?Sized>(
    rng: &mut R,
    cfg: &SimConfig,
    frag: (&[TxBase], &[RnaEditingSite]),
    read: (usize, usize, bool, bool),
    hits: &mut Vec<(usize, bool)>,
) -> Vec<ReadBaseStep> {
    let ((trace, editing_sites), (ins, rlen, rev, mate2)) = (frag, read);
    let n = (ins + INDEL_PAD).min(trace.len());
    let window = if rev {
        &trace[trace.len() - n..]
    } else {
        &trace[..n]
    };
    let mut own = Vec::new();
    let mut steps = mutate_slice_to_steps(rng, cfg, (window, rev, mate2), editing_sites, &mut own);
    if steps.len() > ins {
        if rev {
            steps.drain(..steps.len() - ins);
        } else {
            steps.truncate(ins);
        }
    }
    hits.extend(own.into_iter().filter(|&(i, _)| {
        editing_sites
            .get(i)
            .is_some_and(|e| steps.iter().any(|s| s.ref_pos_0b == Some(e.pos_0b)))
    }));
    if steps.len() < rlen {
        append_adapter_readthrough(rng, cfg, &mut steps, (rlen, rev, mate2));
    }
    steps
}

type ShortRecords = (Vec<TruthAlignment>, FastqRecord, Option<FastqRecord>);

/// Compose and verify single-end or paired alignments and their FASTQ records.
fn emit_short_records(
    qname: &str,
    mates: (Vec<ReadBaseStep>, Option<Vec<ReadBaseStep>>),
    chrom_seq: &[u8],
    p_tx: &PreparedTx,
    spec: (&SampledMolecule, &SimConfig, bool),
) -> Result<ShortRecords, SimError> {
    let (mol, cfg, r1_left) = spec;
    let (first, second) = mates;
    if let Some(right) = second {
        let [r1, r2] = compose_pair(qname, (&first, &right), chrom_seq, p_tx, spec)?;
        let fq1 = to_fastq_record(qname, &r1.seq, &r1.qual, !r1_left, cfg.uracil_alphabet);
        let fq2 = to_fastq_record(qname, &r2.seq, &r2.qual, r1_left, cfg.uracil_alphabet);
        return Ok((vec![r1, r2], fq1, Some(fq2)));
    }
    let flag = (if r1_left { 0 } else { 0x10 }) | dup_flag(mol);
    let meta = make_aln_meta(qname, p_tx, mol.haplotype, (flag, "*", None, 0));
    let aln = compose_and_verify_alignment(&first, chrom_seq, &p_tx.tx.exons, meta)?;
    let fq = to_fastq_record(qname, &aln.seq, &aln.qual, !r1_left, cfg.uracil_alphabet);
    Ok((vec![aln], fq, None))
}

/// Log-normal insert length with arithmetic `frag_len_mean` / `frag_len_sd`, clamped to the trace.
pub(crate) fn draw_frag_len<R: Rng + ?Sized>(
    rng: &mut R,
    cfg: &SimConfig,
    trace_len: usize,
) -> usize {
    let m = cfg.frag_len_mean.max(1.0);
    let sigma2 = (1.0 + (cfg.frag_len_sd / m).powi(2)).ln();
    f64_to_usize(sample_lognormal(rng, m.ln() - 0.5 * sigma2, sigma2.sqrt()))
        .clamp(MIN_INSERT.min(trace_len), trace_len)
}

/// Soft-clip the `TruSeq` adapter (then poly-G on 2-colour chemistry, random bases otherwise) after
/// an insert shorter than the read, at the read's sequencing 3' end.
fn append_adapter_readthrough<R: Rng + ?Sized>(
    rng: &mut R,
    cfg: &SimConfig,
    steps: &mut Vec<ReadBaseStep>,
    read: (usize, bool, bool),
) {
    let (rlen, reverse, mate2) = read;
    let n = rlen.saturating_sub(steps.len());
    if n == 0 {
        return;
    }
    let track = sample_quality_track(rng, cfg, mate2, rlen);
    let adapter = if mate2 {
        TRUSEQ_R2_ADAPTER
    } else {
        TRUSEQ_R1_ADAPTER
    };
    let mut clip: Vec<ReadBaseStep> = (0..n)
        .map(|k| {
            let base = adapter.get(k).copied().unwrap_or_else(|| {
                if cfg.two_colour_chemistry {
                    b'G'
                } else {
                    b"ACGT"[rng.gen_range(0..4)]
                }
            });
            ReadBaseStep {
                ref_pos_0b: None,
                base: if reverse { complement(base) } else { base },
                qual: track[rlen - n + k],
                is_soft_clip: true,
            }
        })
        .collect();
    if reverse {
        clip.reverse();
        clip.append(steps);
        *steps = clip;
    } else {
        steps.extend(clip);
    }
}

pub(crate) const fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'T' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        other => other,
    }
}

const fn dup_flag(mol: &SampledMolecule) -> u16 {
    if mol.is_pcr_duplicate { 0x400 } else { 0 }
}

/// Compose a properly oriented FR pair; returns `[R1, R2]` with SAM flags, `PNEXT`, and `TLEN`.
fn compose_pair(
    qname: &str,
    mates: (&[ReadBaseStep], &[ReadBaseStep]),
    chrom_seq: &[u8],
    p_tx: &PreparedTx,
    spec: (&SampledMolecule, &SimConfig, bool),
) -> Result<[TruthAlignment; 2], SimError> {
    let (left_steps, right_steps) = mates;
    let (mol, cfg, r1_left) = spec;
    let first_ref = |s: &[ReadBaseStep]| s.iter().find_map(|b| b.ref_pos_0b).unwrap_or(0);
    let (l_pos, r_pos) = (first_ref(left_steps), first_ref(right_steps));
    let discordant =
        cfg.scenario == Some(ScenarioPreset::ShortDiscordantMates) && mol.mol_idx % 5 == 0;
    let base = 0x1 | if discordant { 0 } else { 0x2 } | dup_flag(mol);
    let (l_mate, r_mate) = if r1_left { (0x40, 0x80) } else { (0x80, 0x40) };
    let m_left = make_aln_meta(
        qname,
        p_tx,
        mol.haplotype,
        (base | 0x20 | l_mate, "=", Some(r_pos), 0),
    );
    let m_right = make_aln_meta(
        qname,
        p_tx,
        mol.haplotype,
        (base | 0x10 | r_mate, "=", Some(l_pos), 0),
    );
    let mut left = compose_and_verify_alignment(left_steps, chrom_seq, &p_tx.tx.exons, m_left)?;
    let mut right = compose_and_verify_alignment(right_steps, chrom_seq, &p_tx.tx.exons, m_right)?;
    let span_end = (right.pos_0b + cigar_ref_span(&right.cigar))
        .max(left.pos_0b + cigar_ref_span(&left.cigar));
    let tlen = i32::try_from(span_end.saturating_sub(left.pos_0b)).unwrap_or(i32::MAX);
    left.tlen = tlen;
    right.tlen = -tlen;
    Ok(if r1_left {
        [left, right]
    } else {
        [right, left]
    })
}

#[cfg(test)]
mod tests {
    use crate::config::{ReadMode, SimConfig};
    use crate::engine::simulate_run;
    use crate::genome::Strand;
    use crate::library::Strandedness;

    /// Fraction of R1 alignments whose read is sense to the source transcript.
    fn r1_sense_fraction(cfg: &SimConfig) -> f64 {
        let out = simulate_run(cfg, None, None).expect("sim");
        let r1: Vec<_> = out
            .alignments
            .iter()
            .filter(|a| a.flag & 0x80 == 0)
            .collect();
        let sense = r1
            .iter()
            .filter(|a| (a.flag & 0x10 == 0) == (a.xs_strand == Strand::Plus))
            .count();
        crate::math::usize_to_f64(sense) / crate::math::usize_to_f64(r1.len())
    }

    #[test]
    fn strandedness_and_single_end_orientation() {
        let mut cfg = SimConfig::for_mode(ReadMode::Sr);
        cfg.read_count = 400;
        cfg.antisense_rate = 0.0;
        assert!(r1_sense_fraction(&cfg) < 1e-9, "dUTP R1 must be antisense");
        cfg.antisense_rate = 0.05;
        cfg.read_count = 2000;
        let leak = r1_sense_fraction(&cfg);
        assert!((0.03..0.07).contains(&leak), "dUTP leakage fraction {leak}");
        cfg.read_count = 400;
        cfg.strandedness = Strandedness::Forward;
        assert!(r1_sense_fraction(&cfg) > 1.0 - 1e-9);
        cfg.strandedness = Strandedness::Unstranded;
        let f = r1_sense_fraction(&cfg);
        assert!((0.4..0.6).contains(&f), "unstranded sense fraction {f}");
        cfg.paired = false;
        let se = simulate_run(&cfg, None, None).expect("se");
        assert_eq!(se.r2_fastq.len(), 0);
        assert!(se.alignments.iter().all(|a| a.flag & 0x1 == 0));
        assert_eq!(se.alignments.len(), 400);
    }
}

#[cfg(test)]
mod platform_tests {
    use std::collections::HashMap;

    use crate::cigar::CigarOp;
    use crate::config::{ReadMode, SimConfig};
    use crate::engine::simulate_run;
    use crate::read_gen::ReadArtifact;

    #[test]
    fn sr_indels_shift_the_read_but_keep_its_cycle_count() {
        let mut cfg = SimConfig::for_mode(ReadMode::Sr);
        cfg.read_count = 300;
        cfg.read_len = 100;
        (cfg.ins_rate, cfg.del_rate) = (0.01, 0.01);
        let out = simulate_run(&cfg, None, None).expect("sim");
        let has =
            |pick: fn(&CigarOp) -> bool| out.alignments.iter().any(|a| a.cigar.iter().any(pick));
        assert!(has(|op| matches!(op, CigarOp::I(_))) && has(|op| matches!(op, CigarOp::D(_))));
        assert!(out.alignments.iter().all(|a| a.seq.len() == 100));
    }

    #[test]
    fn adapter_readthrough_only_when_insert_shorter_than_read() {
        let mut cfg = SimConfig::for_mode(ReadMode::Sr);
        cfg.read_count = 600;
        cfg.read_len = 100;
        cfg.frag_len_mean = 130.0;
        cfg.frag_len_sd = 60.0;
        cfg.antisense_rate = 0.0;
        // Insertions at a read end are legitimately soft-clipped, and a deletion near the end of an
        // insert barely longer than the read reads into adapter; exclude both.
        (cfg.ins_rate, cfg.del_rate) = (0.0, 0.0);
        cfg.synthetic_indel_count = 0;
        cfg.two_colour_chemistry = true;
        let out = simulate_run(&cfg, None, None).expect("sim");
        let art: HashMap<&str, ReadArtifact> = out
            .truth_reads
            .iter()
            .map(|r| (r.qname.as_str(), r.artifact))
            .collect();
        let mut n_adapter = 0;
        for a in &out.alignments {
            let clip: usize = a
                .cigar
                .iter()
                .map(|op| if let CigarOp::S(n) = *op { n } else { 0 })
                .sum();
            let is_rt = art[a.qname.as_str()] == ReadArtifact::AdapterReadthrough;
            assert_eq!(clip > 0, is_rt, "{} clip={clip}", a.qname);
            if is_rt {
                assert_eq!(a.seq.len(), 100);
                n_adapter += 1;
                let mut read: Vec<u8> = a.seq.clone();
                if a.flag & 0x10 != 0 {
                    read.reverse();
                    for b in &mut read {
                        *b = super::complement(*b);
                    }
                }
                let tail = &read[read.len() - clip..];
                assert!(tail.starts_with(&b"AGATCGGAAGAGC"[..clip.min(13)]));
                if clip > 40 {
                    assert!(tail[33..].iter().all(|&b| b == b'G'), "2-colour poly-G");
                }
            }
        }
        assert!(
            n_adapter > 20,
            "expected adapter read-through reads, got {n_adapter}"
        );
    }

    #[test]
    fn supports_2x250_and_long_read_artifacts() {
        let mut cfg = SimConfig::for_mode(ReadMode::Sr);
        cfg.read_len = 250;
        cfg.frag_len_mean = 500.0;
        cfg.frag_len_sd = 90.0;
        cfg.read_count = 60;
        let out = simulate_run(&cfg, None, None).expect("2x250");
        assert!(out.r1_fastq.iter().all(|r| r.seq.len() == 250));
        // Short transcripts (< 2 * read_len) keep fixed read_len via adapter read-through.
        let mut short_ref = crate::genome::build_synthetic_reference(&cfg);
        short_ref.transcripts.truncate(1);
        short_ref.transcripts[0].exons = vec![crate::genome::Exon {
            start_0b: 400,
            end_0b: 510,
        }];
        let mut short_cfg = SimConfig::for_mode(ReadMode::Sr);
        (short_cfg.read_len, short_cfg.read_count) = (150, 20);
        let short_out = simulate_run(&short_cfg, Some(short_ref), None).expect("short tx");
        assert!(short_out.r1_fastq.iter().all(|r| r.seq.len() == 150));
        let mut hifi = SimConfig::for_mode(ReadMode::Hifi);
        hifi.read_count = 200;
        hifi.chimera_rate = 0.1;
        hifi.kinnex_truncation_rate = 0.1;
        let run = simulate_run(&hifi, None, None).expect("kinnex");
        for kind in [ReadArtifact::Chimera, ReadArtifact::KinnexTruncated] {
            assert!(
                run.truth_reads.iter().any(|r| r.artifact == kind),
                "{kind:?}"
            );
        }
    }
}
