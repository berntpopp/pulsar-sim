//! Library-prep orientation (strandedness, single/paired-end) and per-molecule read emission.

use rand::Rng;
use serde::{Deserialize, Serialize};

use crate::cigar::{ReadBaseStep, TruthAlignment, cigar_ref_span, compose_and_verify_alignment};
use crate::config::{ReadMode, ScenarioPreset, SimConfig, SimError};
use crate::genome::Strand;
use crate::haplotype::{RnaEditingSite, TxBase};
use crate::math::{f64_to_usize, sample_normal};
use crate::molecules::{SampledMolecule, append_chimera_soft_clip, to_fastq_record};
use crate::read_gen::{
    MoleculeResult, PreparedTx, append_polya_soft_clip, build_pair_truth_row, make_aln_meta,
    mutate_slice_to_steps, select_long_read_span,
};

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
    pub fn read1_is_sense<R: Rng + ?Sized>(self, rng: &mut R) -> bool {
        match self {
            Self::Forward => true,
            Self::Reverse => false,
            Self::Unstranded => rng.gen_bool(0.5),
        }
    }
}

/// Sequence one sampled molecule's haplotype trace on the configured platform.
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
    let (slice_start, slice_end, trunc_permille) =
        select_long_read_span(rng, cfg.read_mode, trace.len(), p_tx.tx.strand);
    let sense = cfg.strandedness.read1_is_sense(rng);
    let is_rev = (p_tx.tx.strand == Strand::Minus) == sense;
    let mut ed_hits = Vec::new();
    let mut steps = mutate_slice_to_steps(
        rng,
        cfg,
        (&trace[slice_start..slice_end], is_rev),
        editing_sites,
        &mut ed_hits,
    );
    if let Some(p_tr) = partner_trace {
        append_chimera_soft_clip(rng, &mut steps, p_tr, p_tx.tx.strand);
    } else {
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
        (mol.haplotype, edited_cnt, trunc_permille),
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

fn sequence_short<R: Rng + ?Sized>(
    rng: &mut R,
    cfg: &SimConfig,
    p_tx: &PreparedTx,
    chrom_seq: &[u8],
    ctx: (&SampledMolecule, &[TxBase], &[RnaEditingSite]),
) -> Result<MoleculeResult, SimError> {
    let (mol, trace, editing_sites) = ctx;
    let qname = format!("{}:R{:06}", cfg.sample_id, mol.mol_idx + 1);
    let rlen = cfg.read_len.min(trace.len().div_euclid(2).max(30));
    let frag_len = if mol.is_pcr_duplicate {
        f64_to_usize(cfg.frag_len_mean)
    } else {
        f64_to_usize(sample_normal(rng, cfg.frag_len_mean, cfg.frag_len_sd))
    }
    .clamp(rlen + 10, trace.len());
    let start_max = trace.len().saturating_sub(frag_len);
    let frag_start = (start_max * usize::from(mol.rel_start_permille)).div_euclid(1000);
    let frag_end = (frag_start + frag_len).min(trace.len());
    let r1_sense = cfg.strandedness.read1_is_sense(rng);
    let r1_left = (p_tx.tx.strand == Strand::Plus) == r1_sense;
    let mut ed_hits = Vec::new();
    let mut mutate = |s: usize, e: usize, rev: bool, hits: &mut Vec<(usize, bool)>| {
        mutate_slice_to_steps(rng, cfg, (&trace[s..e], rev), editing_sites, hits)
    };
    let (alns, r1_fq, r2_fq) = if cfg.paired {
        let left = mutate(frag_start, frag_start + rlen, false, &mut ed_hits);
        let right = mutate(frag_end - rlen, frag_end, true, &mut ed_hits);
        let pair = compose_pair(
            &qname,
            (&left, &right),
            chrom_seq,
            p_tx,
            (mol, cfg, r1_left),
        )?;
        let [r1, r2] = pair;
        let fq1 = to_fastq_record(&qname, &r1.seq, &r1.qual, !r1_left, cfg.uracil_alphabet);
        let fq2 = to_fastq_record(&qname, &r2.seq, &r2.qual, r1_left, cfg.uracil_alphabet);
        (vec![r1, r2], fq1, Some(fq2))
    } else {
        let (s, e) = if r1_left {
            (frag_start, frag_start + rlen)
        } else {
            (frag_end - rlen, frag_end)
        };
        let steps = mutate(s, e, !r1_left, &mut ed_hits);
        let flag = (if r1_left { 0 } else { 0x10 }) | dup_flag(mol);
        let meta = make_aln_meta(&qname, p_tx, mol.haplotype, (flag, "*", None, 0));
        let aln = compose_and_verify_alignment(&steps, chrom_seq, &p_tx.tx.exons, meta)?;
        let fq = to_fastq_record(&qname, &aln.seq, &aln.qual, !r1_left, cfg.uracil_alphabet);
        (vec![aln], fq, None)
    };
    let edited_cnt = ed_hits.iter().filter(|(_, e)| *e).count();
    let row = build_pair_truth_row(
        &qname,
        cfg,
        p_tx,
        (&alns[0], alns.get(1)),
        (mol.haplotype, edited_cnt, 0),
    );
    Ok(MoleculeResult {
        r1_fq,
        r2_fq,
        alns,
        row,
        edited_site_hits: ed_hits,
    })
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
        assert!(r1_sense_fraction(&cfg) < 1e-9, "dUTP R1 must be antisense");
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
