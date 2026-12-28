//! Reference-coordinate CIGAR composition, SAM alignment records, and mandatory self-verifier.

use std::fmt::Write as _;

use serde::{Deserialize, Serialize};

use crate::config::SimError;
use crate::genome::{Exon, Strand};

/// Standard reference-coordinate SAM/BAM CIGAR operation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum CigarOp {
    /// Alignment match or mismatch (`M`, consumes read and reference).
    M(usize),
    /// Insertion to the reference (`I`, consumes read only).
    I(usize),
    /// Deletion from the reference (`D`, consumes reference only).
    D(usize),
    /// Skipped splice intron region from the reference (`N`, consumes reference only).
    N(usize),
    /// Soft clip on the read (`S`, consumes read only).
    S(usize),
}

impl CigarOp {
    /// Operation length in bases.
    #[must_use]
    pub const fn len(self) -> usize {
        match self {
            Self::M(n) | Self::I(n) | Self::D(n) | Self::N(n) | Self::S(n) => n,
        }
    }

    /// Whether the operation has length zero.
    #[must_use]
    pub const fn is_empty(self) -> bool {
        self.len() == 0
    }

    /// Single-character SAM CIGAR code (`M`, `I`, `D`, `N`, `S`).
    #[must_use]
    pub const fn code(self) -> char {
        match self {
            Self::M(_) => 'M',
            Self::I(_) => 'I',
            Self::D(_) => 'D',
            Self::N(_) => 'N',
            Self::S(_) => 'S',
        }
    }

    /// BAM binary CIGAR op nibble (`0=M, 1=I, 2=D, 3=N, 4=S`).
    #[must_use]
    pub const fn bam_op_code(self) -> u32 {
        match self {
            Self::M(_) => 0,
            Self::I(_) => 1,
            Self::D(_) => 2,
            Self::N(_) => 3,
            Self::S(_) => 4,
        }
    }
}

/// Append a canonical SAM CIGAR string (e.g. `75M360N75M`, or `*` if empty) directly to `out`.
pub fn write_cigar(ops: &[CigarOp], out: &mut String) {
    if ops.is_empty() {
        out.push('*');
        return;
    }
    for op in ops {
        let _ = write!(out, "{}{}", op.len(), op.code());
    }
}

/// Format a slice of `CigarOp` into a canonical SAM CIGAR string (e.g. `75M360N75M`).
#[must_use]
pub fn format_cigar(ops: &[CigarOp]) -> String {
    if ops.is_empty() {
        return String::from("*");
    }
    let mut out = String::with_capacity(ops.len() * 4);
    write_cigar(ops, &mut out);
    out
}

/// Parse a SAM CIGAR string into `Vec<CigarOp>`.
pub fn parse_cigar(raw: &str) -> Result<Vec<CigarOp>, SimError> {
    if raw == "*" || raw.is_empty() {
        return Ok(Vec::new());
    }
    let mut ops = Vec::new();
    let mut num = 0usize;
    for ch in raw.chars() {
        if let Some(d) = ch.to_digit(10) {
            num = num * 10 + (d as usize);
        } else {
            if num == 0 {
                return Err(SimError::InvalidInput(format!("invalid CIGAR '{raw}'")));
            }
            match ch {
                'M' | '=' | 'X' => push_cigar_op(&mut ops, CigarOp::M(num)),
                'I' => push_cigar_op(&mut ops, CigarOp::I(num)),
                'D' => push_cigar_op(&mut ops, CigarOp::D(num)),
                'N' => push_cigar_op(&mut ops, CigarOp::N(num)),
                'S' => push_cigar_op(&mut ops, CigarOp::S(num)),
                'H' | 'P' => {}
                _ => {
                    return Err(SimError::InvalidInput(format!(
                        "unsupported CIGAR op '{ch}' in '{raw}'"
                    )));
                }
            }
            num = 0;
        }
    }
    if num != 0 {
        return Err(SimError::InvalidInput(format!(
            "trailing digits in CIGAR '{raw}'"
        )));
    }
    Ok(ops)
}

/// Compute the reference span (`M + D + N`) consumed by `ops`.
#[must_use]
pub fn cigar_ref_span(ops: &[CigarOp]) -> usize {
    ops.iter()
        .map(|op| match op {
            CigarOp::M(n) | CigarOp::D(n) | CigarOp::N(n) => *n,
            CigarOp::I(_) | CigarOp::S(_) => 0,
        })
        .sum()
}

/// Compute the query read length (`M + I + S`) consumed by `ops`.
#[must_use]
pub fn cigar_read_len(ops: &[CigarOp]) -> usize {
    ops.iter()
        .map(|op| match op {
            CigarOp::M(n) | CigarOp::I(n) | CigarOp::S(n) => *n,
            CigarOp::D(_) | CigarOp::N(_) => 0,
        })
        .sum()
}

/// Extract all spliced intron intervals `(intron_start_0b, intron_end_0b)` from `(pos_0b, ops)`.
#[must_use]
pub fn extract_cigar_introns(pos_0b: usize, ops: &[CigarOp]) -> Vec<(usize, usize)> {
    let mut introns = Vec::new();
    let mut curr = pos_0b;
    for &op in ops {
        match op {
            CigarOp::M(n) | CigarOp::D(n) => curr += n,
            CigarOp::N(n) => {
                introns.push((curr, curr + n));
                curr += n;
            }
            CigarOp::I(_) | CigarOp::S(_) => {}
        }
    }
    introns
}

/// Append a `CigarOp` to `ops`, merging adjacent operations of the same variant.
pub fn push_cigar_op(ops: &mut Vec<CigarOp>, next: CigarOp) {
    if next.is_empty() {
        return;
    }
    match (ops.last_mut(), next) {
        (Some(CigarOp::M(a)), CigarOp::M(b))
        | (Some(CigarOp::I(a)), CigarOp::I(b))
        | (Some(CigarOp::D(a)), CigarOp::D(b))
        | (Some(CigarOp::N(a)), CigarOp::N(b))
        | (Some(CigarOp::S(a)), CigarOp::S(b)) => *a += b,
        _ => ops.push(next),
    }
}

/// Single forward-oriented read nucleotide step before CIGAR assembly.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ReadBaseStep {
    /// 0-based reference position if aligned (`M`), or `None` if inserted (`I`) or soft-clipped (`S`).
    pub ref_pos_0b: Option<usize>,
    /// Emitted forward-strand nucleotide (`A`, `C`, `G`, `T`).
    pub base: u8,
    /// Phred+33 ASCII quality score (`'!'..='I'`).
    pub qual: u8,
    /// Whether this base is part of a 5' or 3' soft-clip (such as a poly(A) tail).
    pub is_soft_clip: bool,
}

/// Recorded base-level edit operation for deterministic sequence replay self-verification.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub enum ReplayEdit {
    /// Soft-clipped sequence (`S`).
    SoftClip(Vec<u8>),
    /// Reference match/mismatch segment (`M`) with explicit `(offset_in_seg, alt_base)` substitutions.
    Aligned {
        /// Segment length in bases.
        len: usize,
        /// Substitutions `(0-based offset within segment, emitted base)`.
        subs: Vec<(usize, u8)>,
    },
    /// Inserted bases (`I`) relative to the reference.
    Insertion(Vec<u8>),
    /// Deleted reference span (`D`).
    Deletion(usize),
    /// Spliced reference intron span (`N`).
    Intron(usize),
}

/// Reference-coordinate ground-truth SAM/BAM alignment record.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct TruthAlignment {
    /// Read query name (`QNAME`).
    pub qname: String,
    /// Bitwise SAM `FLAG`.
    pub flag: u16,
    /// Reference chromosome name (`RNAME`).
    pub chrom: String,
    /// 0-based inclusive leftmost reference coordinate (`POS - 1`).
    pub pos_0b: usize,
    /// Mapping quality (`MAPQ`, 60 for ground truth).
    pub mapq: u8,
    /// Reference-coordinate CIGAR operations.
    pub cigar: Vec<CigarOp>,
    /// Mate reference chromosome (`=` or `*`).
    pub rnext: String,
    /// 0-based mate coordinate (`None` if single-end or unmapped).
    pub pnext_0b: Option<usize>,
    /// Signed template length (`TLEN`).
    pub tlen: i32,
    /// Forward-strand SAM read sequence (`SEQ`, uppercase ASCII).
    pub seq: Vec<u8>,
    /// Phred+33 ASCII quality string (`QUAL`).
    pub qual: Vec<u8>,
    /// Edit distance to the reference (`NM:i`, mismatches + `I` + `D`, excluding `N` and `S`).
    pub nm: u32,
    /// Transcription strand tag (`XS:A:+` or `XS:A:-`).
    pub xs_strand: Strand,
    /// Haplotype tag (`HP:i:1` or `HP:i:2`).
    pub hp: u8,
    /// Phase set tag (`PS:i`).
    pub ps: u32,
    /// Source transcript ID for truth tracking.
    pub tx_id: String,
    /// Source gene ID for truth tracking.
    pub gene_id: String,
    /// Recorded edits used by the mandatory per-read invariant verifier.
    pub replay_edits: Vec<ReplayEdit>,
    /// `SA:Z` other segments of a chimeric (fusion) read (`rname,pos,strand,CIGAR,mapQ,NM;`...).
    #[serde(default)]
    pub sa: String,
}

/// Compose a `TruthAlignment` from forward-ordered `ReadBaseStep`s and run mandatory self-verification.
pub fn compose_and_verify_alignment(
    steps: &[ReadBaseStep],
    chrom_seq: &[u8],
    exons: &[Exon],
    meta: AlignmentMeta,
) -> Result<TruthAlignment, SimError> {
    let first_idx = steps
        .iter()
        .position(|s| !s.is_soft_clip && s.ref_pos_0b.is_some())
        .ok_or_else(|| SimError::UnanchoredRead(meta.qname.clone()))?;
    let last_idx = steps
        .iter()
        .rposition(|s| !s.is_soft_clip && s.ref_pos_0b.is_some())
        .unwrap_or(first_idx);
    let pos_0b = steps[first_idx].ref_pos_0b.unwrap_or(0);

    let mut cigar = Vec::new();
    let mut replay_edits = Vec::new();
    let mut nm = 0u32;

    if first_idx > 0 {
        let clip: Vec<u8> = steps[..first_idx].iter().map(|s| s.base).collect();
        push_cigar_op(&mut cigar, CigarOp::S(clip.len()));
        replay_edits.push(ReplayEdit::SoftClip(clip));
    }

    build_core_cigar_and_edits(
        &steps[first_idx..=last_idx],
        chrom_seq,
        exons,
        (&mut cigar, &mut replay_edits, &mut nm),
    );

    if last_idx + 1 < steps.len() {
        let clip: Vec<u8> = steps[last_idx + 1..].iter().map(|s| s.base).collect();
        push_cigar_op(&mut cigar, CigarOp::S(clip.len()));
        replay_edits.push(ReplayEdit::SoftClip(clip));
    }

    let aln = TruthAlignment {
        qname: meta.qname,
        flag: meta.flag,
        chrom: meta.chrom,
        pos_0b,
        mapq: 60,
        cigar,
        rnext: meta.rnext,
        pnext_0b: meta.pnext_0b,
        tlen: meta.tlen,
        seq: steps.iter().map(|s| s.base).collect(),
        qual: steps.iter().map(|s| s.qual).collect(),
        nm,
        xs_strand: meta.xs_strand,
        hp: meta.hp,
        ps: meta.ps,
        tx_id: meta.tx_id,
        gene_id: meta.gene_id,
        replay_edits,
        sa: String::new(),
    };
    verify_read_invariant(&aln, chrom_seq)?;
    Ok(aln)
}

/// Metadata bundle passed to `compose_and_verify_alignment` (`<= 5` params rule).
#[derive(Debug, Clone)]
pub struct AlignmentMeta {
    /// Read query name.
    pub qname: String,
    /// Bitwise SAM flag.
    pub flag: u16,
    /// Chromosome name.
    pub chrom: String,
    /// Mate chromosome string (`=` or `*`).
    pub rnext: String,
    /// Mate 0-based coordinate.
    pub pnext_0b: Option<usize>,
    /// Signed template length.
    pub tlen: i32,
    /// Transcript strand.
    pub xs_strand: Strand,
    /// Haplotype (`1` or `2`).
    pub hp: u8,
    /// Phase set ID.
    pub ps: u32,
    /// Transcript ID.
    pub tx_id: String,
    /// Gene ID.
    pub gene_id: String,
}

fn build_core_cigar_and_edits(
    core_steps: &[ReadBaseStep],
    chrom_seq: &[u8],
    exons: &[Exon],
    acc: (&mut Vec<CigarOp>, &mut Vec<ReplayEdit>, &mut u32),
) {
    let (cigar, edits, nm) = acc;
    let mut prev_ref: Option<usize> = None;
    for step in core_steps {
        let Some(curr_ref) = step.ref_pos_0b else {
            push_cigar_op(cigar, CigarOp::I(1));
            push_replay_insertion(edits, step.base);
            *nm += 1;
            continue;
        };
        if let Some(p_ref) = prev_ref
            && curr_ref > p_ref + 1
        {
            push_ref_gap(
                (p_ref + 1, curr_ref),
                exons,
                (&mut *cigar, &mut *edits, &mut *nm),
            );
        }
        push_cigar_op(cigar, CigarOp::M(1));
        let is_sub = chrom_seq.get(curr_ref).copied() != Some(step.base);
        if is_sub {
            *nm += 1;
        }
        push_replay_aligned(edits, step.base, is_sub);
        prev_ref = Some(curr_ref);
    }
}

/// Skipped reference bases `[from, to)` between two aligned read bases: `N` inside an annotated
/// intron, `D` elsewhere. Pushed one run per exon-boundary interval (intron membership is constant
/// between consecutive exon starts / ends), equal to pushing each base on its own.
fn push_ref_gap(
    (from, to): (usize, usize),
    exons: &[Exon],
    acc: (&mut Vec<CigarOp>, &mut Vec<ReplayEdit>, &mut u32),
) {
    let (cigar, edits, nm) = acc;
    let mut g = from;
    while g < to {
        let next = exons
            .iter()
            .flat_map(|e| [e.start_0b, e.end_0b])
            .filter(|&b| b > g)
            .min()
            .map_or(to, |b| b.min(to));
        let len = next - g;
        if is_in_intron(g, exons) {
            push_cigar_op(cigar, CigarOp::N(len));
            push_replay_intron(edits, len);
        } else {
            push_cigar_op(cigar, CigarOp::D(len));
            push_replay_deletion(edits, len);
            *nm += u32::try_from(len).unwrap_or(u32::MAX);
        }
        g = next;
    }
}

fn is_in_intron(pos_0b: usize, exons: &[Exon]) -> bool {
    exons
        .windows(2)
        .any(|w| pos_0b >= w[0].end_0b && pos_0b < w[1].start_0b)
}

fn push_replay_insertion(edits: &mut Vec<ReplayEdit>, base: u8) {
    if let Some(ReplayEdit::Insertion(buf)) = edits.last_mut() {
        buf.push(base);
    } else {
        edits.push(ReplayEdit::Insertion(vec![base]));
    }
}

fn push_replay_deletion(edits: &mut Vec<ReplayEdit>, count: usize) {
    if let Some(ReplayEdit::Deletion(n)) = edits.last_mut() {
        *n += count;
    } else {
        edits.push(ReplayEdit::Deletion(count));
    }
}

fn push_replay_intron(edits: &mut Vec<ReplayEdit>, count: usize) {
    if let Some(ReplayEdit::Intron(n)) = edits.last_mut() {
        *n += count;
    } else {
        edits.push(ReplayEdit::Intron(count));
    }
}

fn push_replay_aligned(edits: &mut Vec<ReplayEdit>, base: u8, is_sub: bool) {
    if let Some(ReplayEdit::Aligned { len, subs }) = edits.last_mut() {
        if is_sub {
            subs.push((*len, base));
        }
        *len += 1;
    } else {
        let subs = if is_sub { vec![(0, base)] } else { Vec::new() };
        edits.push(ReplayEdit::Aligned { len: 1, subs });
    }
}

/// Mandatory per-read invariant verifier (`ref_span == M+D+N`, `read_len == M+I+S`, exact sequence & `NM:i` replay).
pub fn verify_read_invariant(aln: &TruthAlignment, chrom_seq: &[u8]) -> Result<(), SimError> {
    let ref_span = cigar_ref_span(&aln.cigar);
    let r_len = cigar_read_len(&aln.cigar);
    if r_len != aln.seq.len() || aln.seq.len() != aln.qual.len() {
        return Err(SimError::InvariantViolation {
            qname: aln.qname.clone(),
            detail: format!(
                "read_len mismatch: cigar={r_len}, seq={}, qual={}",
                aln.seq.len(),
                aln.qual.len()
            ),
        });
    }
    if aln.pos_0b + ref_span > chrom_seq.len() {
        return Err(SimError::InvariantViolation {
            qname: aln.qname.clone(),
            detail: format!(
                "ref_span {} at {} exceeds chrom len {}",
                ref_span,
                aln.pos_0b,
                chrom_seq.len()
            ),
        });
    }
    replay_and_check_edits(aln, &chrom_seq[aln.pos_0b..aln.pos_0b + ref_span])
}

fn replay_and_check_edits(aln: &TruthAlignment, ref_slice: &[u8]) -> Result<(), SimError> {
    let mut reconstructed = Vec::with_capacity(aln.seq.len());
    let mut ref_cursor = 0usize;
    let mut replay_nm = 0u32;

    for edit in &aln.replay_edits {
        match edit {
            ReplayEdit::SoftClip(bytes) => reconstructed.extend_from_slice(bytes),
            ReplayEdit::Insertion(bytes) => {
                replay_nm += u32::try_from(bytes.len()).unwrap_or(0);
                reconstructed.extend_from_slice(bytes);
            }
            ReplayEdit::Deletion(len) => {
                replay_nm += u32::try_from(*len).unwrap_or(0);
                ref_cursor += *len;
            }
            ReplayEdit::Intron(len) => {
                ref_cursor += *len;
            }
            ReplayEdit::Aligned { len, subs } => {
                let start = reconstructed.len();
                reconstructed.extend_from_slice(&ref_slice[ref_cursor..ref_cursor + *len]);
                for &(offset, alt_b) in subs {
                    reconstructed[start + offset] = alt_b;
                    replay_nm += 1;
                }
                ref_cursor += *len;
            }
        }
    }
    if ref_cursor != ref_slice.len() || reconstructed != aln.seq || replay_nm != aln.nm {
        return Err(SimError::InvariantViolation {
            qname: aln.qname.clone(),
            detail: format!(
                "replay mismatch: ref_cursor={ref_cursor}/{}, seq_match={}, nm={replay_nm}/{}",
                ref_slice.len(),
                reconstructed == aln.seq,
                aln.nm
            ),
        });
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The original one-base-at-a-time gap loop (reference oracle for `push_ref_gap`).
    fn gap_per_base(
        from: usize,
        to: usize,
        exons: &[Exon],
    ) -> (Vec<CigarOp>, Vec<ReplayEdit>, u32) {
        let (mut cigar, mut edits, mut nm) = (Vec::new(), Vec::new(), 0);
        for g in from..to {
            if is_in_intron(g, exons) {
                push_cigar_op(&mut cigar, CigarOp::N(1));
                push_replay_intron(&mut edits, 1);
            } else {
                push_cigar_op(&mut cigar, CigarOp::D(1));
                push_replay_deletion(&mut edits, 1);
                nm += 1;
            }
        }
        (cigar, edits, nm)
    }

    #[test]
    fn run_length_gap_matches_per_base_loop() {
        let ex = |s, e| Exon {
            start_0b: s,
            end_0b: e,
        };
        let exons = [ex(10, 20), ex(30, 40), ex(45, 46), ex(60, 70)];
        for from in 0..75 {
            for to in from..80 {
                let (mut cigar, mut edits, mut nm) = (vec![CigarOp::M(3)], Vec::new(), 2);
                push_ref_gap((from, to), &exons, (&mut cigar, &mut edits, &mut nm));
                let (c, e, n) = gap_per_base(from, to, &exons);
                let mut want = vec![CigarOp::M(3)];
                for op in c {
                    push_cigar_op(&mut want, op);
                }
                assert_eq!((cigar, edits, nm), (want, e, n + 2), "gap {from}..{to}");
            }
        }
    }

    #[test]
    fn parse_cigar_drops_hard_clips_and_rejects_trailing_digits() {
        let ops = parse_cigar("10H50M2I5S20H").expect("valid");
        assert_eq!(ops, vec![CigarOp::M(50), CigarOp::I(2), CigarOp::S(5)]);
        assert_eq!(cigar_read_len(&ops), 57);
        assert!(parse_cigar("50M10").is_err());
    }
}
