//! Lift reads sequenced on a fusion's virtual contig back to the genome: every read becomes one
//! verified record per partner it touches (longest = primary, rest supplementary `0x800` with
//! `SA:Z`), and mate fields are rewritten to the mates' primary records.

use std::cmp::Reverse;

use crate::cigar::{
    AlignmentMeta, CigarOp, ReadBaseStep, TruthAlignment, compose_and_verify_alignment,
    format_cigar,
};
use crate::config::SimError;
use crate::fusion::FusionModel;
use crate::genome::Strand;
use crate::library::complement;
use crate::read_gen::MoleculeResult;

/// Genome-ordered read steps of a (virtual) alignment, soft clips flagged.
fn virtual_steps(aln: &TruthAlignment) -> Vec<ReadBaseStep> {
    let mut out = Vec::with_capacity(aln.seq.len());
    let (mut r, mut q) = (aln.pos_0b, 0usize);
    let mut push = |q: usize, ref_pos_0b: Option<usize>, is_soft_clip: bool| {
        out.push(ReadBaseStep {
            ref_pos_0b,
            base: aln.seq[q],
            qual: aln.qual[q],
            is_soft_clip,
        });
    };
    for &op in &aln.cigar {
        match op {
            CigarOp::M(n) => {
                (0..n).for_each(|k| push(q + k, Some(r + k), false));
                (r, q) = (r + n, q + n);
            }
            CigarOp::I(n) | CigarOp::S(n) => {
                (0..n).for_each(|k| push(q + k, None, matches!(op, CigarOp::S(_))));
                q += n;
            }
            CigarOp::D(n) | CigarOp::N(n) => r += n,
        }
    }
    out
}

/// One verified record per touched partner; the record with most aligned bases first (ties: 5').
pub(crate) fn lift_read<'a>(
    model: &FusionModel,
    seq_of: &dyn Fn(&str) -> Option<&'a [u8]>,
    aln: &TruthAlignment,
) -> Result<Vec<TruthAlignment>, SimError> {
    let steps = virtual_steps(aln);
    let mut segs = Vec::with_capacity(2);
    for (pi, part) in model.parts.iter().enumerate() {
        let in_part = |s: &ReadBaseStep| s.ref_pos_0b.is_some_and(|v| model.part_of(v) == pi);
        let aligned = steps.iter().filter(|s| in_part(s)).count();
        if aligned == 0 {
            continue;
        }
        let mut own: Vec<ReadBaseStep> = steps
            .iter()
            .map(|s| match s.ref_pos_0b {
                Some(v) if model.part_of(v) == pi => ReadBaseStep {
                    ref_pos_0b: Some(part.to_genomic(v)),
                    ..*s
                },
                Some(_) => ReadBaseStep {
                    ref_pos_0b: None,
                    is_soft_clip: true,
                    ..*s
                },
                None => *s,
            })
            .collect();
        let flip = part.tx.strand == Strand::Minus;
        if flip {
            own.reverse();
            for s in &mut own {
                s.base = complement(s.base);
            }
        }
        let chrom = &part.tx.chrom;
        let seq = seq_of(chrom)
            .ok_or_else(|| SimError::InvalidInput(format!("missing chrom {chrom}")))?;
        let meta = AlignmentMeta {
            qname: aln.qname.clone(),
            flag: aln.flag ^ if flip { 0x10 } else { 0 },
            chrom: chrom.clone(),
            rnext: aln.rnext.clone(),
            pnext_0b: None,
            tlen: 0,
            xs_strand: part.tx.strand,
            hp: aln.hp,
            ps: aln.ps,
            tx_id: aln.tx_id.clone(),
            gene_id: part.tx.gene_id.clone(),
        };
        segs.push((
            aligned,
            compose_and_verify_alignment(&own, seq, &part.tx.exons, meta)?,
        ));
    }
    segs.sort_by_key(|(n, _)| Reverse(*n));
    let mut out: Vec<TruthAlignment> = segs.into_iter().map(|(_, a)| a).collect();
    out.iter_mut().skip(1).for_each(|a| a.flag |= 0x800);
    set_sa(&mut out);
    Ok(out)
}

/// `SA:Z` of each record: the read's other records.
fn set_sa(recs: &mut [TruthAlignment]) {
    if recs.len() < 2 {
        return;
    }
    let tags: Vec<String> = recs
        .iter()
        .map(|a| {
            let strand = if a.flag & 0x10 == 0 { '+' } else { '-' };
            let cigar = format_cigar(&a.cigar);
            format!(
                "{},{},{strand},{cigar},{},{};",
                a.chrom,
                a.pos_0b + 1,
                a.mapq,
                a.nm
            )
        })
        .collect();
    for (i, r) in recs.iter_mut().enumerate() {
        r.sa = tags
            .iter()
            .enumerate()
            .filter(|&(j, _)| j != i)
            .map(|(_, t)| t.as_str())
            .collect();
    }
}

/// Point each mate's records at the other mate's primary; a pair is proper (`0x2`, `TLEN`) only
/// when both primaries come from the same partner.
fn link_mates(reads: &mut [Vec<TruthAlignment>]) {
    let [m1, m2] = reads else { return };
    let (Some(p1), Some(p2)) = (m1.first().cloned(), m2.first().cloned()) else {
        return;
    };
    let same = p1.chrom == p2.chrom && p1.gene_id == p2.gene_id;
    let end = |a: &TruthAlignment| a.pos_0b + crate::cigar::cigar_ref_span(&a.cigar);
    let span = i32::try_from(end(&p1).max(end(&p2)) - p1.pos_0b.min(p2.pos_0b)).unwrap_or(0);
    let p1_left = p1.pos_0b <= p2.pos_0b;
    for (recs, mate, left) in [(m1, &p2, p1_left), (m2, &p1, !p1_left)] {
        for (k, r) in recs.iter_mut().enumerate() {
            let proper = same && r.flag & 0x2 != 0;
            r.rnext = if r.chrom == mate.chrom {
                String::from("=")
            } else {
                mate.chrom.clone()
            };
            r.pnext_0b = Some(mate.pos_0b);
            r.flag = (r.flag & !0x22)
                | if mate.flag & 0x10 != 0 { 0x20 } else { 0 }
                | if proper { 0x2 } else { 0 };
            r.tlen = match (k, same, left) {
                (0, true, true) => span,
                (0, true, false) => -span,
                _ => 0,
            };
        }
    }
}

/// Lift a molecule simulated on `model`'s virtual contig to genome records and truth row.
pub(crate) fn lift_molecule<'a>(
    model: &FusionModel,
    seq_of: &dyn Fn(&str) -> Option<&'a [u8]>,
    mut mol: MoleculeResult,
) -> Result<MoleculeResult, SimError> {
    let mut reads = mol
        .alns
        .iter()
        .map(|a| lift_read(model, seq_of, a))
        .collect::<Result<Vec<_>, _>>()?;
    link_mates(&mut reads);
    let row = &mut mol.row;
    row.strand = model.parts[0].tx.strand;
    if let Some(p) = reads.first().and_then(|r| r.first()) {
        row.chrom.clone_from(&p.chrom);
        (row.r1_pos_0b, row.r1_cigar, row.r1_nm) = (p.pos_0b, format_cigar(&p.cigar), p.nm);
    }
    if let Some(p) = reads.get(1).and_then(|r| r.first()) {
        (row.r2_pos_0b, row.r2_cigar, row.r2_nm) = (Some(p.pos_0b), format_cigar(&p.cigar), p.nm);
    }
    mol.alns = reads.into_iter().flatten().collect();
    Ok(mol)
}

/// `(split reads, spanning pair)` of a lifted fusion molecule's records.
pub(crate) fn support(alns: &[TruthAlignment]) -> (usize, usize) {
    let split = alns.iter().filter(|a| a.flag & 0x800 != 0).count();
    let mut primaries = alns.iter().filter(|a| a.flag & 0x900 == 0);
    let spanning = match (primaries.next(), primaries.next()) {
        (Some(a), Some(b)) if split == 0 => usize::from(a.gene_id != b.gene_id),
        _ => 0,
    };
    (split, spanning)
}
