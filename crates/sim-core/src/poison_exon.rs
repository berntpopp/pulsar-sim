//! `poison_exon`: a cassette exon whose inclusion creates an NMD-triggering premature stop codon.
//!
//! Model (`docs/RESEARCH.md`, NMD and allelic imbalance): the exon is spliced into every annotated
//! isoform of the gene with an intron that contains it, at pre-NMD inclusion `Psi_h` per haplotype
//! (share `Psi_h` of each isoform moves onto its inclusion copy, as for structural events). An
//! inclusion copy whose first in-frame stop (frame = the isoform's longest ATG ORF) is a new PTC more
//! than 55 nt upstream of its last exon junction (Lindeboom rule, [`is_nmd_target`]) survives NMD with
//! `r` (`1` under `nmd_inhibition`). Observed inclusion is then `Psi r / (Psi r + 1 - Psi)` and the
//! isoform family's molecules scale by `1 - Psi (1 - r)` (`gene_scale_h*` in truth: length-weighted). Copies without such a PTC escape NMD
//! (`r = 1`, counted in `nmd_targets`); an exon that triggers NMD in no isoform is rejected.

use crate::config::{SimConfig, SimError};
use crate::event_apply::{alt_base, base_row, causal_snv, chrom_seq};
use crate::event_ops::{
    bad, exon_genomic_idx, exons_valid, genomic_to_spliced, is_nmd_target, resolve_tx,
    spliced_to_genomic, transition,
};
use crate::event_siblings::derive_edited;
use crate::events::{EventOutcome, EventSpec};
use crate::expression::effective_length;
use crate::genome::{Exon, ReferenceData, SpliceEventKind, Strand, Transcript};
use crate::haplotype::PhasedVariant;

/// Observed (post-NMD) inclusion of an exon spliced in at `psi` whose isoform survives with `r`.
pub(crate) fn observed_psi(psi: f64, r: f64) -> f64 {
    let denom = psi.mul_add(r, 1.0 - psi);
    if denom > 0.0 { psi * r / denom } else { 0.0 }
}

/// Poison exon interval: exon `exon` of the target isoform, or `start`..=`end` (1-based).
fn poison_interval(spec: &EventSpec, parent: &Transcript) -> Result<Exon, SimError> {
    match (spec.exon, spec.start, spec.end) {
        (Some(k), None, None) => exon_genomic_idx(parent, k)
            .map(|g| parent.exons[g])
            .ok_or_else(|| bad(spec, "exon out of range")),
        (None, Some(s), Some(e)) if s >= 1 && e >= s => Ok(Exon {
            start_0b: s - 1,
            end_0b: e,
        }),
        _ => Err(bad(spec, "needs `exon` or 1 <= start <= end (not both)")),
    }
}

/// `exons` with `pe` spliced in, if it lies inside an intron (>= 20 bp from both exons).
fn with_exon(exons: &[Exon], pe: Exon) -> Option<Vec<Exon>> {
    let at = exons.partition_point(|e| e.start_0b < pe.start_0b);
    if at == 0 || at == exons.len() {
        return None;
    }
    let mut v = exons.to_vec();
    v.insert(at, pe);
    exons_valid(&v).then_some(v)
}

/// Spliced transcript sequence, 5'->3', uppercase.
fn spliced_seq(tx: &Transcript, seq: &[u8]) -> Option<Vec<u8>> {
    let mut out = Vec::with_capacity(tx.spliced_len());
    for e in &tx.exons {
        out.extend_from_slice(seq.get(e.start_0b..e.end_0b)?);
    }
    out.make_ascii_uppercase();
    if tx.strand == Strand::Minus {
        out.reverse();
        for b in &mut out {
            *b = match *b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                x => x,
            };
        }
    }
    Some(out)
}

fn is_stop(c: &[u8]) -> bool {
    matches!(c, b"TAA" | b"TAG" | b"TGA")
}

/// First stop codon at or after `from`, in `from`'s frame.
fn first_stop(s: &[u8], from: usize) -> Option<usize> {
    (from..s.len().saturating_sub(2))
        .step_by(3)
        .find(|&i| is_stop(&s[i..i + 3]))
}

/// Longest `ATG..stop` ORF as `(ATG offset, stop offset)`.
fn longest_orf(s: &[u8]) -> Option<(usize, usize)> {
    let mut best: Option<(usize, usize)> = None;
    for frame in 0..3 {
        let mut i = frame;
        while let Some(atg) = (i..s.len().saturating_sub(2))
            .step_by(3)
            .find(|&j| &s[j..j + 3] == b"ATG")
        {
            let Some(stop) = first_stop(s, atg) else {
                break;
            };
            if best.is_none_or(|(a, b)| stop - atg > b - a) {
                best = Some((atg, stop));
            }
            i = stop + 3;
        }
    }
    best
}

/// Genomic first base of the new NMD-triggering PTC in `incl`, the copy of `tx` with the exon.
fn nmd_ptc(tx: &Transcript, incl: &Transcript, seq: &[u8]) -> Option<usize> {
    let (atg, stop) = longest_orf(&spliced_seq(tx, seq)?)?;
    let normal_stop = spliced_to_genomic(tx, stop)?;
    let start = genomic_to_spliced(incl, spliced_to_genomic(tx, atg)?)?;
    let ptc = spliced_to_genomic(incl, first_stop(&spliced_seq(incl, seq)?, start)?)?;
    (ptc != normal_stop && is_nmd_target(incl, ptc)).then_some(ptc)
}

/// Annotated isoforms of `gene` that splice across `pe`: `(index, exons with pe, NMD PTC)`.
fn inclusion_targets(
    reference: &ReferenceData,
    gene: &str,
    pe: Exon,
    seq: &[u8],
) -> Vec<(usize, Vec<Exon>, Option<usize>)> {
    reference
        .transcripts
        .iter()
        .enumerate()
        .filter(|(_, t)| {
            t.gene_id == gene && t.is_annotated && t.event_kind == SpliceEventKind::Annotated
        })
        .filter_map(|(i, t)| {
            let exons = with_exon(&t.exons, pe)?;
            let incl = Transcript {
                exons: exons.clone(),
                ..t.clone()
            };
            Some((i, exons, nmd_ptc(t, &incl, seq)))
        })
        .collect()
}

/// Optional causal SNV at `pos` (1-based) on `haplotype` (default 1).
fn causal_variant(
    spec: &EventSpec,
    chrom: &str,
    seq: &[u8],
) -> Result<Option<PhasedVariant>, SimError> {
    let Some(p) = spec.pos else {
        return Ok(None);
    };
    let pos = p
        .checked_sub(1)
        .ok_or_else(|| bad(spec, "pos is 1-based"))?;
    let ref_b = *seq
        .get(pos)
        .ok_or_else(|| bad(spec, "variant off chromosome"))?;
    let alt = alt_base(spec, ref_b)?.unwrap_or_else(|| transition(ref_b));
    let hap = spec.haplotype.unwrap_or(1);
    Ok(Some(causal_snv(spec, chrom, pos, (ref_b, alt), hap)))
}

/// Model expectations before the event moves any share: observed psi among NMD-target families and
/// the gene's expected sampled-unit scale per haplotype. Units are weighted by [`effective_length`], as
/// the sampler weights them (short-read fragments; 1 per molecule for ONT), so a long NMD-target isoform
/// costs the gene more fragments than molecules; the copy's own length (+ exon) is included.
fn model_params(
    cfg: &SimConfig,
    reference: &ReferenceData,
    gene: &str,
    targets: &[(usize, Vec<Exon>, Option<usize>)],
    (p1, p2, r): (f64, f64, f64),
) -> String {
    let len = |t: &Transcript| effective_length(t, cfg);
    let live =
        |t: &Transcript| t.baseline_psi > 0.0 && t.event_kind != SpliceEventKind::CrypticPseudoexon;
    let base = reference
        .transcripts
        .iter()
        .filter(|t| t.gene_id == gene && live(t))
        .fold((0.0, 0.0), |a, t| {
            (a.0 + t.psi_h1 * len(t), a.1 + t.psi_h2 * len(t))
        });
    let mut delta = (0.0, 0.0);
    for (i, exons, ptc) in targets {
        let t = &reference.transcripts[*i];
        if live(t) {
            let incl = Transcript {
                exons: exons.clone(),
                ..t.clone()
            };
            let d = if ptc.is_some() { r } else { 1.0 }.mul_add(len(&incl), -len(t));
            delta = (delta.0 + t.psi_h1 * p1 * d, delta.1 + t.psi_h2 * p2 * d);
        }
    }
    let scale = |d: f64, b: f64| if b > 0.0 { 1.0 + d / b } else { 1.0 };
    format!(
        "psi_obs_h1={:.4};psi_obs_h2={:.4};gene_scale_h1={:.4};gene_scale_h2={:.4};nmd_targets={}/{}",
        observed_psi(p1, r),
        observed_psi(p2, r),
        scale(delta.0, base.0),
        scale(delta.1, base.1),
        targets.iter().filter(|t| t.2.is_some()).count(),
        targets.len()
    )
}

const NO_PTC: &str = "inclusion creates no PTC > 55 nt upstream of the last exon junction in any \
    isoform splicing across it (in frame, after the stop codon, or no isoform skips it); use \
    exon_skip / sqtl for a cassette exon that escapes NMD";

pub(crate) fn poison_exon_event(
    cfg: &SimConfig,
    spec: &EventSpec,
    reference: &mut ReferenceData,
    out: &mut EventOutcome,
) -> Result<(), SimError> {
    let parent = reference.transcripts[resolve_tx(reference, spec)?].clone();
    let pe = poison_interval(spec, &parent)?;
    let (Some(p1), Some(p2)) = (spec.psi_h1.or(spec.psi), spec.psi_h2.or(spec.psi)) else {
        return Err(bad(spec, "needs psi, or psi_h1 and psi_h2"));
    };
    let r = if cfg.nmd_inhibition {
        1.0
    } else {
        spec.nmd_escape.unwrap_or(0.25)
    };
    let seq = chrom_seq(reference, spec, &parent.chrom)?;
    let targets = inclusion_targets(reference, &parent.gene_id, pe, seq);
    let ptc = targets
        .iter()
        .find_map(|t| t.2)
        .ok_or_else(|| bad(spec, NO_PTC))?;
    let causal = causal_variant(spec, &parent.chrom, seq)?;
    let annotated = reference
        .transcripts
        .iter()
        .any(|t| t.gene_id == parent.gene_id && t.is_annotated && t.exons.contains(&pe));
    let model = model_params(cfg, reference, &parent.gene_id, &targets, (p1, p2, r));
    let mut ids = Vec::with_capacity(targets.len());
    for (i, exons, t_ptc) in targets {
        let edit = (i, exons);
        ids.push(derive_edited(
            reference,
            edit,
            spec,
            SpliceEventKind::PoisonExon,
            (p1, p2),
        )?);
        if let (Some(_), Some(copy)) = (t_ptc, reference.transcripts.last_mut()) {
            copy.nmd_survival *= r;
        }
    }
    let params = format!(
        "exon_1b={}-{};annotated_exon={annotated};psi_h1={p1:.4};psi_h2={p2:.4};nmd_escape={r:.4};\
         {model};ptc_pos_1b={}{}",
        pe.start_0b + 1,
        pe.end_0b,
        ptc + 1,
        causal
            .as_ref()
            .map_or_else(String::new, |v| format!(";causal_pos_1b={}", v.pos_0b + 1))
    );
    let mut row = base_row(spec, &parent, (pe.start_0b, pe.end_0b), params);
    row.event_tx_ids = ids;
    row.expected_psi = Some((p1, p2));
    if let Some(v) = causal {
        row.haplotype = spec.haplotype.unwrap_or(1);
        out.causal.push(v);
    }
    out.truth.push(row);
    Ok(())
}

#[cfg(test)]
#[path = "poison_exon_tests.rs"]
mod tests;
