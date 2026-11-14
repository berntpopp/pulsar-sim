//! Transcript-structure helpers for spec-driven events: id resolution, transcript-order exon /
//! intron indexing, spliced <-> genomic coordinates, and the Lindeboom 2016 NMD rule.

use crate::config::SimError;
use crate::events::EventSpec;
use crate::genome::{Exon, ReferenceData, SpliceEventKind, Strand, Transcript};

/// PTCs further than this many nt upstream of the last exon-exon junction trigger NMD
/// (Lindeboom et al. 2016 *Nat Genet* 48:1112, 50-55 nt EJC rule).
pub(crate) const NMD_EJC_DISTANCE_NT: usize = 55;

/// Minimum intron length accepted for any event-created junction.
const MIN_INTRON_LEN: usize = 20;

pub(crate) fn bad(spec: &EventSpec, msg: impl std::fmt::Display) -> SimError {
    SimError::InvalidInput(format!(
        "event '{}' ({}): {msg}",
        spec.id,
        spec.kind.as_str()
    ))
}

/// Longest annotated transcript of `gene` (ties: first in annotation order).
pub(crate) fn longest_tx(reference: &ReferenceData, gene: &str) -> Option<usize> {
    reference
        .transcripts
        .iter()
        .enumerate()
        .filter(|(_, t)| t.gene_id == gene && t.event_kind == SpliceEventKind::Annotated)
        .max_by(|a, b| {
            a.1.spliced_len()
                .cmp(&b.1.spliced_len())
                .then(b.0.cmp(&a.0))
        })
        .map(|(i, _)| i)
}

/// Resolve the target transcript: explicit `tx`, else the longest annotated isoform of `gene`.
pub(crate) fn resolve_tx(reference: &ReferenceData, spec: &EventSpec) -> Result<usize, SimError> {
    if let Some(id) = &spec.tx {
        let idx = reference
            .transcripts
            .iter()
            .position(|t| &t.tx_id == id)
            .ok_or_else(|| bad(spec, format!("transcript '{id}' not found")))?;
        if spec
            .gene
            .as_ref()
            .is_some_and(|g| *g != reference.transcripts[idx].gene_id)
        {
            return Err(bad(
                spec,
                format!("transcript '{id}' is not in the given gene"),
            ));
        }
        return Ok(idx);
    }
    let gene = spec
        .gene
        .as_deref()
        .ok_or_else(|| bad(spec, "needs `gene` or `tx`"))?;
    longest_tx(reference, gene).ok_or_else(|| bad(spec, format!("gene '{gene}' not found")))
}

/// Genomic (ascending) index of 1-based transcript-order exon `k`.
pub(crate) fn exon_genomic_idx(tx: &Transcript, k: usize) -> Option<usize> {
    let n = tx.exons.len();
    (1..=n).contains(&k).then(|| match tx.strand {
        Strand::Plus => k - 1,
        Strand::Minus => n - k,
    })
}

/// Genomic index of the exon left of 1-based transcript-order intron `i` (between exons `i`, `i+1`).
pub(crate) fn intron_left_idx(tx: &Transcript, i: usize) -> Option<usize> {
    let n = tx.exons.len();
    (1..n).contains(&i).then(|| match tx.strand {
        Strand::Plus => i - 1,
        Strand::Minus => n - 1 - i,
    })
}

pub(crate) fn tx_order(tx: &Transcript) -> Vec<Exon> {
    let mut v = tx.exons.clone();
    if tx.strand == Strand::Minus {
        v.reverse();
    }
    v
}

/// 0-based offset of genomic `pos` in the spliced transcript (5'->3'), if exonic.
pub(crate) fn genomic_to_spliced(tx: &Transcript, pos: usize) -> Option<usize> {
    let mut off = 0usize;
    for e in tx_order(tx) {
        if (e.start_0b..e.end_0b).contains(&pos) {
            return Some(
                off + match tx.strand {
                    Strand::Plus => pos - e.start_0b,
                    Strand::Minus => e.end_0b - 1 - pos,
                },
            );
        }
        off += e.len();
    }
    None
}

/// Genomic position of 0-based spliced offset `off` (5'->3').
pub(crate) fn spliced_to_genomic(tx: &Transcript, mut off: usize) -> Option<usize> {
    for e in tx_order(tx) {
        if off < e.len() {
            return Some(match tx.strand {
                Strand::Plus => e.start_0b + off,
                Strand::Minus => e.end_0b - 1 - off,
            });
        }
        off -= e.len();
    }
    None
}

/// Lindeboom rule: a PTC at genomic `pos` makes `tx` an NMD target iff it lies more than
/// [`NMD_EJC_DISTANCE_NT`] nt upstream of the last exon-exon junction.
pub(crate) fn is_nmd_target(tx: &Transcript, pos: usize) -> bool {
    let Some(off) = genomic_to_spliced(tx, pos) else {
        return false;
    };
    let last_exon = match tx.strand {
        Strand::Plus => tx.exons.last(),
        Strand::Minus => tx.exons.first(),
    };
    let last_ej = tx.spliced_len() - last_exon.map_or(0, |e| e.len());
    tx.exons.len() >= 2 && last_ej > off + NMD_EJC_DISTANCE_NT
}

/// Default PTC: one third into the spliced transcript, or, when that falls in the NMD-escaping
/// tail (last exon or within [`NMD_EJC_DISTANCE_NT`] nt of the last junction, e.g. a long 3' UTR),
/// the middle of the NMD-eligible part, so a defaulted `ptc_nmd` event always triggers NMD.
pub(crate) fn default_ptc_pos(tx: &Transcript) -> Option<usize> {
    let third = spliced_to_genomic(tx, tx.spliced_len().div_euclid(3))?;
    if is_nmd_target(tx, third) {
        return Some(third);
    }
    let last = match tx.strand {
        Strand::Plus => tx.exons.last(),
        Strand::Minus => tx.exons.first(),
    }?;
    let eligible = (tx.spliced_len() - last.len()).checked_sub(NMD_EJC_DISTANCE_NT + 1)?;
    spliced_to_genomic(tx, eligible.div_euclid(2))
}

/// Exons sorted, non-empty, and separated by introns of at least [`MIN_INTRON_LEN`] bp.
pub(crate) fn exons_valid(exons: &[Exon]) -> bool {
    exons.iter().all(|e| !e.is_empty())
        && exons
            .windows(2)
            .all(|w| w[1].start_0b >= w[0].end_0b + MIN_INTRON_LEN)
}

/// Transcript genomic span `[start, end)`.
pub(crate) fn tx_span(tx: &Transcript) -> (usize, usize) {
    (
        tx.exons.first().map_or(0, |e| e.start_0b),
        tx.exons.last().map_or(0, |e| e.end_0b),
    )
}

/// Union genomic span of every annotated transcript of `gene`.
pub(crate) fn gene_span(reference: &ReferenceData, gene: &str) -> Option<(usize, usize)> {
    reference
        .transcripts
        .iter()
        .filter(|t| t.gene_id == gene && t.event_kind == SpliceEventKind::Annotated)
        .map(tx_span)
        .reduce(|a, b| (a.0.min(b.0), a.1.max(b.1)))
}

/// Gene-level splicing weight mass `(sum psi_h1, sum psi_h2)` over non-cryptic expressed isoforms.
pub(crate) fn psi_mass(reference: &ReferenceData, gene: &str, skip_tx: Option<&str>) -> (f64, f64) {
    reference
        .transcripts
        .iter()
        .filter(|t| {
            t.gene_id == gene
                && t.baseline_psi > 0.0
                && t.event_kind != SpliceEventKind::CrypticPseudoexon
                && Some(t.tx_id.as_str()) != skip_tx
        })
        .fold((0.0, 0.0), |acc, t| (acc.0 + t.psi_h1, acc.1 + t.psi_h2))
}

/// Transition partner (`A<->G`, `C<->T`).
pub(crate) const fn transition(b: u8) -> u8 {
    match b {
        b'A' => b'G',
        b'G' => b'A',
        b'C' => b'T',
        _ => b'C',
    }
}

/// Nearest same-strand annotated gene strictly downstream of `gene` on its chromosome.
pub(crate) fn downstream_gene(reference: &ReferenceData, gene: &str) -> Option<String> {
    let up = reference.transcripts.iter().find(|t| t.gene_id == gene)?;
    let (up_start, up_end) = gene_span(reference, gene)?;
    reference
        .transcripts
        .iter()
        .filter(|t| {
            t.chrom == up.chrom
                && t.strand == up.strand
                && t.gene_id != gene
                && t.event_kind == SpliceEventKind::Annotated
        })
        .filter_map(|t| {
            let (s, e) = tx_span(t);
            match up.strand {
                Strand::Plus => (s >= up_end).then(|| (s - up_end, t)),
                Strand::Minus => (e <= up_start).then(|| (up_start - e, t)),
            }
        })
        .min_by(|a, b| a.0.cmp(&b.0).then(a.1.tx_id.cmp(&b.1.tx_id)))
        .map(|(_, t)| t.gene_id.clone())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tx(strand: Strand) -> Transcript {
        Transcript {
            tx_id: String::from("T"),
            gene_id: String::from("G"),
            chrom: String::from("c"),
            strand,
            exons: vec![
                Exon {
                    start_0b: 100,
                    end_0b: 200,
                },
                Exon {
                    start_0b: 300,
                    end_0b: 400,
                },
                Exon {
                    start_0b: 500,
                    end_0b: 560,
                },
            ],
            event_kind: SpliceEventKind::Annotated,
            baseline_psi: 1.0,
            psi_h1: 1.0,
            psi_h2: 1.0,
            nmd_survival: 1.0,
            hap_survival: (1.0, 1.0),
            is_annotated: true,
        }
    }

    #[test]
    fn transcript_order_indexing_and_lindeboom_rule() {
        let p = tx(Strand::Plus);
        let m = tx(Strand::Minus);
        assert_eq!(exon_genomic_idx(&p, 1), Some(0));
        assert_eq!(exon_genomic_idx(&m, 1), Some(2));
        assert_eq!(intron_left_idx(&m, 1), Some(1));
        assert_eq!(genomic_to_spliced(&p, 300), Some(100));
        assert_eq!(genomic_to_spliced(&m, 559), Some(0));
        for off in [0, 99, 150, 259] {
            assert_eq!(
                genomic_to_spliced(&m, spliced_to_genomic(&m, off).unwrap()),
                Some(off)
            );
        }
        // Plus: last EJ at spliced 200; 144 is 56 nt upstream (target), 145 is 55 nt (escape).
        assert!(is_nmd_target(&p, spliced_to_genomic(&p, 144).unwrap()));
        assert!(!is_nmd_target(&p, spliced_to_genomic(&p, 145).unwrap()));
        assert!(!is_nmd_target(&p, 520), "last-exon PTC escapes NMD");
    }

    #[test]
    fn default_ptc_avoids_the_nmd_escaping_tail() {
        // Long last exon (3' UTR): one third of the spliced length lands in it and escapes NMD.
        for strand in [Strand::Plus, Strand::Minus] {
            let mut t = tx(strand);
            let ex = |s, e| Exon {
                start_0b: s,
                end_0b: e,
            };
            t.exons = if strand == Strand::Plus {
                vec![ex(100, 200), ex(300, 400), ex(500, 2_500)]
            } else {
                vec![ex(100, 2_100), ex(2_200, 2_300), ex(2_400, 2_500)]
            };
            assert!(!is_nmd_target(&t, spliced_to_genomic(&t, 733).unwrap()));
            let pos = default_ptc_pos(&t).unwrap();
            assert!(
                is_nmd_target(&t, pos),
                "{strand:?} default PTC must trigger NMD"
            );
        }
        // Default already eligible: unchanged (one third of 260 = spliced 86).
        let p = tx(Strand::Plus);
        assert_eq!(default_ptc_pos(&p), spliced_to_genomic(&p, 86));
    }
}
