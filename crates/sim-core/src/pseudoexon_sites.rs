//! Splice-site-aware pseudoexon placement and causal variant (donor-gain model).
//!
//! Deep-intronic pseudoexons are activated when a variant creates a splice site that pairs with a
//! pre-existing cryptic one (e.g. TIMMDC1 c.596+2146A>G creates a donor; Kremer et al. 2017).
//! Aligners only accept novel junctions with canonical motifs, so the carrier haplotype must
//! read `AG` before and `GT` after the pseudoexon (transcript orientation).

use crate::config::SimError;
use crate::event_ops::bad;
use crate::events::EventSpec;
use crate::genome::{Exon, Strand, Transcript};

/// Search radius (bp) around the requested pseudoexon ends when snapping to splice motifs.
const SNAP_RADIUS: usize = 60;
const MIN_LEN: usize = 30;
const MAX_LEN: usize = 350;

/// Requested pseudoexon interval: explicit `start`/`end`, else 79 bp in the longest intron.
pub(crate) fn pseudoexon_interval(spec: &EventSpec, parent: &Transcript) -> Result<Exon, SimError> {
    if let (Some(s), Some(e)) = (spec.start, spec.end) {
        if s == 0 || e < s {
            return Err(bad(spec, "need 1 <= start <= end"));
        }
        return Ok(Exon {
            start_0b: s - 1,
            end_0b: e,
        });
    }
    let (s, e) = parent
        .introns()
        .into_iter()
        .max_by_key(|&(s, e)| (e - s, std::cmp::Reverse(s)))
        .filter(|&(s, e)| e - s >= 400)
        .ok_or_else(|| {
            bad(
                spec,
                "no intron >= 400 bp for a default pseudoexon; give start/end",
            )
        })?;
    let mid = usize::midpoint(s, e);
    // 79 bp (not a multiple of 3): frameshifting TIMMDC1-like pseudoexon.
    Ok(Exon {
        start_0b: mid - 39,
        end_0b: mid + 40,
    })
}

/// Genomic positions and expected bases of the acceptor dinucleotide for an exon starting (in
/// transcript orientation) at boundary `b`.
fn acceptor_site(strand: Strand, b: usize) -> [(usize, u8); 2] {
    match strand {
        Strand::Plus => [(b.wrapping_sub(2), b'A'), (b.wrapping_sub(1), b'G')],
        Strand::Minus => [(b, b'C'), (b + 1, b'T')],
    }
}

/// Genomic positions and expected bases of the donor dinucleotide for an exon ending (in
/// transcript orientation) at boundary `b`.
fn donor_site(strand: Strand, b: usize) -> [(usize, u8); 2] {
    match strand {
        Strand::Plus => [(b, b'G'), (b + 1, b'T')],
        Strand::Minus => [(b.wrapping_sub(2), b'A'), (b.wrapping_sub(1), b'C')],
    }
}

fn mismatches(seq: &[u8], site: [(usize, u8); 2]) -> Option<Vec<(usize, u8)>> {
    site.iter()
        .map(|&(p, want)| seq.get(p).map(|&have| (p, want, have)))
        .collect::<Option<Vec<_>>>()
        .map(|v| {
            v.into_iter()
                .filter(|&(_, want, have)| !have.eq_ignore_ascii_case(&want))
                .map(|(p, want, _)| (p, want))
                .collect()
        })
}

/// Pseudoexon interval plus the causal SNV `(pos_0b, alt)` that makes both splice sites
/// canonical on the carrier haplotype. `None` when no placement exists within the radius.
#[must_use]
pub(crate) fn place_pseudoexon(
    tx: &Transcript,
    pe: Exon,
    seq: &[u8],
) -> Option<(Exon, (usize, u8))> {
    // Acceptor boundary = first transcribed base; donor boundary = one past the last.
    let (acc_b, don_b) = match tx.strand {
        Strand::Plus => (pe.start_0b, pe.end_0b),
        Strand::Minus => (pe.end_0b, pe.start_0b),
    };
    let acc = mismatches(seq, acceptor_site(tx.strand, acc_b))?;
    let don = mismatches(seq, donor_site(tx.strand, don_b))?;
    if acc.len() + don.len() <= 1 {
        let fix = acc.first().or(don.first()).copied();
        let snv = fix.unwrap_or_else(|| acceptor_site(tx.strand, acc_b)[1]);
        return Some((pe, snv));
    }
    let acc_new = nearest(acc_b, |b| {
        mismatches(seq, acceptor_site(tx.strand, b)).is_some_and(|m| m.is_empty())
    })?;
    let don_new = nearest(don_b, |b| {
        let len = acc_new.abs_diff(b);
        (MIN_LEN..=MAX_LEN).contains(&len)
            && same_side(tx.strand, acc_new, b)
            && mismatches(seq, donor_site(tx.strand, b)).is_some_and(|m| m.len() == 1)
    })?;
    let snv = mismatches(seq, donor_site(tx.strand, don_new))?
        .first()
        .copied()?;
    let exon = match tx.strand {
        Strand::Plus => Exon {
            start_0b: acc_new,
            end_0b: don_new,
        },
        Strand::Minus => Exon {
            start_0b: don_new,
            end_0b: acc_new,
        },
    };
    Some((exon, snv))
}

/// The donor must lie downstream of the acceptor in transcript orientation.
const fn same_side(strand: Strand, acc: usize, don: usize) -> bool {
    match strand {
        Strand::Plus => don > acc,
        Strand::Minus => don < acc,
    }
}

/// Closest boundary to `b` within `SNAP_RADIUS` satisfying `ok` (ties: upstream first).
fn nearest(b: usize, ok: impl Fn(usize) -> bool) -> Option<usize> {
    (0..=SNAP_RADIUS).find_map(|d| {
        [b.checked_sub(d), b.checked_add(d)]
            .into_iter()
            .flatten()
            .find(|&c| ok(c))
    })
}

/// Human-readable `params` fragment describing a snapped placement.
#[must_use]
pub(crate) fn snap_note(requested: Exon, placed: Exon) -> String {
    if requested == placed {
        String::new()
    } else {
        format!(
            ";requested_1b={}-{};snapped_to_splice_motifs=true",
            requested.start_0b + 1,
            requested.end_0b
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::genome::SpliceEventKind;

    fn tx(strand: Strand) -> Transcript {
        Transcript {
            tx_id: String::from("T"),
            gene_id: String::from("G"),
            chrom: String::from("c"),
            strand,
            exons: vec![
                Exon {
                    start_0b: 0,
                    end_0b: 10,
                },
                Exon {
                    start_0b: 990,
                    end_0b: 1000,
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

    fn apply(seq: &mut [u8], snv: (usize, u8)) {
        seq[snv.0] = snv.1;
    }

    #[test]
    fn carrier_haplotype_gets_canonical_ag_gt_on_both_strands() {
        for strand in [Strand::Plus, Strand::Minus] {
            let mut seq = vec![b'T'; 1000];
            // Cryptic acceptor and a 1-mismatch donor near (not at) the requested ends.
            let (acc, don) = match strand {
                Strand::Plus => ((480, *b"AG"), (571, *b"GA")),
                Strand::Minus => ((571, *b"CT"), (480, *b"AA")),
            };
            seq[acc.0..acc.0 + 2].copy_from_slice(&acc.1);
            seq[don.0..don.0 + 2].copy_from_slice(&don.1);
            let req = Exon {
                start_0b: 470,
                end_0b: 560,
            };
            let (pe, snv) = place_pseudoexon(&tx(strand), req, &seq).expect("placement");
            apply(&mut seq, snv);
            let (a_b, d_b) = match strand {
                Strand::Plus => (pe.start_0b, pe.end_0b),
                Strand::Minus => (pe.end_0b, pe.start_0b),
            };
            let ok = |site: [(usize, u8); 2]| site.iter().all(|&(p, c)| seq[p] == c);
            assert!(ok(acceptor_site(strand, a_b)), "{strand:?} acceptor");
            assert!(ok(donor_site(strand, d_b)), "{strand:?} donor");
            assert!((MIN_LEN..=MAX_LEN).contains(&pe.len()));
        }
    }

    #[test]
    fn near_canonical_request_is_kept_and_fixed_by_one_snv() {
        let mut seq = vec![b'T'; 1000];
        seq[468..470].copy_from_slice(b"AG");
        seq[560..562].copy_from_slice(b"GA");
        let req = Exon {
            start_0b: 470,
            end_0b: 560,
        };
        let (pe, snv) = place_pseudoexon(&tx(Strand::Plus), req, &seq).expect("placement");
        assert_eq!(pe, req);
        assert_eq!(snv, (561, b'T'));
    }
}
