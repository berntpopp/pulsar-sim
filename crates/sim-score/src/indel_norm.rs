//! Representation-invariant VCF indel matching across homopolymers and tandem repeats.

use std::collections::HashMap;

use sim_core::PhasedVariant;

use crate::{f1_from_pr, usize_to_f64};

/// Maximum coordinate shift (bp) tolerated for cyclic-rotation equivalent indels in repeats.
const MAX_REPEAT_SHIFT_BP: usize = 32;

/// Indel matching invariant to VCF left/right normalization across homopolymers and tandem repeats:
/// shifting an indel left by 1 bp cyclically rotates its trimmed core string.
pub(crate) fn indel_subset_f1(truth: &[&PhasedVariant], cand: &[&PhasedVariant]) -> f64 {
    if truth.is_empty() && cand.is_empty() {
        return 1.0;
    }
    let mut by_chrom: HashMap<&str, Vec<(&PhasedVariant, bool)>> = HashMap::new();
    for &t in truth {
        by_chrom
            .entry(t.chrom.as_str())
            .or_default()
            .push((t, false));
    }
    for list in by_chrom.values_mut() {
        list.sort_by_key(|(t, _)| t.pos_0b);
    }
    let mut tp = 0usize;
    for c in cand {
        let Some(list) = by_chrom.get_mut(c.chrom.as_str()) else {
            continue;
        };
        let lo_pos = c.pos_0b.saturating_sub(MAX_REPEAT_SHIFT_BP);
        let hi_pos = c.pos_0b.saturating_add(MAX_REPEAT_SHIFT_BP);
        let lo = list.partition_point(|(t, _)| t.pos_0b < lo_pos);
        // Prefer exact match first before accepting a repeat-shifted equivalent.
        let hit = list[lo..]
            .iter()
            .take_while(|(t, _)| t.pos_0b <= hi_pos)
            .position(|(t, used)| {
                !used
                    && t.pos_0b == c.pos_0b
                    && t.ref_bases == c.ref_bases
                    && t.alt_bases == c.alt_bases
            })
            .or_else(|| {
                list[lo..]
                    .iter()
                    .take_while(|(t, _)| t.pos_0b <= hi_pos)
                    .position(|(t, used)| !used && same_vcf_indel(t, c))
            });
        if let Some(off) = hit {
            list[lo + off].1 = true;
            tp += 1;
        }
    }
    f1_from_pr(
        usize_to_f64(tp) / usize_to_f64(cand.len().max(1)),
        usize_to_f64(tp) / usize_to_f64(truth.len().max(1)),
    )
}

fn same_vcf_indel(t: &PhasedVariant, c: &PhasedVariant) -> bool {
    if t.chrom != c.chrom {
        return false;
    }
    if t.pos_0b == c.pos_0b && t.ref_bases == c.ref_bases && t.alt_bases == c.alt_bases {
        return true;
    }
    if t.pos_0b.abs_diff(c.pos_0b) > MAX_REPEAT_SHIFT_BP {
        return false;
    }
    let (tr, ta) = trim_alleles(&t.ref_bases, &t.alt_bases);
    let (cr, ca) = trim_alleles(&c.ref_bases, &c.alt_bases);
    let (t_core, c_core) = match (tr.is_empty(), ta.is_empty(), cr.is_empty(), ca.is_empty()) {
        (true, false, true, false) => (ta, ca),
        (false, true, false, true) => (tr, cr),
        _ => return false,
    };
    is_cyclic_rotation(t_core, c_core)
}

fn trim_alleles<'a>(r: &'a [u8], a: &'a [u8]) -> (&'a [u8], &'a [u8]) {
    let pref = r
        .iter()
        .zip(a)
        .take_while(|(x, y)| x.eq_ignore_ascii_case(y))
        .count();
    let (r, a) = (&r[pref..], &a[pref..]);
    let suff = r
        .iter()
        .rev()
        .zip(a.iter().rev())
        .take_while(|(x, y)| x.eq_ignore_ascii_case(y))
        .count();
    (&r[..r.len() - suff], &a[..a.len() - suff])
}

fn is_cyclic_rotation(a: &[u8], b: &[u8]) -> bool {
    let n = a.len();
    if n == 0 || n != b.len() {
        return false;
    }
    (0..n).any(|rot| (0..n).all(|i| a[(i + rot) % n].eq_ignore_ascii_case(&b[i])))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn indel_subset_f1_matches_left_normalized_and_unnormalized_repeats() {
        let mk = |pos, r: &[u8], a: &[u8]| PhasedVariant {
            chrom: "chr1".into(),
            pos_0b: pos,
            ref_bases: r.to_vec(),
            alt_bases: a.to_vec(),
            h1_alt: true,
            h2_alt: false,
            phase_set: 0,
            event_id: None,
        };
        let t_hom = mk(632, b"TTTTT", b"T");
        let c_hom = mk(629, b"CTTTT", b"C");
        let t_rep = mk(104, b"ACA", b"A");
        let c_rep = mk(100, b"GCA", b"G");
        let c_wrong = mk(629, b"CTTT", b"C");

        assert!((indel_subset_f1(&[&t_hom], &[&c_hom]) - 1.0).abs() < 1e-12);
        assert!((indel_subset_f1(&[&t_rep], &[&c_rep]) - 1.0).abs() < 1e-12);
        assert!((indel_subset_f1(&[&t_hom], &[&c_wrong]) - 0.0).abs() < 1e-12);
    }
}
