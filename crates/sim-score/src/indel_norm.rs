//! Representation-invariant VCF indel matching across homopolymers and tandem repeats.

use std::collections::HashMap;

use sim_core::PhasedVariant;

use crate::{f1_from_pr, usize_to_f64};

/// Maximum coordinate shift (bp) tolerated for cyclic-rotation equivalent indels in repeats.
const MAX_REPEAT_SHIFT_BP: usize = 32;

/// Indel matching invariant to VCF left/right normalization across homopolymers and tandem repeats:
/// shifting an indel left by 1 bp cyclically rotates its trimmed core string.
/// Matches all exact `(chrom, pos_0b, ref, alt)` calls first (case-insensitive), then pairs
/// remaining candidates with the closest unused repeat-shifted equivalent so scoring is
/// independent of candidate VCF ordering.
pub(crate) fn indel_subset_f1(truth: &[&PhasedVariant], cand: &[&PhasedVariant]) -> f64 {
    indel_subset_prf(truth, cand).2
}

/// Like [`indel_subset_f1`], returning `(precision, recall, f1)`.
pub(crate) fn indel_subset_prf(
    truth: &[&PhasedVariant],
    cand: &[&PhasedVariant],
) -> (f64, f64, f64) {
    if truth.is_empty() && cand.is_empty() {
        return (1.0, 1.0, 1.0);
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
    let mut matched_cand = vec![false; cand.len()];
    let mut tp = 0usize;
    // Pass 1: reserve all exact matches so an earlier shifted candidate cannot steal a truth site.
    for (ci, &c) in cand.iter().enumerate() {
        let Some(list) = by_chrom.get_mut(c.chrom.as_str()) else {
            continue;
        };
        let lo = list.partition_point(|(t, _)| t.pos_0b < c.pos_0b);
        if let Some(off) = list[lo..]
            .iter()
            .take_while(|(t, _)| t.pos_0b == c.pos_0b)
            .position(|(t, used)| !used && exact_vcf_indel(t, c))
        {
            list[lo + off].1 = true;
            matched_cand[ci] = true;
            tp += 1;
        }
    }
    // Pass 2: match remaining candidates to the closest unused cyclic-rotation equivalent.
    for (ci, &c) in cand.iter().enumerate() {
        if !matched_cand[ci]
            && let Some(list) = by_chrom.get_mut(c.chrom.as_str())
            && claim_closest_shifted(list, c)
        {
            tp += 1;
        }
    }
    let p = usize_to_f64(tp) / usize_to_f64(cand.len().max(1));
    let r = usize_to_f64(tp) / usize_to_f64(truth.len().max(1));
    (p, r, f1_from_pr(p, r))
}

fn claim_closest_shifted(list: &mut [(&PhasedVariant, bool)], c: &PhasedVariant) -> bool {
    let lo_pos = c.pos_0b.saturating_sub(MAX_REPEAT_SHIFT_BP);
    let hi_pos = c.pos_0b.saturating_add(MAX_REPEAT_SHIFT_BP);
    let lo = list.partition_point(|(t, _)| t.pos_0b < lo_pos);
    let best = list[lo..]
        .iter()
        .take_while(|(t, _)| t.pos_0b <= hi_pos)
        .enumerate()
        .filter(|(_, (t, used))| !used && same_vcf_indel(t, c))
        .min_by_key(|(_, (t, _))| (t.pos_0b.abs_diff(c.pos_0b), t.pos_0b))
        .map(|(off, _)| off);
    if let Some(off) = best {
        list[lo + off].1 = true;
        return true;
    }
    false
}

fn exact_vcf_indel(t: &PhasedVariant, c: &PhasedVariant) -> bool {
    t.chrom == c.chrom
        && t.pos_0b == c.pos_0b
        && t.ref_bases.eq_ignore_ascii_case(&c.ref_bases)
        && t.alt_bases.eq_ignore_ascii_case(&c.alt_bases)
}

fn same_vcf_indel(t: &PhasedVariant, c: &PhasedVariant) -> bool {
    if exact_vcf_indel(t, c) {
        return true;
    }
    if t.chrom != c.chrom || t.pos_0b.abs_diff(c.pos_0b) > MAX_REPEAT_SHIFT_BP {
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

        // Exact matches are reserved before shifted matches, so unsorted candidates cannot steal.
        let t1 = mk(100, b"AT", b"A");
        let t2 = mk(135, b"AT", b"A");
        let c_shifted = mk(115, b"AT", b"A");
        let c_exact = mk(100, b"AT", b"A");
        assert!((indel_subset_f1(&[&t1, &t2], &[&c_shifted, &c_exact]) - 1.0).abs() < 1e-12);
        // Duplicate identical candidates count as 1 TP + 1 FP (F1 = 2/3), not 2 TPs.
        assert!((indel_subset_f1(&[&t1], &[&c_exact, &c_exact]) - (2.0 / 3.0)).abs() < 1e-12);
        // Case-insensitive exact match works even for complex multi-base substitutions/indels.
        let t_cx = mk(200, b"atc", b"gg");
        let c_cx = mk(200, b"ATC", b"GG");
        assert!((indel_subset_f1(&[&t_cx], &[&c_cx]) - 1.0).abs() < 1e-12);
    }
}
