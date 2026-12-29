//! Junction-set F1 over interned `(chrom_id, intron_start_0b, intron_end_0b)` count maps.

use std::collections::HashMap;

use sim_core::math::usize_to_f64;

use crate::f1_from_pr;

/// Minimum read support for a junction to enter the junction-set F1 (single noisy long reads
/// otherwise dominate precision; LRGASP-style evaluations also threshold support).
const MIN_JUNCTION_SUPPORT: usize = 2;

/// Junction-set F1 at `0 bp` and `+-10 bp` from pre-accumulated `(chrom_id, start, end) -> count`.
pub(crate) fn eval_junction_counts(
    truth: &HashMap<(u32, usize, usize), usize>,
    cand: &HashMap<(u32, usize, usize), usize>,
) -> (f64, f64) {
    let filter = |m: &HashMap<(u32, usize, usize), usize>| -> Vec<(u32, usize, usize)> {
        let mut out: Vec<_> = m
            .iter()
            .filter(|&(_, &n)| n >= MIN_JUNCTION_SUPPORT)
            .map(|(&k, _)| k)
            .collect();
        out.sort_unstable();
        out
    };
    let (t_juncs, c_juncs) = (filter(truth), filter(cand));
    if t_juncs.is_empty() && c_juncs.is_empty() {
        return (1.0, 1.0);
    }
    (
        match_junction_f1(&t_juncs, &c_juncs, 0),
        match_junction_f1(&t_juncs, &c_juncs, 10),
    )
}

fn match_junction_f1(
    truth: &[(u32, usize, usize)],
    cand: &[(u32, usize, usize)],
    tol: usize,
) -> f64 {
    let matched_truth = count_matched_introns(truth, cand, tol);
    let matched_cand = count_matched_introns(cand, truth, tol);
    f1_from_pr(
        usize_to_f64(matched_cand) / usize_to_f64(cand.len().max(1)),
        usize_to_f64(matched_truth) / usize_to_f64(truth.len().max(1)),
    )
}

fn count_matched_introns(
    src: &[(u32, usize, usize)],
    target: &[(u32, usize, usize)],
    tol: usize,
) -> usize {
    let mut by_chrom: HashMap<u32, Vec<(usize, usize)>> = HashMap::new();
    for &(c, st, en) in target {
        by_chrom.entry(c).or_default().push((st, en));
    }
    for v in by_chrom.values_mut() {
        v.sort_unstable();
    }
    src.iter()
        .filter(|&&(sc, ss, se)| {
            by_chrom.get(&sc).is_some_and(|v| {
                let lo = v.partition_point(|&(ts, _)| ts + tol < ss);
                v[lo..]
                    .iter()
                    .take_while(|&&(ts, _)| ts <= ss + tol)
                    .any(|&(_, te)| te.abs_diff(se) <= tol)
            })
        })
        .count()
}
