//! Junction-set and per-read junction metrics (genome-scale: hashed / sorted lookups only).

use std::collections::HashMap;

use sim_core::math::usize_to_f64;
use sim_core::{TruthAlignment, extract_cigar_introns};

use crate::{AlnMap, f1_from_pr};

pub(crate) fn eval_junctions(truth: &[TruthAlignment], cand: &[TruthAlignment]) -> (f64, f64) {
    let (t_juncs, c_juncs) = (unique_introns(truth), unique_introns(cand));
    if t_juncs.is_empty() && c_juncs.is_empty() {
        return (1.0, 1.0);
    }
    (
        match_junction_f1(&t_juncs, &c_juncs, 0),
        match_junction_f1(&t_juncs, &c_juncs, 10),
    )
}

/// Minimum read support for a junction to enter the junction-set F1 (single noisy long reads
/// otherwise dominate precision; LRGASP-style evaluations also threshold support).
const MIN_JUNCTION_SUPPORT: usize = 2;

fn unique_introns(alns: &[TruthAlignment]) -> Vec<(String, usize, usize)> {
    let mut counts: HashMap<(String, usize, usize), usize> = HashMap::new();
    for a in alns.iter().filter(|a| a.flag & 0x904 == 0) {
        for (s, e) in extract_cigar_introns(a.pos_0b, &a.cigar) {
            *counts.entry((a.chrom.clone(), s, e)).or_default() += 1;
        }
    }
    let mut out: Vec<_> = counts
        .into_iter()
        .filter(|&(_, n)| n >= MIN_JUNCTION_SUPPORT)
        .map(|(k, _)| k)
        .collect();
    out.sort();
    out
}

pub(crate) fn eval_read_junctions(
    truth: &[TruthAlignment],
    mapped_cand: &AlnMap<'_>,
) -> (f64, f64) {
    let (mut t_hit, mut t_all, mut c_hit, mut c_all) = (0usize, 0usize, 0usize, 0usize);
    for t in truth {
        let t_int = extract_cigar_introns(t.pos_0b, &t.cigar);
        let c_int = mapped_cand
            .get(&(t.qname.as_str(), t.flag & 0xC0))
            .filter(|c| c.chrom == t.chrom)
            .map(|c| extract_cigar_introns(c.pos_0b, &c.cigar))
            .unwrap_or_default();
        t_all += t_int.len();
        c_all += c_int.len();
        t_hit += t_int.iter().filter(|i| c_int.contains(i)).count();
        c_hit += c_int.iter().filter(|i| t_int.contains(i)).count();
    }
    let ratio = |a: usize, b: usize| {
        if b == 0 {
            1.0
        } else {
            usize_to_f64(a) / usize_to_f64(b)
        }
    };
    (ratio(t_hit, t_all), ratio(c_hit, c_all))
}

fn match_junction_f1(
    truth: &[(String, usize, usize)],
    cand: &[(String, usize, usize)],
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
    src: &[(String, usize, usize)],
    target: &[(String, usize, usize)],
    tol: usize,
) -> usize {
    let mut by_chrom: HashMap<&str, Vec<(usize, usize)>> = HashMap::new();
    for (c, st, en) in target {
        by_chrom.entry(c.as_str()).or_default().push((*st, *en));
    }
    for v in by_chrom.values_mut() {
        v.sort_unstable();
    }
    src.iter()
        .filter(|(sc, ss, se)| {
            by_chrom.get(sc.as_str()).is_some_and(|v| {
                let lo = v.partition_point(|&(ts, _)| ts + tol < *ss);
                v[lo..]
                    .iter()
                    .take_while(|&&(ts, _)| ts <= ss + tol)
                    .any(|&(_, te)| te.abs_diff(*se) <= tol)
            })
        })
        .count()
}
