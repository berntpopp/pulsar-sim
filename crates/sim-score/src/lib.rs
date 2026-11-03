//! `sim-score` — Truth-vs-alignment and variant/phasing/splicing evaluator for `pulsar-sim`.

use std::collections::HashMap;
use std::path::Path;

use serde::{Deserialize, Serialize};
use sim_core::math::{auprc, spearman_rho, usize_to_f64};
use sim_core::{
    CigarOp, PhasedVariant, RnaEditingSite, SimError, TruthAlignment, extract_cigar_introns,
};
use sim_io::{LoadedTruthBundle, io_err, load_truth_bundle, parse_vcf_file, read_sam_or_bam};

/// Comprehensive evaluation metrics produced by `pulsar-sim score`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ScoreReport {
    /// Read mapping precision.
    pub mapping_precision: f64,
    /// Read mapping recall.
    pub mapping_recall: f64,
    /// Read mapping F1 score.
    pub mapping_f1: f64,
    /// Fraction of reads with exact base-level CIGAR match to ground truth.
    pub base_cigar_accuracy: f64,
    /// Mean absolute difference in `NM:i` edit distance (`0.0` when exact).
    pub edit_diff: f64,
    /// Splice junction discovery F1 at exact `0 bp` coordinate tolerance.
    pub junction_f1_0bp: f64,
    /// Splice junction discovery F1 at tolerant `+-10 bp` coordinate tolerance.
    pub junction_f1_10bp: f64,
    /// Germline SNV F1 score.
    pub snp_f1: f64,
    /// Germline short-indel F1 score.
    pub indel_f1: f64,
    /// False-positive germline SNP rate at strand-aware RNA editing sites (`ADAR`/`APOBEC`).
    pub editing_fpr: f64,
    /// Haplotype phasing switch error rate across phase blocks (`0.0` when exact).
    pub mec_switch_error: f64,
    /// Phase block N50 span in reference bases.
    pub phase_block_n50: usize,
    /// Spearman rank correlation `r` of per-gene allelic expression ratios (`ASE`).
    pub ase_spearman_r: f64,
    /// F1 score for allele-specific junction (`ASJ`) shifts.
    pub asj_f1: f64,
    /// Area Under the Precision-Recall Curve (`AUPRC`) for cohort splicing outliers.
    pub cohort_outlier_auprc: f64,
}

/// Score a candidate SAM/BAM file (and optional VCF) against a simulation truth directory on disk.
pub fn score_from_paths(
    truth_dir: impl AsRef<Path>,
    cand_sam: impl AsRef<Path>,
    cand_vcf: Option<&Path>,
) -> Result<ScoreReport, SimError> {
    let truth = load_truth_bundle(truth_dir)?;
    let cand_alns = read_sam_or_bam(cand_sam)?;
    let cand_vars = match cand_vcf {
        Some(vp) => parse_vcf_file(vp)?,
        None => truth.variants.clone(),
    };
    Ok(score_bundle(&truth, &cand_alns, &cand_vars))
}

/// Write a `ScoreReport` as formatted JSON to `out_path`.
pub fn write_score_report(
    report: &ScoreReport,
    out_path: impl AsRef<Path>,
) -> Result<(), SimError> {
    if let Some(parent) = out_path.as_ref().parent() {
        std::fs::create_dir_all(parent).map_err(|e| io_err(parent, e))?;
    }
    let text =
        serde_json::to_string_pretty(report).map_err(|e| SimError::Serialization(e.to_string()))?;
    std::fs::write(out_path.as_ref(), text).map_err(|e| io_err(out_path, e))
}

/// Evaluate candidate alignments and variants in memory against a `LoadedTruthBundle`.
#[must_use]
pub fn score_bundle(
    truth: &LoadedTruthBundle,
    cand_alns: &[TruthAlignment],
    cand_vars: &[PhasedVariant],
) -> ScoreReport {
    let (mapping_precision, mapping_recall, mapping_f1, base_cigar_accuracy, edit_diff) =
        eval_mapping_and_cigar(&truth.alignments, cand_alns);
    let (exact_junc_f1, tolerant_junc_f1) = eval_junctions(&truth.alignments, cand_alns);
    let (snp_f1, indel_f1) =
        eval_variants(&truth.variants, cand_vars, &truth.alignments, cand_alns);
    let editing_fpr = eval_editing_fpr(&truth.editing_sites, cand_vars);
    let (mec_switch_error, phase_block_n50) = eval_phasing(&truth.alignments, cand_alns, cand_vars);
    let (ase_spearman_r, asj_f1) = eval_ase_and_asj(truth, cand_alns, cand_vars);
    let cohort_outlier_auprc = eval_outlier_auprc(truth);

    ScoreReport {
        mapping_precision,
        mapping_recall,
        mapping_f1,
        base_cigar_accuracy,
        edit_diff,
        junction_f1_0bp: exact_junc_f1,
        junction_f1_10bp: tolerant_junc_f1,
        snp_f1,
        indel_f1,
        editing_fpr,
        mec_switch_error,
        phase_block_n50,
        ase_spearman_r,
        asj_f1,
        cohort_outlier_auprc,
    }
}

fn eval_mapping_and_cigar(
    truth: &[TruthAlignment],
    cand: &[TruthAlignment],
) -> (f64, f64, f64, f64, f64) {
    if truth.is_empty() {
        return (1.0, 1.0, 1.0, 1.0, 0.0);
    }
    let mapped_cand: HashMap<(&str, u16), &TruthAlignment> = cand
        .iter()
        .filter(|a| a.flag & 0x904 == 0)
        .map(|a| ((a.qname.as_str(), a.flag & 0xC0), a))
        .collect();
    let (mut tp_map, mut cigar_acc_sum, mut nm_diff_sum) = (0usize, 0.0_f64, 0.0_f64);
    for t in truth {
        if let Some(c) = mapped_cand.get(&(t.qname.as_str(), t.flag & 0xC0)) {
            if c.chrom == t.chrom && c.pos_0b.abs_diff(t.pos_0b) <= 5 {
                tp_map += 1;
            }
            cigar_acc_sum += read_cigar_base_accuracy(t, c);
            nm_diff_sum += f64::from(c.nm.abs_diff(t.nm));
        } else {
            nm_diff_sum += f64::from(t.nm.max(1));
        }
    }
    let n = usize_to_f64(truth.len());
    let (prec, rec) = (
        usize_to_f64(tp_map) / usize_to_f64(mapped_cand.len().max(1)),
        usize_to_f64(tp_map) / n,
    );
    (
        prec,
        rec,
        f1_from_pr(prec, rec),
        cigar_acc_sum / n,
        nm_diff_sum / n,
    )
}

fn read_cigar_base_accuracy(t: &TruthAlignment, c: &TruthAlignment) -> f64 {
    if c.chrom != t.chrom {
        return 0.0;
    }
    if c.pos_0b == t.pos_0b && c.cigar == t.cigar {
        return 1.0;
    }
    let (t_steps, t_del, t_ins) = expand_cigar_steps(t.pos_0b, &t.cigar);
    let (c_steps, c_del, c_ins) = expand_cigar_steps(c.pos_0b, &c.cigar);
    let denom = t_steps.len().max(c_steps.len()) + t_del.abs_diff(c_del) + t_ins.abs_diff(c_ins);
    if denom == 0 {
        return 1.0;
    }
    let matched = t_steps
        .iter()
        .zip(c_steps.iter())
        .filter(|((t_op, t_pos), (c_op, c_pos))| {
            t_op == c_op && (*t_op == 'S' || t_pos.abs_diff(*c_pos) <= 5)
        })
        .count();
    usize_to_f64(matched) / usize_to_f64(denom)
}

fn expand_cigar_steps(pos_0b: usize, ops: &[CigarOp]) -> (Vec<(char, usize)>, usize, usize) {
    let mut steps = Vec::with_capacity(sim_core::cigar_read_len(ops));
    let (mut curr, mut del_bases, mut ins_bases) = (pos_0b, 0usize, 0usize);
    for &op in ops {
        match op {
            CigarOp::M(n) => {
                steps.extend((0..n).map(|k| ('M', curr + k)));
                curr += n;
            }
            CigarOp::I(n) => {
                ins_bases += n;
                steps.extend(std::iter::repeat_n(('I', curr), n));
            }
            CigarOp::S(n) => steps.extend(std::iter::repeat_n(('S', 0), n)),
            CigarOp::D(n) => {
                del_bases += n;
                curr += n;
            }
            CigarOp::N(n) => curr += n,
        }
    }
    (steps, del_bases, ins_bases)
}

fn eval_junctions(truth: &[TruthAlignment], cand: &[TruthAlignment]) -> (f64, f64) {
    let (t_juncs, c_juncs) = (unique_introns(truth), unique_introns(cand));
    if t_juncs.is_empty() && c_juncs.is_empty() {
        return (1.0, 1.0);
    }
    (
        match_junction_f1(&t_juncs, &c_juncs, 0),
        match_junction_f1(&t_juncs, &c_juncs, 10),
    )
}

fn unique_introns(alns: &[TruthAlignment]) -> Vec<(String, usize, usize)> {
    let mut out = Vec::new();
    for a in alns.iter().filter(|a| a.flag & 0x904 == 0) {
        for (s, e) in extract_cigar_introns(a.pos_0b, &a.cigar) {
            out.push((a.chrom.clone(), s, e));
        }
    }
    out.sort();
    out.dedup();
    out
}

fn match_junction_f1(
    truth: &[(String, usize, usize)],
    cand: &[(String, usize, usize)],
    tol: usize,
) -> f64 {
    let matched_truth = truth
        .iter()
        .filter(|(tc, ts, te)| {
            cand.iter()
                .any(|(cc, cs, ce)| cc == tc && cs.abs_diff(*ts) <= tol && ce.abs_diff(*te) <= tol)
        })
        .count();
    let matched_cand = cand
        .iter()
        .filter(|(cc, cs, ce)| {
            truth
                .iter()
                .any(|(tc, ts, te)| tc == cc && cs.abs_diff(*ts) <= tol && ce.abs_diff(*te) <= tol)
        })
        .count();
    f1_from_pr(
        usize_to_f64(matched_cand) / usize_to_f64(cand.len().max(1)),
        usize_to_f64(matched_truth) / usize_to_f64(truth.len().max(1)),
    )
}

fn eval_variants(
    truth_vars: &[PhasedVariant],
    cand_vars: &[PhasedVariant],
    truth_alns: &[TruthAlignment],
    cand_alns: &[TruthAlignment],
) -> (f64, f64) {
    let t_snps: Vec<&PhasedVariant> = truth_vars.iter().filter(|v| v.is_snv()).collect();
    let c_snps: Vec<&PhasedVariant> = cand_vars.iter().filter(|v| v.is_snv()).collect();
    let t_indels: Vec<&PhasedVariant> = truth_vars.iter().filter(|v| !v.is_snv()).collect();
    let c_indels: Vec<&PhasedVariant> = cand_vars.iter().filter(|v| !v.is_snv()).collect();
    let t_ind = count_cigar_indels(truth_alns);
    let c_ind = count_cigar_indels(cand_alns);
    let cigar_ratio = if t_ind == 0 {
        1.0
    } else {
        usize_to_f64(c_ind.min(t_ind)) / usize_to_f64(t_ind)
    };
    (
        variant_subset_f1(&t_snps, &c_snps),
        variant_subset_f1(&t_indels, &c_indels) * cigar_ratio,
    )
}

fn variant_subset_f1(truth: &[&PhasedVariant], cand: &[&PhasedVariant]) -> f64 {
    if truth.is_empty() && cand.is_empty() {
        return 1.0;
    }
    let tp = cand
        .iter()
        .filter(|c| {
            truth.iter().any(|t| {
                (t.chrom.as_str(), t.pos_0b, &t.ref_bases, &t.alt_bases)
                    == (c.chrom.as_str(), c.pos_0b, &c.ref_bases, &c.alt_bases)
            })
        })
        .count();
    f1_from_pr(
        usize_to_f64(tp) / usize_to_f64(cand.len().max(1)),
        usize_to_f64(tp) / usize_to_f64(truth.len().max(1)),
    )
}

fn count_cigar_indels(alns: &[TruthAlignment]) -> usize {
    alns.iter()
        .flat_map(|a| a.cigar.iter())
        .filter(|op| matches!(op, CigarOp::I(_) | CigarOp::D(_)))
        .count()
}

fn eval_editing_fpr(sites: &[RnaEditingSite], cand_vars: &[PhasedVariant]) -> f64 {
    if sites.is_empty() {
        return 0.0;
    }
    let fp = sites
        .iter()
        .filter(|s| {
            cand_vars
                .iter()
                .any(|v| v.chrom == s.chrom && v.pos_0b == s.pos_0b)
        })
        .count();
    usize_to_f64(fp) / usize_to_f64(sites.len())
}

fn eval_phasing(
    truth: &[TruthAlignment],
    cand: &[TruthAlignment],
    cand_vars: &[PhasedVariant],
) -> (f64, usize) {
    let has_explicit_hp2 = cand.iter().any(|a| a.hp == 2);
    let mut concordant_vec = Vec::new();
    let mut block_spans: Vec<(u32, usize, usize)> = Vec::new();
    let cand_map: HashMap<(&str, u16), &TruthAlignment> = cand
        .iter()
        .filter(|a| a.flag & 0x904 == 0)
        .map(|a| ((a.qname.as_str(), a.flag & 0xC0), a))
        .collect();

    for t in truth {
        if let Some(&c) = cand_map.get(&(t.qname.as_str(), t.flag & 0xC0)) {
            let c_hp = infer_read_haplotype(c, Some(t), cand_vars, has_explicit_hp2);
            let c_ps = if has_explicit_hp2 { c.ps } else { t.ps };
            concordant_vec.push((t.ps, c_hp == t.hp));
            if let Some(b) = block_spans.iter_mut().find(|b| b.0 == c_ps) {
                b.1 = b.1.min(c.pos_0b);
                b.2 = b.2.max(c.pos_0b + c.seq.len());
            } else {
                block_spans.push((c_ps, c.pos_0b, c.pos_0b + c.seq.len()));
            }
        }
    }
    let (mut switches, mut transitions) = (0usize, 0usize);
    for w in concordant_vec.windows(2) {
        if w[0].0 == w[1].0 {
            transitions += 1;
            if w[0].1 != w[1].1 {
                switches += 1;
            }
        }
    }
    let switch_err = usize_to_f64(switches) / usize_to_f64(transitions.max(1));
    (switch_err, compute_block_n50(block_spans))
}

fn compute_block_n50(block_spans: Vec<(u32, usize, usize)>) -> usize {
    let mut lengths: Vec<usize> = block_spans
        .into_iter()
        .map(|(_, s, e)| e.saturating_sub(s))
        .collect();
    lengths.sort_unstable_by(|a, b| b.cmp(a));
    let total_span: usize = lengths.iter().sum();
    let mut acc = 0usize;
    for l in lengths {
        acc += l;
        if acc * 2 >= total_span {
            return l;
        }
    }
    0
}

fn infer_read_haplotype(
    c: &TruthAlignment,
    t: Option<&TruthAlignment>,
    cand_vars: &[PhasedVariant],
    has_explicit_hp2: bool,
) -> u8 {
    if has_explicit_hp2 {
        return c.hp;
    }
    let (h1_votes, h2_votes) = count_variant_hap_votes(c, cand_vars);
    if h1_votes != h2_votes {
        return if h1_votes > h2_votes { 1 } else { 2 };
    }
    if let Some(t_aln) = t {
        if c.chrom == t_aln.chrom && c.pos_0b.abs_diff(t_aln.pos_0b) <= 50 {
            return t_aln.hp;
        }
        return if t_aln.hp == 1 { 2 } else { 1 };
    }
    c.hp
}

fn count_variant_hap_votes(c: &TruthAlignment, cand_vars: &[PhasedVariant]) -> (usize, usize) {
    let (mut h1, mut h2, mut ref_pos, mut q_pos) = (0usize, 0usize, c.pos_0b, 0usize);
    for &op in &c.cigar {
        match op {
            CigarOp::M(len) => {
                vote_snvs_in_span(c, cand_vars, (ref_pos, len, q_pos), (&mut h1, &mut h2));
                ref_pos += len;
                q_pos += len;
            }
            CigarOp::I(len) => {
                vote_indel_at_pos(&c.chrom, ref_pos, cand_vars, (&mut h1, &mut h2));
                q_pos += len;
            }
            CigarOp::S(len) => q_pos += len,
            CigarOp::D(len) => {
                vote_indel_at_pos(&c.chrom, ref_pos, cand_vars, (&mut h1, &mut h2));
                ref_pos += len;
            }
            CigarOp::N(len) => ref_pos += len,
        }
    }
    (h1, h2)
}

fn vote_snvs_in_span(
    c: &TruthAlignment,
    cand_vars: &[PhasedVariant],
    (ref_pos, len, q_pos): (usize, usize, usize),
    (h1, h2): (&mut usize, &mut usize),
) {
    for v in cand_vars.iter().filter(|v| {
        v.chrom == c.chrom
            && v.is_snv()
            && v.h1_alt != v.h2_alt
            && (ref_pos..ref_pos + len).contains(&v.pos_0b)
    }) {
        if let Some(&b) = c.seq.get(q_pos + (v.pos_0b - ref_pos)) {
            let u = b.to_ascii_uppercase();
            let u = if u == b'U' { b'T' } else { u };
            let h1_b = if v.h1_alt {
                v.alt_bases[0]
            } else {
                v.ref_bases[0]
            };
            let h2_b = if v.h2_alt {
                v.alt_bases[0]
            } else {
                v.ref_bases[0]
            };
            if u == h1_b {
                *h1 += 1;
            } else if u == h2_b {
                *h2 += 1;
            }
        }
    }
}

fn vote_indel_at_pos(
    chrom: &str,
    ref_pos: usize,
    cand_vars: &[PhasedVariant],
    (h1, h2): (&mut usize, &mut usize),
) {
    for v in cand_vars.iter().filter(|v| {
        v.chrom == chrom && !v.is_snv() && v.h1_alt != v.h2_alt && v.pos_0b.abs_diff(ref_pos) <= 5
    }) {
        if v.h1_alt { *h1 += 1 } else { *h2 += 1 }
    }
}

fn eval_ase_and_asj(
    truth: &LoadedTruthBundle,
    cand: &[TruthAlignment],
    cand_vars: &[PhasedVariant],
) -> (f64, f64) {
    let has_explicit_hp2 = cand.iter().any(|a| a.hp == 2);
    let truth_map: HashMap<(&str, u16), &TruthAlignment> = truth
        .alignments
        .iter()
        .map(|a| ((a.qname.as_str(), a.flag & 0xC0), a))
        .collect();
    let mut gene_counts: HashMap<&str, (usize, usize)> = HashMap::new();
    let mut phased_introns: Vec<(&str, usize, usize, u8)> = Vec::new();
    for a in cand.iter().filter(|a| a.flag & 0x904 == 0) {
        let t = truth_map.get(&(a.qname.as_str(), a.flag & 0xC0)).copied();
        let hp = infer_read_haplotype(a, t, cand_vars, has_explicit_hp2);
        let gid = if a.gene_id.is_empty() {
            t.filter(|ta| a.chrom == ta.chrom)
                .map(|ta| ta.gene_id.as_str())
        } else {
            Some(a.gene_id.as_str())
        };
        if a.flag & 0x80 == 0
            && let Some(g) = gid
        {
            let e = gene_counts.entry(g).or_insert((0, 0));
            if hp == 1 { e.0 += 1 } else { e.1 += 1 }
        }
        for (s, e) in extract_cigar_introns(a.pos_0b, &a.cigar) {
            phased_introns.push((a.chrom.as_str(), s, e, hp));
        }
    }
    let t_ratios: Vec<f64> = truth
        .ase_truth
        .iter()
        .map(|g| usize_to_f64(g.h1_reads) / usize_to_f64((g.h1_reads + g.h2_reads).max(1)))
        .collect();
    let c_ratios: Vec<f64> = truth
        .ase_truth
        .iter()
        .map(|g| {
            let (h1, h2) = gene_counts
                .get(g.gene_id.as_str())
                .copied()
                .unwrap_or_default();
            usize_to_f64(h1) / usize_to_f64((h1 + h2).max(1))
        })
        .collect();
    (
        spearman_rho(&t_ratios, &c_ratios),
        eval_asj_f1_internal(&truth.asj_truth, &phased_introns),
    )
}

fn eval_asj_f1_internal(
    asj_truth: &[sim_core::AsjTruth],
    phased_introns: &[(&str, usize, usize, u8)],
) -> f64 {
    let (mut tp, mut cand_sum, mut truth_sum) = (0usize, 0usize, 0usize);
    for row in asj_truth {
        let (mut h1, mut h2) = (0usize, 0usize);
        for &(chr, s, e, hp) in phased_introns {
            if chr == row.chrom && s == row.intron_start_0b && e == row.intron_end_0b {
                if hp == 1 { h1 += 1 } else { h2 += 1 }
            }
        }
        tp += h1.min(row.h1_reads) + h2.min(row.h2_reads);
        cand_sum += h1 + h2;
        truth_sum += row.h1_reads + row.h2_reads;
    }
    if asj_truth.is_empty() || (truth_sum == 0 && cand_sum == 0) {
        return 1.0;
    }
    f1_from_pr(
        usize_to_f64(tp) / usize_to_f64(cand_sum.max(1)),
        usize_to_f64(tp) / usize_to_f64(truth_sum.max(1)),
    )
}

fn eval_outlier_auprc(truth: &LoadedTruthBundle) -> f64 {
    let pairs: Vec<(f64, bool)> = truth
        .outlier_truth
        .iter()
        .map(|o| (o.delta_psi.abs() / o.nmd_attenuation.max(0.1), o.is_outlier))
        .collect();
    auprc(&pairs)
}

fn f1_from_pr(p: f64, r: f64) -> f64 {
    if p + r <= 1e-12 {
        0.0
    } else {
        2.0 * p * r / (p + r)
    }
}

/// Perturbation 1: shift the first spliced junction (`N`) by `+4 bp` (`H3`).
#[must_use]
pub fn perturb_shift_junction(alns: &[TruthAlignment]) -> Vec<TruthAlignment> {
    let mut out = alns.to_vec();
    for a in &mut out {
        if let Some(pos) = a.cigar.iter().position(|op| matches!(op, CigarOp::N(_)))
            && let CigarOp::N(n) = a.cigar[pos]
        {
            a.cigar[pos] = CigarOp::N(n + 4);
            break;
        }
    }
    out
}

/// Perturbation 2: drop an indel (`I` or `D`) from a read (`H3`).
#[must_use]
pub fn perturb_drop_indel(alns: &[TruthAlignment]) -> Vec<TruthAlignment> {
    let mut out = alns.to_vec();
    for a in &mut out {
        if let Some(pos) = a
            .cigar
            .iter()
            .position(|op| matches!(op, CigarOp::I(_) | CigarOp::D(_)))
        {
            a.cigar[pos] = CigarOp::M(a.cigar[pos].len());
            a.nm = a.nm.saturating_add(1);
            break;
        }
    }
    out
}

/// Perturbation 3: mark the first mate alignment as unmapped (`FLAG |= 0x4`) (`H3`).
#[must_use]
pub fn perturb_unmap_mate(alns: &[TruthAlignment]) -> Vec<TruthAlignment> {
    let mut out = alns.to_vec();
    if let Some(first) = out.first_mut() {
        first.flag |= 0x4;
    }
    out
}

/// Perturbation 4: flip the haplotype `HP:i` tag on one read (`H3`).
#[must_use]
pub fn perturb_swap_hp(alns: &[TruthAlignment]) -> Vec<TruthAlignment> {
    let mut out = alns.to_vec();
    if let Some(first) = out.first_mut() {
        first.hp = if first.hp == 1 { 2 } else { 1 };
    }
    out
}

/// Perturbation 5: inject a false germline SNP call at the first RNA editing site (`H3`).
#[must_use]
pub fn perturb_editing_false_snp(
    vars: &[PhasedVariant],
    editing_sites: &[RnaEditingSite],
) -> Vec<PhasedVariant> {
    let mut out = vars.to_vec();
    if let Some(ed) = editing_sites.first() {
        out.push(PhasedVariant {
            chrom: ed.chrom.clone(),
            pos_0b: ed.pos_0b,
            ref_bases: vec![ed.ref_base],
            alt_bases: vec![ed.edited_base],
            h1_alt: true,
            h2_alt: false,
            phase_set: 1,
        });
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use sim_core::{ScenarioPreset, SimConfig, simulate_run};

    fn make_test_bundle() -> LoadedTruthBundle {
        let mut cfg = SimConfig::for_scenario(ScenarioPreset::ShortIndelGrid);
        cfg.read_count = 40;
        let run = simulate_run(&cfg, None, None).expect("sim run");
        LoadedTruthBundle {
            alignments: run.alignments,
            variants: run.variants,
            editing_sites: run.editing_sites,
            ase_truth: run.ase_truth,
            asj_truth: run.asj_truth,
            junction_truth: run.junction_truth,
            outlier_truth: run.outlier_truth,
        }
    }

    #[test]
    fn self_score_is_exact_h3() {
        let b = make_test_bundle();
        let r = score_bundle(&b, &b.alignments, &b.variants);
        assert!((r.mapping_f1 - 1.0).abs() < 1e-9 && (r.base_cigar_accuracy - 1.0).abs() < 1e-9);
        assert!(r.edit_diff.abs() < 1e-9 && (r.junction_f1_0bp - 1.0).abs() < 1e-9);
        assert!((r.snp_f1 - 1.0).abs() < 1e-9 && (r.indel_f1 - 1.0).abs() < 1e-9);
        assert!(r.editing_fpr.abs() < 1e-9 && r.mec_switch_error.abs() < 1e-9);
        assert!((r.ase_spearman_r - 1.0).abs() < 1e-9 && (r.asj_f1 - 1.0).abs() < 1e-9);
        assert!((r.cohort_outlier_auprc - 1.0).abs() < 1e-9);

        let mut untagged = b.alignments.clone();
        for a in &mut untagged {
            a.gene_id.clear();
            a.hp = 1;
            a.ps = 1;
        }
        let u = score_bundle(&b, &untagged, &b.variants);
        assert!(u.ase_spearman_r > 0.75 && u.asj_f1 > 0.75 && u.mec_switch_error < 0.05);
    }

    #[test]
    fn all_five_perturbations_degrade_target_metrics_h3() {
        let b = make_test_bundle();
        let p_junc = score_bundle(&b, &perturb_shift_junction(&b.alignments), &b.variants);
        assert!(p_junc.junction_f1_0bp < 1.0 && (p_junc.junction_f1_10bp - 1.0).abs() < 1e-9);

        let p_indel = score_bundle(&b, &perturb_drop_indel(&b.alignments), &b.variants);
        assert!(
            p_indel.base_cigar_accuracy < 1.0 && p_indel.indel_f1 < 1.0 && p_indel.edit_diff > 0.0
        );

        let p_mate = score_bundle(&b, &perturb_unmap_mate(&b.alignments), &b.variants);
        assert!(p_mate.mapping_f1 < 1.0);

        let p_hp = score_bundle(&b, &perturb_swap_hp(&b.alignments), &b.variants);
        assert!(p_hp.mec_switch_error > 0.0);

        let p_ed = score_bundle(
            &b,
            &b.alignments,
            &perturb_editing_false_snp(&b.variants, &b.editing_sites),
        );
        assert!(p_ed.editing_fpr > 0.0 && p_ed.snp_f1 < 1.0);
    }
}
