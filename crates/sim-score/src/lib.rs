//! `sim-score` — Truth-vs-alignment and variant/phasing/splicing evaluator for `pulsar-sim`.

use std::collections::HashMap;
use std::path::Path;

mod cohort_score;
mod junction_score;
mod perturb;

pub use cohort_score::{
    CallFormat, CountAgreement, CountScore, OutlierScore, score_counts, score_outliers,
};
pub use junction_score::{
    JunctionClassScore, JunctionCountScore, score_junction_counts, true_junction_counts,
};

pub use perturb::{
    perturb_drop_indel, perturb_editing_false_snp, perturb_shift_junction, perturb_swap_hp,
    perturb_unmap_mate,
};

use serde::{Deserialize, Serialize};
use sim_core::math::{spearman_rho, usize_to_f64};
use sim_core::{
    CigarOp, PhasedVariant, RnaEditingSite, SimError, TruthAlignment, cigar_ref_span,
    extract_cigar_introns,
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
    /// Junction-set F1 at `0 bp` over junctions supported by `>= 2` reads on each side.
    pub junction_f1_0bp: f64,
    /// Junction-set F1 at `+-10 bp` over junctions supported by `>= 2` reads on each side.
    pub junction_f1_10bp: f64,
    /// Per read: fraction of the truth read's introns reproduced exactly by its candidate alignment.
    pub read_junction_recall_0bp: f64,
    /// Per read: fraction of the candidate alignment's introns that are true introns of that read.
    pub read_junction_precision_0bp: f64,
    /// Germline SNV F1 of the candidate VCF (`null` when no `--vcf` was scored).
    pub snp_f1: Option<f64>,
    /// Germline short-indel F1 of the candidate VCF (`null` when no `--vcf` was scored).
    pub indel_f1: Option<f64>,
    /// Fraction of truth CIGAR indels reproduced by the candidate alignments.
    pub cigar_indel_recall: f64,
    /// False-positive SNP rate at RNA editing sites (`null` when no `--vcf` was scored).
    pub editing_fpr: Option<f64>,
    /// Haplotype phasing switch error rate across phase blocks (`0.0` when exact).
    pub mec_switch_error: f64,
    /// Phase block N50 span in reference bases.
    pub phase_block_n50: usize,
    /// Spearman rank correlation `r` of per-gene allelic expression ratios (`ASE`).
    pub ase_spearman_r: f64,
    /// F1 score for allele-specific junction (`ASJ`) shifts.
    pub asj_f1: f64,
}

/// Score a candidate SAM/BAM file (and optional VCF) against a simulation truth directory on disk.
pub fn score_from_paths(
    truth_dir: impl AsRef<Path>,
    cand_sam: impl AsRef<Path>,
    cand_vcf: Option<&Path>,
) -> Result<ScoreReport, SimError> {
    let truth = load_truth_bundle(truth_dir)?;
    let cand_alns = read_sam_or_bam(cand_sam)?;
    let cand_vars = cand_vcf.map(parse_vcf_file).transpose()?;
    Ok(score_bundle(&truth, &cand_alns, cand_vars.as_deref()))
}

/// Write any score report as formatted JSON to `out_path`.
pub fn write_score_report<T: Serialize>(
    report: &T,
    out_path: impl AsRef<Path>,
) -> Result<(), SimError> {
    if let Some(parent) = out_path.as_ref().parent() {
        std::fs::create_dir_all(parent).map_err(|e| io_err(parent, e))?;
    }
    let text =
        serde_json::to_string_pretty(report).map_err(|e| SimError::Serialization(e.to_string()))?;
    std::fs::write(out_path.as_ref(), text).map_err(|e| io_err(out_path, e))
}

/// Evaluate candidate alignments (and an optional candidate VCF) against a `LoadedTruthBundle`.
///
/// Without a candidate VCF, variant metrics are `None`; read-haplotype inference for phasing and
/// ASE then uses the truth heterozygous sites (an alignment-level, not a caller-level, measure).
#[must_use]
pub fn score_bundle(
    truth: &LoadedTruthBundle,
    cand_alns: &[TruthAlignment],
    cand_vars: Option<&[PhasedVariant]>,
) -> ScoreReport {
    let mapped_cand = build_mapped_lookup(cand_alns);
    let vars_by_chrom = build_vars_by_chrom(cand_vars.unwrap_or(&truth.variants));
    let (mapping_precision, mapping_recall, mapping_f1, base_cigar_accuracy, edit_diff) =
        eval_mapping_and_cigar(&truth.alignments, &mapped_cand);
    let (exact_junc_f1, tolerant_junc_f1) = eval_junctions(&truth.alignments, cand_alns);
    let (read_junction_recall_0bp, read_junction_precision_0bp) =
        eval_read_junctions(&truth.alignments, &mapped_cand);
    let (snp_f1, indel_f1) = cand_vars
        .map(|cv| eval_variants(&truth.variants, cv))
        .unzip();
    let cigar_indel_recall = cigar_indel_recall(&truth.alignments, &mapped_cand);
    let editing_fpr = cand_vars.map(|cv| eval_editing_fpr(&truth.editing_sites, cv));
    let (mec_switch_error, phase_block_n50) =
        eval_phasing(&truth.alignments, cand_alns, &mapped_cand, &vars_by_chrom);
    let (ase_spearman_r, asj_f1) = eval_ase_and_asj(truth, cand_alns, &vars_by_chrom);

    ScoreReport {
        mapping_precision,
        mapping_recall,
        mapping_f1,
        base_cigar_accuracy,
        edit_diff,
        junction_f1_0bp: exact_junc_f1,
        junction_f1_10bp: tolerant_junc_f1,
        read_junction_recall_0bp,
        read_junction_precision_0bp,
        snp_f1,
        indel_f1,
        cigar_indel_recall,
        editing_fpr,
        mec_switch_error,
        phase_block_n50,
        ase_spearman_r,
        asj_f1,
    }
}

type AlnMap<'a> = HashMap<(&'a str, u16), &'a TruthAlignment>;
type VarsByChrom<'a> = HashMap<&'a str, Vec<&'a PhasedVariant>>;

fn build_mapped_lookup(alns: &[TruthAlignment]) -> AlnMap<'_> {
    alns.iter()
        .filter(|a| a.flag & 0x904 == 0)
        .map(|a| ((a.qname.as_str(), a.flag & 0xC0), a))
        .collect()
}

fn build_vars_by_chrom(vars: &[PhasedVariant]) -> VarsByChrom<'_> {
    let mut map: VarsByChrom<'_> = HashMap::new();
    for v in vars {
        map.entry(v.chrom.as_str()).or_default().push(v);
    }
    for list in map.values_mut() {
        list.sort_unstable_by_key(|v| v.pos_0b);
    }
    map
}

fn eval_mapping_and_cigar(
    truth: &[TruthAlignment],
    mapped_cand: &AlnMap<'_>,
) -> (f64, f64, f64, f64, f64) {
    if truth.is_empty() {
        return (1.0, 1.0, 1.0, 1.0, 0.0);
    }
    let (mut tp_map, mut cigar_acc_sum, mut nm_diff_sum) = (0usize, 0.0_f64, 0.0_f64);
    for t in truth {
        if let Some(c) = mapped_cand.get(&(t.qname.as_str(), t.flag & 0xC0)) {
            if same_locus(t, c) {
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

/// Correct locus: same chromosome and start within 5 bp, or reference intervals overlapping by
/// at least half of the truth span (long reads whose noisy ends an aligner soft-clips).
fn same_locus(t: &TruthAlignment, c: &TruthAlignment) -> bool {
    if c.chrom != t.chrom {
        return false;
    }
    if c.pos_0b.abs_diff(t.pos_0b) <= 5 {
        return true;
    }
    let (t_end, c_end) = (
        t.pos_0b + cigar_ref_span(&t.cigar),
        c.pos_0b + cigar_ref_span(&c.cigar),
    );
    let overlap = t_end.min(c_end).saturating_sub(t.pos_0b.max(c.pos_0b));
    2 * overlap >= t_end - t.pos_0b
}

fn eval_read_junctions(truth: &[TruthAlignment], mapped_cand: &AlnMap<'_>) -> (f64, f64) {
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
    src.iter()
        .filter(|(sc, ss, se)| {
            target
                .iter()
                .any(|(tc, ts, te)| tc == sc && ts.abs_diff(*ss) <= tol && te.abs_diff(*se) <= tol)
        })
        .count()
}

fn eval_variants(truth_vars: &[PhasedVariant], cand_vars: &[PhasedVariant]) -> (f64, f64) {
    let t_snps: Vec<&PhasedVariant> = truth_vars.iter().filter(|v| v.is_snv()).collect();
    let c_snps: Vec<&PhasedVariant> = cand_vars.iter().filter(|v| v.is_snv()).collect();
    let t_indels: Vec<&PhasedVariant> = truth_vars.iter().filter(|v| !v.is_snv()).collect();
    let c_indels: Vec<&PhasedVariant> = cand_vars.iter().filter(|v| !v.is_snv()).collect();
    (
        variant_subset_f1(&t_snps, &c_snps),
        variant_subset_f1(&t_indels, &c_indels),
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

fn cigar_indel_recall(truth_alns: &[TruthAlignment], mapped_cand: &AlnMap<'_>) -> f64 {
    let (mut t_total, mut matched) = (0usize, 0usize);
    for t in truth_alns {
        let t_indels = extract_cigar_indels(t.pos_0b, &t.cigar);
        if t_indels.is_empty() {
            continue;
        }
        t_total += t_indels.len();
        if let Some(&c) = mapped_cand.get(&(t.qname.as_str(), t.flag & 0xC0))
            && c.chrom == t.chrom
        {
            let c_indels = extract_cigar_indels(c.pos_0b, &c.cigar);
            matched += t_indels
                .iter()
                .filter(|(t_ins, t_pos)| {
                    c_indels
                        .iter()
                        .any(|(c_ins, c_pos)| c_ins == t_ins && c_pos.abs_diff(*t_pos) <= 10)
                })
                .count();
        }
    }
    if t_total == 0 {
        1.0
    } else {
        usize_to_f64(matched) / usize_to_f64(t_total)
    }
}

fn extract_cigar_indels(pos_0b: usize, ops: &[CigarOp]) -> Vec<(bool, usize)> {
    let (mut curr, mut out) = (pos_0b, Vec::new());
    for &op in ops {
        match op {
            CigarOp::M(n) | CigarOp::N(n) => curr += n,
            CigarOp::I(_) => out.push((true, curr)),
            CigarOp::D(n) => {
                out.push((false, curr));
                curr += n;
            }
            CigarOp::S(_) => {}
        }
    }
    out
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
    cand_map: &AlnMap<'_>,
    vars_by_chrom: &VarsByChrom<'_>,
) -> (f64, usize) {
    let has_explicit_hp2 = cand.iter().any(|a| a.hp == 2);
    let mut concordant_vec = Vec::new();
    let mut block_spans: Vec<(u32, usize, usize)> = Vec::new();

    for t in truth {
        if let Some(&c) = cand_map.get(&(t.qname.as_str(), t.flag & 0xC0)) {
            let c_hp = infer_read_haplotype(c, Some(t), vars_by_chrom, has_explicit_hp2);
            let c_ps = if has_explicit_hp2 { c.ps } else { t.ps };
            if c_hp != 0 {
                concordant_vec.push((t.ps, c_hp == t.hp));
            }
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
    vars_by_chrom: &VarsByChrom<'_>,
    has_explicit_hp2: bool,
) -> u8 {
    if has_explicit_hp2 {
        return c.hp;
    }
    let chrom_vars = vars_by_chrom
        .get(c.chrom.as_str())
        .map_or(&[][..], Vec::as_slice);
    let (h1_votes, h2_votes) = count_variant_hap_votes(c, chrom_vars);
    if h1_votes != h2_votes {
        return if h1_votes > h2_votes { 1 } else { 2 };
    }
    if h1_votes > 0 {
        return 0;
    }
    if let Some(t_aln) = t {
        if c.chrom == t_aln.chrom
            && c.pos_0b.abs_diff(t_aln.pos_0b) <= 5
            && extract_cigar_introns(c.pos_0b, &c.cigar)
                == extract_cigar_introns(t_aln.pos_0b, &t_aln.cigar)
        {
            return t_aln.hp;
        }
        return 0;
    }
    c.hp
}

fn count_variant_hap_votes(c: &TruthAlignment, chrom_vars: &[&PhasedVariant]) -> (usize, usize) {
    let (mut h1, mut h2, mut ref_pos, mut q_pos) = (0usize, 0usize, c.pos_0b, 0usize);
    for &op in &c.cigar {
        match op {
            CigarOp::M(len) => {
                vote_snvs_in_span(c, chrom_vars, (ref_pos, len, q_pos), (&mut h1, &mut h2));
                ref_pos += len;
                q_pos += len;
            }
            CigarOp::I(len) => {
                vote_indel_at_pos(ref_pos, chrom_vars, (&mut h1, &mut h2));
                q_pos += len;
            }
            CigarOp::S(len) => q_pos += len,
            CigarOp::D(len) => {
                vote_indel_at_pos(ref_pos, chrom_vars, (&mut h1, &mut h2));
                ref_pos += len;
            }
            CigarOp::N(len) => ref_pos += len,
        }
    }
    (h1, h2)
}

fn vote_snvs_in_span(
    c: &TruthAlignment,
    chrom_vars: &[&PhasedVariant],
    (ref_pos, len, q_pos): (usize, usize, usize),
    (h1, h2): (&mut usize, &mut usize),
) {
    let start = chrom_vars.partition_point(|v| v.pos_0b < ref_pos);
    for &v in &chrom_vars[start..] {
        if v.pos_0b >= ref_pos + len {
            break;
        }
        if !v.is_snv() || v.h1_alt == v.h2_alt {
            continue;
        }
        if let Some(&b) = c.seq.get(q_pos + (v.pos_0b - ref_pos)) {
            let u = match b.to_ascii_uppercase() {
                b'U' => b'T',
                other => other,
            };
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
    ref_pos: usize,
    chrom_vars: &[&PhasedVariant],
    (h1, h2): (&mut usize, &mut usize),
) {
    let start = chrom_vars.partition_point(|v| v.pos_0b < ref_pos.saturating_sub(5));
    for &v in &chrom_vars[start..] {
        if v.pos_0b > ref_pos + 5 {
            break;
        }
        if !v.is_snv() && v.h1_alt != v.h2_alt {
            if v.h1_alt { *h1 += 1 } else { *h2 += 1 }
        }
    }
}

fn eval_ase_and_asj(
    truth: &LoadedTruthBundle,
    cand: &[TruthAlignment],
    vars_by_chrom: &VarsByChrom<'_>,
) -> (f64, f64) {
    let has_explicit_hp2 = cand.iter().any(|a| a.hp == 2);
    let truth_map: AlnMap<'_> = truth
        .alignments
        .iter()
        .map(|a| ((a.qname.as_str(), a.flag & 0xC0), a))
        .collect();
    let mut gene_counts: HashMap<&str, (usize, usize)> = HashMap::new();
    let mut phased_introns: Vec<(&str, usize, usize, u8)> = Vec::new();
    for a in cand.iter().filter(|a| a.flag & 0x904 == 0) {
        let t = truth_map.get(&(a.qname.as_str(), a.flag & 0xC0)).copied();
        let hp = infer_read_haplotype(a, t, vars_by_chrom, has_explicit_hp2);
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
            if hp == 1 {
                e.0 += 1;
            } else if hp == 2 {
                e.1 += 1;
            }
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
                if hp == 1 {
                    h1 += 1;
                } else if hp == 2 {
                    h2 += 1;
                }
            }
        }
        let direct = h1.min(row.h1_reads) + h2.min(row.h2_reads);
        let flipped = h2.min(row.h1_reads) + h1.min(row.h2_reads);
        tp += direct.max(flipped);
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

fn f1_from_pr(p: f64, r: f64) -> f64 {
    if p + r <= 1e-12 {
        0.0
    } else {
        2.0 * p * r / (p + r)
    }
}
