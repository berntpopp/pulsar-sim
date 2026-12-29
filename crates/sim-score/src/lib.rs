//! `sim-score` — Truth-vs-alignment and variant/phasing/splicing evaluator for `pulsar-sim`.

use std::collections::HashMap;
use std::path::Path;

mod cand_arena;
mod cohort_score;
mod compact;
mod fusion_score;
mod indel_norm;
mod junction_score;
mod junction_set;
mod perturb;
mod stratified;

pub use cohort_score::{
    CallFormat, CountAgreement, CountScore, OutlierScore, score_counts, score_outliers,
};
pub use fusion_score::{FusionRecall, FusionScore, score_fusions};
pub use junction_score::{
    JunctionClassScore, JunctionCountScore, score_junction_counts, true_junction_counts,
};
pub use perturb::{
    perturb_drop_indel, perturb_editing_false_snp, perturb_shift_junction, perturb_swap_hp,
    perturb_unmap_mate,
};
pub use stratified::{StratifiedScore, VariantStratumScore};

use compact::{CompactScorer, push_alignment};
use indel_norm::indel_subset_f1;
use serde::{Deserialize, Serialize};
use sim_core::math::usize_to_f64;
use sim_core::{CigarOp, PhasedVariant, RnaEditingSite, SimError, TruthAlignment, cigar_ref_span};
use sim_io::{
    LoadedTruthBundle, io_err, load_truth_meta, parse_vcf_file, truth_alignment_path,
    visit_sam_or_bam,
};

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
    /// Stratified variant accuracy (`dp8`, `near_sj`, `homopolymer_flank`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub stratified: Option<StratifiedScore>,
}

/// Score a candidate SAM/BAM file (and optional VCF) against a simulation truth directory on disk.
///
/// Streams both the candidate SAM/BAM (into a compact `40 B/rec` arena) and `truth.bam` directly,
/// keeping peak RSS bounded (`< 3 GiB` on 10M PE).
pub fn score_from_paths(
    truth_dir: impl AsRef<Path>,
    cand_sam: impl AsRef<Path>,
    cand_vcf: Option<&Path>,
) -> Result<ScoreReport, SimError> {
    let dir = truth_dir.as_ref();
    let truth = load_truth_meta(dir)?;
    let cand_vars = cand_vcf.map(parse_vcf_file).transpose()?;
    let mut scorer = CompactScorer::new(&truth, cand_vars.as_deref());
    let het_chroms: std::collections::HashSet<&str> = cand_vars
        .as_deref()
        .unwrap_or(&truth.variants)
        .iter()
        .map(|v| v.chrom.as_str())
        .collect();
    visit_sam_or_bam(
        cand_sam,
        |flag, chrom| flag & 0x904 == 0 && het_chroms.contains(chrom),
        |view| scorer.push_cand(view),
    )?;
    visit_sam_or_bam(
        truth_alignment_path(dir),
        |_, _| false,
        |view| scorer.push_truth(view),
    )?;
    let ref_fa = dir.join("reference.fa");
    scorer.finish(ref_fa.exists().then_some(ref_fa.as_path()))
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
    let mut scorer = CompactScorer::new(truth, cand_vars);
    let mut cigar_buf = Vec::with_capacity(16);
    for a in cand_alns {
        push_alignment(a, &mut cigar_buf, |v| scorer.push_cand(v));
    }
    for a in &truth.alignments {
        push_alignment(a, &mut cigar_buf, |v| scorer.push_truth(v));
    }
    // `fasta_path = None` cannot perform I/O, so `finish` is infallible here.
    scorer.finish(None).unwrap_or_else(|_| empty_report())
}

const fn empty_report() -> ScoreReport {
    ScoreReport {
        mapping_precision: 0.0,
        mapping_recall: 0.0,
        mapping_f1: 0.0,
        base_cigar_accuracy: 0.0,
        edit_diff: 0.0,
        junction_f1_0bp: 0.0,
        junction_f1_10bp: 0.0,
        read_junction_recall_0bp: 0.0,
        read_junction_precision_0bp: 0.0,
        snp_f1: None,
        indel_f1: None,
        cigar_indel_recall: 0.0,
        editing_fpr: None,
        mec_switch_error: 0.0,
        phase_block_n50: 0,
        ase_spearman_r: 0.0,
        asj_f1: 0.0,
        stratified: None,
    }
}

pub(crate) fn read_cigar_base_accuracy_parts(
    (t_cid, t_pos, t_cigar): (u32, usize, &[CigarOp]),
    (c_cid, c_pos, c_cigar): (u32, usize, &[CigarOp]),
) -> f64 {
    if c_cid != t_cid {
        return 0.0;
    }
    if c_pos == t_pos && c_cigar == t_cigar {
        return 1.0;
    }
    let (t_steps, t_del, t_ins) = expand_cigar_steps(t_pos, t_cigar);
    let (c_steps, c_del, c_ins) = expand_cigar_steps(c_pos, c_cigar);
    let denom = t_steps.len().max(c_steps.len()) + t_del.abs_diff(c_del) + t_ins.abs_diff(c_ins);
    if denom == 0 {
        return 1.0;
    }
    let matched = t_steps
        .iter()
        .zip(c_steps.iter())
        .filter(|((t_op, t_p), (c_op, c_p))| {
            t_op == c_op && (*t_op == 'S' || t_p.abs_diff(*c_p) <= 5)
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

/// Correct locus: same chromosome and start within 5 bp, or reference intervals overlapping by
/// at least half of the truth span (long reads whose noisy ends an aligner soft-clips).
pub(crate) fn same_locus_parts(
    (t_cid, t_pos, t_cigar): (u32, usize, &[CigarOp]),
    (c_cid, c_pos, c_cigar): (u32, usize, &[CigarOp]),
) -> bool {
    if c_cid != t_cid {
        return false;
    }
    if c_pos.abs_diff(t_pos) <= 5 {
        return true;
    }
    let (t_end, c_end) = (
        t_pos + cigar_ref_span(t_cigar),
        c_pos + cigar_ref_span(c_cigar),
    );
    let overlap = t_end.min(c_end).saturating_sub(t_pos.max(c_pos));
    2 * overlap >= t_end - t_pos
}

pub(crate) fn eval_variants(
    truth_vars: &[PhasedVariant],
    cand_vars: &[PhasedVariant],
) -> (f64, f64) {
    let t_snps: Vec<&PhasedVariant> = truth_vars.iter().filter(|v| v.is_snv()).collect();
    let c_snps: Vec<&PhasedVariant> = cand_vars.iter().filter(|v| v.is_snv()).collect();
    let t_indels: Vec<&PhasedVariant> = truth_vars.iter().filter(|v| !v.is_snv()).collect();
    let c_indels: Vec<&PhasedVariant> = cand_vars.iter().filter(|v| !v.is_snv()).collect();
    (
        variant_subset_prf(&t_snps, &c_snps).2,
        indel_subset_f1(&t_indels, &c_indels),
    )
}

type SnpKey<'a> = (&'a str, usize, Vec<u8>, Vec<u8>);

fn snp_key(v: &PhasedVariant) -> SnpKey<'_> {
    (
        v.chrom.as_str(),
        v.pos_0b,
        v.ref_bases.to_ascii_uppercase(),
        v.alt_bases.to_ascii_uppercase(),
    )
}

pub(crate) fn variant_subset_prf(
    truth: &[&PhasedVariant],
    cand: &[&PhasedVariant],
) -> (f64, f64, f64) {
    if truth.is_empty() && cand.is_empty() {
        return (1.0, 1.0, 1.0);
    }
    let mut avail: HashMap<SnpKey<'_>, usize> = HashMap::new();
    for &t in truth {
        *avail.entry(snp_key(t)).or_default() += 1;
    }
    let mut tp = 0usize;
    for &c in cand {
        if let Some(left) = avail.get_mut(&snp_key(c))
            && *left > 0
        {
            *left -= 1;
            tp += 1;
        }
    }
    let p = usize_to_f64(tp) / usize_to_f64(cand.len().max(1));
    let r = usize_to_f64(tp) / usize_to_f64(truth.len().max(1));
    (p, r, f1_from_pr(p, r))
}

/// One CIGAR indel: `(is_insertion, ref_pos_0b, length, read_offset)`.
pub(crate) type CigarIndel = (bool, usize, usize, usize);

/// Same indel type and either within `+-10 bp`, or the same-length event shifted along the same
/// alignment diagonals (`delta ref == delta read`) — e.g. a homopolymer/tandem-repeat indel placed
/// at another equivalent offset. Reference-free, so representation-invariant for any repeat length.
pub(crate) fn same_indel_event(t: &CigarIndel, c: &CigarIndel) -> bool {
    t.0 == c.0 && (c.1.abs_diff(t.1) <= 10 || (c.2 == t.2 && c.1 + t.3 == t.1 + c.3))
}

pub(crate) fn extract_cigar_indels(pos_0b: usize, ops: &[CigarOp]) -> Vec<CigarIndel> {
    let (mut curr, mut q, mut out) = (pos_0b, 0, Vec::new());
    for &op in ops {
        match op {
            CigarOp::M(n) => {
                curr += n;
                q += n;
            }
            CigarOp::N(n) => curr += n,
            CigarOp::I(n) => {
                out.push((true, curr, n, q));
                q += n;
            }
            CigarOp::D(n) => {
                out.push((false, curr, n, q));
                curr += n;
            }
            CigarOp::S(n) => q += n,
        }
    }
    out
}

pub(crate) fn eval_editing_fpr(sites: &[RnaEditingSite], cand_vars: &[PhasedVariant]) -> f64 {
    if sites.is_empty() {
        return 0.0;
    }
    let called: std::collections::HashSet<(&str, usize)> = cand_vars
        .iter()
        .map(|v| (v.chrom.as_str(), v.pos_0b))
        .collect();
    let fp = sites
        .iter()
        .filter(|s| called.contains(&(s.chrom.as_str(), s.pos_0b)))
        .count();
    usize_to_f64(fp) / usize_to_f64(sites.len())
}

pub(crate) fn compute_block_n50(block_spans: Vec<(u32, usize, usize)>) -> usize {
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

pub(crate) fn vote_snvs_in_span_seq(
    seq: &[u8],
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
        if let Some(&b) = seq.get(q_pos + (v.pos_0b - ref_pos)) {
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

pub(crate) fn vote_indel_at_pos(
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

pub(crate) fn f1_from_pr(p: f64, r: f64) -> f64 {
    if p + r <= 1e-12 {
        0.0
    } else {
        2.0 * p * r / (p + r)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn repeat_shifted_indel_counts_as_recovered() {
        let t = extract_cigar_indels(100, &[CigarOp::M(50), CigarOp::D(2), CigarOp::M(100)]);
        let c = extract_cigar_indels(
            105,
            &[CigarOp::S(5), CigarOp::M(65), CigarOp::D(2), CigarOp::M(80)],
        );
        assert_eq!((t[0], c[0]), ((false, 150, 2, 50), (false, 170, 2, 70)));
        assert!(same_indel_event(&t[0], &c[0]));
        assert!(
            !same_indel_event(&t[0], &(false, 170, 3, 70)),
            "length differs"
        );
        assert!(
            !same_indel_event(&t[0], &(false, 170, 2, 50)),
            "different diagonal"
        );
        assert!(
            !same_indel_event(&t[0], &(true, 150, 2, 50)),
            "type differs"
        );
        assert!(
            same_indel_event(&t[0], &(false, 158, 5, 9)),
            "legacy +-10 bp window kept"
        );
    }

    #[test]
    fn score_from_paths_populates_stratified_dp8_near_sj_and_homopolymer() {
        let dir = std::env::temp_dir().join("pulsar_sim_score_stratified");
        let _ = std::fs::remove_dir_all(&dir);
        let mut cfg = sim_core::SimConfig::for_mode(sim_core::ReadMode::Sr);
        cfg.read_count = 300;
        cfg.out_dir = dir.clone();
        let run = sim_core::simulate_run(&cfg, None, None).expect("sim");
        sim_io::write_simulation_outputs(&cfg, &run).expect("write");
        let vcf = dir.join("truth_variants.vcf");
        let mut rep = score_from_paths(&dir, dir.join("truth.bam"), Some(&vcf)).expect("score");
        let st = rep.stratified.take().expect("stratified");
        assert!(st.dp8.n_truth_snp > 0);
        assert!((st.dp8.snp_f1.expect("dp8 snp") - 1.0).abs() < 1e-12);
        assert!(st.homopolymer_flank.is_some());
        let bundle = sim_io::load_truth_bundle(&dir).expect("bundle");
        let mut b_rep = score_bundle(&bundle, &bundle.alignments, Some(&bundle.variants));
        b_rep.stratified = None;
        assert_eq!(rep, b_rep, "all 17 base metrics must be bit-identical");
        let _ = std::fs::remove_dir_all(&dir);
    }
}
