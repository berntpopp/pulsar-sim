//! Learnable empirical sequencing and expression profiles (`Geuvadis`, `SG-NEx`, `GIAB`, or user BAM/SAM).

use std::collections::HashMap;

use serde::{Deserialize, Serialize};

use crate::cigar::{CigarOp, TruthAlignment};
use crate::config::{ReadMode, SimError};
use crate::math::usize_to_f64;

/// Empirical sequencing, error, splicing, and expression profile learned from or calibrated to real data.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct EmpiricalProfile {
    /// Human-readable dataset or platform profile identifier.
    pub profile_name: String,
    /// Characteristic read length in bases (for short reads).
    pub read_len: usize,
    /// Mean cDNA fragment length for paired-end short reads.
    pub frag_len_mean: f64,
    /// Standard deviation of cDNA fragment length for paired-end short reads.
    pub frag_len_sd: f64,
    /// Log-normal mean parameter `mu_log` for long-read aligned lengths.
    pub long_read_log_mu: f64,
    /// Log-normal standard deviation `sigma_log` for long-read aligned lengths.
    pub long_read_log_sigma: f64,
    /// Beta distribution `alpha` parameter for direct-RNA 3'->5' truncation.
    pub drna_trunc_alpha: f64,
    /// Beta distribution `beta` parameter for direct-RNA 3'->5' truncation.
    pub drna_trunc_beta: f64,
    /// Mean Phred quality score at the 5' end of the read.
    pub qual_mean_5p: f64,
    /// Quadratic Phred quality decay magnitude toward the 3' end.
    pub qual_decay_3p: f64,
    /// Per-base Phred quality standard deviation.
    pub qual_sd: f64,
    /// Per-base substitution sequencing error rate.
    pub sub_rate: f64,
    /// Per-base insertion sequencing error rate.
    pub ins_rate: f64,
    /// Per-base deletion sequencing error rate.
    pub del_rate: f64,
    /// Homopolymer (`>= 4 bp`) indel rate multiplier.
    pub homopolymer_indel_multiplier: f64,
    /// Empirical short-indel length probabilities for `[1bp, 2bp, 3bp, >=4bp]`.
    pub indel_len_probs: [f64; 4],
    /// Canonical `GT-AG` splice dinucleotide fraction.
    pub gt_ag_fraction: f64,
    /// Non-canonical `GC-AG` splice dinucleotide fraction.
    pub gc_ag_fraction: f64,
    /// Log-space mean gene expression level.
    pub expr_log_mu: f64,
    /// Log-space standard deviation of gene expression.
    pub expr_log_sigma: f64,
    /// Negative-Binomial biological overdispersion parameter `r`.
    pub nb_dispersion: f64,
    /// Mean soft-clipped 3' poly(A) tail length in bases.
    pub polya_mean_len: f64,
    /// Fraction of unspliced nascent pre-mRNA / intronic background reads.
    pub pre_mrna_fraction: f64,
    /// Fraction of reads with cDNA ligation chimeras or adapter soft-clips.
    pub chimera_rate: f64,
    /// Fraction of reads that are PCR duplicates of preceding fragments.
    pub pcr_dup_rate: f64,
    /// Quadratic fragment/isoform GC survival curve strength around `GC = 0.50`.
    pub gc_bias_strength: f64,
}

impl Default for EmpiricalProfile {
    fn default() -> Self {
        Self::for_mode(ReadMode::Sr)
    }
}

impl EmpiricalProfile {
    /// Construct a pre-calibrated empirical reference profile for the given `ReadMode`.
    #[must_use]
    pub fn for_mode(mode: ReadMode) -> Self {
        let base = base_sr_profile();
        match mode {
            ReadMode::Sr => base,
            ReadMode::OntCdna => Self {
                profile_name: String::from("SG-NEx-Hct116-directcDNA"),
                qual_mean_5p: 19.5,
                qual_decay_3p: 0.0,
                qual_sd: 3.0,
                sub_rate: 0.010,
                ins_rate: 0.005,
                del_rate: 0.007,
                homopolymer_indel_multiplier: 3.5,
                polya_mean_len: 18.0,
                ..base
            },
            ReadMode::OntDrna => Self {
                profile_name: String::from("ONT-HG002-RNA004-PolyA-1"),
                qual_mean_5p: 23.0,
                qual_decay_3p: 0.0,
                qual_sd: 9.0,
                sub_rate: 0.0067,
                ins_rate: 0.0031,
                del_rate: 0.0055,
                homopolymer_indel_multiplier: 5.7,
                polya_mean_len: 20.0,
                ..base
            },
            ReadMode::Hifi => Self {
                profile_name: String::from("PacBio-Kinnex-FLRNA-Revio-HG002"),
                qual_mean_5p: 38.0,
                qual_decay_3p: 0.0,
                qual_sd: 1.5,
                sub_rate: 0.000_5,
                ins_rate: 0.000_56,
                del_rate: 0.000_29,
                homopolymer_indel_multiplier: 11.2,
                polya_mean_len: 16.0,
                ..base
            },
        }
    }

    /// Deserialize an `EmpiricalProfile` from a TOML string.
    pub fn from_toml_str(raw: &str) -> Result<Self, SimError> {
        toml::from_str(raw).map_err(|e| SimError::Serialization(e.to_string()))
    }

    /// Serialize this `EmpiricalProfile` to a formatted TOML string.
    pub fn to_toml_string(&self) -> Result<String, SimError> {
        toml::to_string_pretty(self).map_err(|e| SimError::Serialization(e.to_string()))
    }
}

fn base_sr_profile() -> EmpiricalProfile {
    EmpiricalProfile {
        profile_name: String::from("Geuvadis-ERR188383-Illumina-PE"),
        read_len: 150,
        frag_len_mean: 320.0,
        frag_len_sd: 35.0,
        long_read_log_mu: 6.25,
        long_read_log_sigma: 0.25,
        drna_trunc_alpha: 2.2,
        drna_trunc_beta: 2.8,
        qual_mean_5p: 35.5,
        qual_decay_3p: 3.5,
        qual_sd: 2.2,
        sub_rate: 0.002,
        ins_rate: 0.0005,
        del_rate: 0.0005,
        homopolymer_indel_multiplier: 3.0,
        indel_len_probs: [0.74, 0.14, 0.07, 0.05],
        gt_ag_fraction: 0.965,
        gc_ag_fraction: 0.030,
        expr_log_mu: 4.8,
        expr_log_sigma: 0.65,
        nb_dispersion: 25.0,
        polya_mean_len: 0.0,
        pre_mrna_fraction: 0.0,
        chimera_rate: 0.0,
        pcr_dup_rate: 0.0,
        gc_bias_strength: 0.0,
    }
}

/// Learn an `EmpiricalProfile` directly from a slice of SAM/BAM alignment records.
#[must_use]
pub fn learn_profile_from_alignments(name: &str, alns: &[TruthAlignment]) -> EmpiricalProfile {
    let mapped: Vec<&TruthAlignment> = alns.iter().filter(|a| a.flag & 0x904 == 0).collect();
    if mapped.is_empty() {
        return EmpiricalProfile {
            profile_name: String::from(name),
            ..EmpiricalProfile::default()
        };
    }
    let (read_len, frag_len_mean, frag_len_sd, long_read_log_mu, long_read_log_sigma) =
        learn_length_stats(&mapped);
    let (qual_mean_5p, qual_decay_3p, qual_sd) = learn_quality_stats(&mapped);
    let (sub_rate, ins_rate, del_rate, indel_len_probs) = learn_error_and_indel_stats(&mapped);
    let (expr_log_mu, expr_log_sigma, nb_dispersion) = learn_expression_stats(&mapped);
    let (polya_mean_len, pre_mrna_fraction, chimera_rate, pcr_dup_rate) =
        learn_artifact_stats(alns, &mapped);

    EmpiricalProfile {
        profile_name: String::from(name),
        read_len,
        frag_len_mean,
        frag_len_sd,
        long_read_log_mu,
        long_read_log_sigma,
        drna_trunc_alpha: 2.2,
        drna_trunc_beta: 2.8,
        qual_mean_5p,
        qual_decay_3p,
        qual_sd,
        sub_rate,
        ins_rate,
        del_rate,
        homopolymer_indel_multiplier: 3.0,
        indel_len_probs,
        gt_ag_fraction: 0.965,
        gc_ag_fraction: 0.030,
        expr_log_mu,
        expr_log_sigma,
        nb_dispersion,
        polya_mean_len,
        pre_mrna_fraction,
        chimera_rate,
        pcr_dup_rate,
        gc_bias_strength: 0.0,
    }
}

fn learn_artifact_stats(
    all_alns: &[TruthAlignment],
    mapped: &[&TruthAlignment],
) -> (f64, f64, f64, f64) {
    let mut soft_clip_sum = 0usize;
    let mut soft_clip_cnt = 0usize;
    let mut chimera_cnt = all_alns.iter().filter(|a| a.flag & 0x800 != 0).count();
    let mut pre_mrna_cnt = 0usize;
    let mut dup_cnt = 0usize;
    let mut prev_coord: Option<(&str, usize, i32)> = None;

    for a in mapped {
        if a.tx_id.ends_with("_PRE") {
            pre_mrna_cnt += 1;
        }
        if a.flag & 0x80 == 0 {
            let coord = (a.chrom.as_str(), a.pos_0b, a.tlen);
            if prev_coord == Some(coord) || a.flag & 0x400 != 0 {
                dup_cnt += 1;
            }
            prev_coord = Some(coord);
        }
        for &op in &a.cigar {
            if let CigarOp::S(n) = op {
                soft_clip_sum += n;
                soft_clip_cnt += 1;
                if n >= 28 {
                    chimera_cnt += 1;
                }
            }
        }
    }
    let polya_mean = if soft_clip_cnt > 0 {
        usize_to_f64(soft_clip_sum) / usize_to_f64(soft_clip_cnt)
    } else {
        0.0
    };
    let n_primary = mapped.iter().filter(|a| a.flag & 0x80 == 0).count().max(1);
    let denom = usize_to_f64(n_primary);
    (
        polya_mean.clamp(0.0, 200.0),
        (usize_to_f64(pre_mrna_cnt) / denom).clamp(0.0, 0.5),
        (usize_to_f64(chimera_cnt) / denom).clamp(0.0, 0.25),
        (usize_to_f64(dup_cnt) / denom).clamp(0.0, 0.5),
    )
}

fn learn_length_stats(mapped: &[&TruthAlignment]) -> (usize, f64, f64, f64, f64) {
    let mut seq_lens: Vec<usize> = mapped.iter().map(|a| a.seq.len()).collect();
    seq_lens.sort_unstable();
    let read_len = seq_lens[seq_lens.len().div_euclid(2)].max(30);

    // Unspliced R1 records only, robust log-normal: on RNA-seq genome alignments TLEN spans every intron
    // between the mates, so a plain mean is dominated by intron lengths (it hit the 1000 bp clamp, H13).
    let mut tlens: Vec<f64> = mapped
        .iter()
        .filter(|a| a.tlen > 0 && a.flag & 0x40 != 0)
        .filter(|a| !a.cigar.iter().any(|op| matches!(op, CigarOp::N(_))))
        .map(|a| f64::from(a.tlen))
        .collect();
    let (frag_mean, frag_sd) = lognormal_from_quartiles(&mut tlens).unwrap_or((320.0, 35.0));

    let log_aligned: Vec<f64> = mapped
        .iter()
        .map(|a| {
            let aligned: usize = a
                .cigar
                .iter()
                .map(|op| match *op {
                    CigarOp::M(n) | CigarOp::I(n) => n,
                    _ => 0,
                })
                .sum();
            usize_to_f64(aligned.max(30)).ln()
        })
        .collect();
    let (log_mu, log_sigma) = mean_and_sd(&log_aligned);
    (
        read_len,
        frag_mean.clamp(120.0, 1000.0),
        frag_sd.clamp(10.0, 200.0),
        log_mu.clamp(4.0, 9.0),
        log_sigma.clamp(0.10, 1.5),
    )
}

fn learn_quality_stats(mapped: &[&TruthAlignment]) -> (f64, f64, f64) {
    let mut q_5p = Vec::new();
    let mut q_3p = Vec::new();
    let mut q_all = Vec::new();
    for a in mapped.iter().take(200) {
        let len = a.qual.len().max(1);
        for (i, &qb) in a.qual.iter().enumerate() {
            let q = f64::from(qb.saturating_sub(33));
            q_all.push(q);
            if i * 4 < len {
                q_5p.push(q);
            } else if i * 4 >= len * 3 {
                q_3p.push(q);
            }
        }
    }
    let (mean_all, sd_all) = mean_and_sd(&q_all);
    let mean_5p = if q_5p.is_empty() {
        mean_all
    } else {
        q_5p.iter().sum::<f64>() / usize_to_f64(q_5p.len())
    };
    let mean_3p = if q_3p.is_empty() {
        mean_all
    } else {
        q_3p.iter().sum::<f64>() / usize_to_f64(q_3p.len())
    };
    let decay = (mean_5p - mean_3p).max(0.0);
    (
        mean_5p.clamp(10.0, 41.0),
        decay.clamp(0.0, 12.0),
        sd_all.clamp(1.0, 6.0),
    )
}

fn learn_error_and_indel_stats(mapped: &[&TruthAlignment]) -> (f64, f64, f64, [f64; 4]) {
    let (mut tot_bases, mut ins_ev, mut del_ev, mut sub_b) = (0usize, 0usize, 0usize, 0usize);
    let mut bins = [0.74 * 16.0, 0.14 * 16.0, 0.07 * 16.0, 0.05 * 16.0];
    for a in mapped {
        let (mut r_ins_b, mut r_del_b) = (0usize, 0usize);
        for &op in &a.cigar {
            match op {
                CigarOp::M(n) => tot_bases += n,
                CigarOp::I(n) => {
                    tot_bases += n;
                    ins_ev += 1;
                    r_ins_b += n;
                    bins[(n.saturating_sub(1)).min(3)] += 1.0;
                }
                CigarOp::D(n) => {
                    del_ev += 1;
                    r_del_b += n;
                    bins[(n.saturating_sub(1)).min(3)] += 1.0;
                }
                _ => {}
            }
        }
        sub_b += (a.nm as usize).saturating_sub(r_ins_b + r_del_b);
    }
    let denom = usize_to_f64(tot_bases.max(1));
    let sub_rate = (usize_to_f64(sub_b) / denom).clamp(0.0005, 0.05);
    let ins_rate = (usize_to_f64(ins_ev) / denom).clamp(0.0002, 0.03);
    let del_rate = (usize_to_f64(del_ev) / denom).clamp(0.0002, 0.03);
    let bin_sum: f64 = bins.iter().sum();
    let probs = if bin_sum >= 4.0 {
        [
            bins[0] / bin_sum,
            bins[1] / bin_sum,
            bins[2] / bin_sum,
            bins[3] / bin_sum,
        ]
    } else {
        [0.74, 0.14, 0.07, 0.05]
    };
    (sub_rate, ins_rate, del_rate, probs)
}

fn learn_expression_stats(mapped: &[&TruthAlignment]) -> (f64, f64, f64) {
    let mut counts: HashMap<&str, usize> = HashMap::new();
    for a in mapped.iter().filter(|a| a.flag & 0x80 == 0) {
        let key = if a.gene_id.is_empty() {
            a.chrom.as_str()
        } else {
            a.gene_id.as_str()
        };
        *counts.entry(key).or_insert(0) += 1;
    }
    let vals: Vec<f64> = counts.values().map(|&c| usize_to_f64(c.max(1))).collect();
    let log_vals: Vec<f64> = vals.iter().map(|v| v.ln()).collect();
    let (mean_c, sd_c) = mean_and_sd(&vals);
    let (log_mu, log_sd) = mean_and_sd(&log_vals);
    let var = sd_c * sd_c;
    let disp = if var > mean_c + 1e-3 {
        (mean_c * mean_c / (var - mean_c)).clamp(2.0, 100.0)
    } else {
        25.0
    };
    (log_mu.max(1.0), log_sd.clamp(0.1, 2.5), disp)
}

/// Mean and SD of the log-normal matched to the median and lower quartile of `vals` (>= 4 values): the
/// lower half ignores an upper tail of up to 50% (mates with an annotated intron between them).
fn lognormal_from_quartiles(vals: &mut [f64]) -> Option<(f64, f64)> {
    if vals.len() < 4 {
        return None;
    }
    vals.sort_unstable_by(f64::total_cmp);
    let q = |quarter: usize| vals[((vals.len() - 1) * quarter).div_euclid(4)];
    let (q25, q50) = (q(1), q(2));
    if q25 <= 0.0 || q50 <= 0.0 {
        return None;
    }
    let sigma = (q50 / q25).ln() / 0.6745;
    let mean = q50 * (sigma * sigma / 2.0).exp();
    Some((mean, mean * ((sigma * sigma).exp() - 1.0).sqrt()))
}

fn mean_and_sd(vals: &[f64]) -> (f64, f64) {
    if vals.is_empty() {
        return (0.0, 1.0);
    }
    let n = usize_to_f64(vals.len());
    let mean = vals.iter().sum::<f64>() / n;
    if vals.len() < 2 {
        return (mean, 1.0);
    }
    let var = vals.iter().map(|v| (*v - mean).powi(2)).sum::<f64>() / (n - 1.0);
    (mean, var.sqrt())
}

#[cfg(test)]
mod tests {
    use super::lognormal_from_quartiles;

    #[test]
    fn fragment_length_ignores_an_intron_tail() {
        // 300 pairs around 170 bp plus 100 pairs whose TLEN spans a 20 kb intron: the mean must stay near 185.
        let mut v: Vec<f64> = (0..300).map(|i| 120.0 + f64::from(i % 100)).collect();
        v.extend((0..100).map(|_| 20_000.0));
        let (mean, sd) = lognormal_from_quartiles(&mut v).expect("enough values");
        assert!((150.0..300.0).contains(&mean), "mean {mean}");
        assert!(sd < 300.0, "sd {sd}");
        assert!(lognormal_from_quartiles(&mut [1.0, 2.0]).is_none());
    }
}
