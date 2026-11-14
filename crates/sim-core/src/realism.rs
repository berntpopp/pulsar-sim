//! Empirical realism (`H4`): distributions learned from a REAL alignment/FASTQ set versus the
//! simulator's own truth, compared with pre-registered effect-size gates.
//!
//! Both sides go through the same extractor, so every metric compares like with like.

use serde::{Deserialize, Serialize};

use crate::cigar::{CigarOp, TruthAlignment, extract_cigar_introns};
use crate::config::ReadMode;
use crate::genome::Chrom;
use crate::math::{jsd_bits, ks_two_sample, usize_to_f64, wasserstein_iqr_norm};
use crate::read_gen::FastqRecord;

/// Continuous distribution realism row (`D_KS <= 0.10`, `W_1 / IQR <= 0.10`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ContinuousMetricRow {
    /// Metric identifier.
    pub id: String,
    /// Number of real observations.
    pub n_real: usize,
    /// Number of simulated observations.
    pub n_sim: usize,
    /// Simulated median.
    pub sim_median: f64,
    /// Real median.
    pub ref_median: f64,
    /// Two-sample Kolmogorov-Smirnov statistic.
    pub d_ks: f64,
    /// IQR-normalized 1-Wasserstein distance.
    pub w1_iqr: f64,
    /// Gate verdict (`d_ks <= 0.10 && w1_iqr <= 0.10`).
    pub passed: bool,
}

/// Discrete categorical realism row (`JSD <= 0.02 bits`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DiscreteMetricRow {
    /// Metric identifier.
    pub id: String,
    /// Category labels.
    pub categories: Vec<String>,
    /// Simulated category probabilities.
    pub sim_probs: Vec<f64>,
    /// Real category probabilities.
    pub ref_probs: Vec<f64>,
    /// Base-2 Jensen-Shannon divergence in bits.
    pub jsd_bits: f64,
    /// Gate verdict (`jsd_bits <= 0.02`).
    pub passed: bool,
}

/// Complete realism report for one platform (`H4`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RealismReport {
    /// Platform mode.
    pub mode: ReadMode,
    /// Real data source label (file path or dataset name).
    pub real_source: String,
    /// Simulated data source label.
    pub sim_source: String,
    /// Continuous comparisons.
    pub continuous: Vec<ContinuousMetricRow>,
    /// Discrete comparisons.
    pub discrete: Vec<DiscreteMetricRow>,
    /// Overall gate verdict.
    pub all_passed: bool,
}

const NM_CLASSES: [&str; 4] = ["0", "1", "2", ">=3"];
const INDEL_CLASSES: [&str; 4] = ["1bp", "2bp", "3bp", ">=4bp"];
const MOTIFS: [&str; 4] = ["GT-AG", "GC-AG", "AT-AC", "other"];

/// Empirical distributions extracted from primary mapped alignments or FASTQ reads.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct ObservedDistributions {
    qual_r1: Vec<f64>,
    qual_r2: Vec<f64>,
    qual_head: Vec<f64>,
    qual_tail: Vec<f64>,
    read_len: Vec<f64>,
    frag_len: Vec<f64>,
    mismatch_rate: Vec<f64>,
    indel_rate: Vec<f64>,
    nm_class: [f64; 4],
    indel_class: [f64; 4],
    soft_clipped: [f64; 2],
    spliced: [f64; 2],
    motif: [f64; 4],
}

impl ObservedDistributions {
    /// Learn from alignments: primary mapped records (`flag & 0x904 == 0`) with a stored `SEQ`.
    ///
    /// `reference` enables the junction-motif mix (introns are looked up by chromosome name).
    #[must_use]
    pub fn from_alignments(
        alns: &[TruthAlignment],
        reference: Option<&[Chrom]>,
        max_reads: usize,
    ) -> Self {
        let mut d = Self::default();
        let primary = alns
            .iter()
            .filter(|a| a.flag & 0x904 == 0 && !a.seq.is_empty() && a.qual.len() == a.seq.len());
        for a in primary.take(max_reads) {
            d.push_quality(&a.qual, a.flag & 0x10 != 0, a.flag & 0x80 != 0);
            d.read_len.push(usize_to_f64(a.seq.len()));
            d.push_cigar(a);
            if let Some(chroms) = reference {
                d.push_motifs(a, chroms);
            }
        }
        d
    }

    /// Learn read length and quality from FASTQ records (sequencing orientation).
    #[must_use]
    pub fn from_fastq(records: &[FastqRecord], max_reads: usize) -> Self {
        let mut d = Self::default();
        for r in records.iter().take(max_reads) {
            d.push_quality(&r.qual, false, false);
            d.read_len.push(usize_to_f64(r.seq.len()));
        }
        d
    }

    fn push_quality(&mut self, qual: &[u8], reverse: bool, mate2: bool) {
        let q: Vec<f64> = qual
            .iter()
            .map(|&b| f64::from(b.saturating_sub(33)))
            .collect();
        let tenth = q.len().div_euclid(10).max(1);
        let (head, tail) = if reverse {
            (&q[q.len() - tenth..], &q[..tenth])
        } else {
            (&q[..tenth], &q[q.len() - tenth..])
        };
        self.qual_head.extend_from_slice(head);
        self.qual_tail.extend_from_slice(tail);
        if mate2 {
            &mut self.qual_r2
        } else {
            &mut self.qual_r1
        }
        .extend(q);
    }

    fn push_cigar(&mut self, a: &TruthAlignment) {
        let (mut m, mut ins_b, mut del_b, mut indel_ev, mut clipped, mut spliced) =
            (0usize, 0usize, 0usize, 0usize, false, false);
        for &op in &a.cigar {
            match op {
                CigarOp::M(n) => m += n,
                CigarOp::I(n) | CigarOp::D(n) => {
                    if matches!(op, CigarOp::I(_)) {
                        ins_b += n;
                    } else {
                        del_b += n;
                    }
                    indel_ev += 1;
                    self.indel_class[n.saturating_sub(1).min(3)] += 1.0;
                }
                CigarOp::S(_) => clipped = true,
                CigarOp::N(_) => spliced = true,
            }
        }
        let mism = (a.nm as usize).saturating_sub(ins_b + del_b);
        let m_f = usize_to_f64(m.max(1));
        self.mismatch_rate.push(usize_to_f64(mism) / m_f);
        self.indel_rate.push(usize_to_f64(indel_ev) / m_f);
        self.nm_class[mism.min(3)] += 1.0;
        self.soft_clipped[usize::from(clipped)] += 1.0;
        self.spliced[usize::from(spliced)] += 1.0;
        if a.flag & 0x1 != 0 && a.tlen > 0 && a.tlen <= 1000 && !spliced {
            self.frag_len.push(f64::from(a.tlen));
        }
    }

    fn push_motifs(&mut self, a: &TruthAlignment, chroms: &[Chrom]) {
        let Some(seq) = chroms
            .iter()
            .find(|c| c.name == a.chrom)
            .map(|c| c.seq.as_slice())
        else {
            return;
        };
        for (s, e) in extract_cigar_introns(a.pos_0b, &a.cigar) {
            if e <= seq.len() && e >= s + 4 {
                self.motif[classify_motif(&seq[s..s + 2], &seq[e - 2..e])] += 1.0;
            }
        }
    }
}

/// Strand-agnostic splice dinucleotide class index into `MOTIFS`.
fn classify_motif(donor: &[u8], acceptor: &[u8]) -> usize {
    match (donor, acceptor) {
        (b"GT", b"AG") | (b"CT", b"AC") => 0,
        (b"GC", b"AG") | (b"CT", b"GC") => 1,
        (b"AT", b"AC") | (b"GT", b"AT") => 2,
        _ => 3,
    }
}

fn median_of(vals: &[f64]) -> f64 {
    let mut sorted = vals.to_vec();
    sorted.sort_by(f64::total_cmp);
    sorted
        .get(sorted.len().div_euclid(2))
        .copied()
        .unwrap_or(0.0)
}

fn continuous(id: &str, sim: &[f64], real: &[f64]) -> Option<ContinuousMetricRow> {
    if sim.is_empty() || real.is_empty() {
        return None;
    }
    let d_ks = ks_two_sample(sim, real);
    let w1_iqr = wasserstein_iqr_norm(sim, real);
    Some(ContinuousMetricRow {
        id: String::from(id),
        n_real: real.len(),
        n_sim: sim.len(),
        sim_median: median_of(sim),
        ref_median: median_of(real),
        d_ks,
        w1_iqr,
        passed: d_ks <= 0.10 && w1_iqr <= 0.10,
    })
}

fn discrete(id: &str, labels: &[&str], sim: &[f64], real: &[f64]) -> Option<DiscreteMetricRow> {
    let (ts, tr) = (sim.iter().sum::<f64>(), real.iter().sum::<f64>());
    if ts < 1.0 || tr < 1.0 {
        return None;
    }
    let jsd = jsd_bits(sim, real);
    Some(DiscreteMetricRow {
        id: String::from(id),
        categories: labels.iter().map(|s| String::from(*s)).collect(),
        sim_probs: sim.iter().map(|x| x / ts).collect(),
        ref_probs: real.iter().map(|x| x / tr).collect(),
        jsd_bits: jsd,
        passed: jsd <= 0.02,
    })
}

/// Compare simulated against real distributions; metrics missing on either side are skipped.
#[must_use]
pub fn compare_distributions(
    mode: ReadMode,
    sources: (&str, &str),
    sim: &ObservedDistributions,
    real: &ObservedDistributions,
) -> RealismReport {
    let long = mode != ReadMode::Sr;
    let mut cont: Vec<(&str, &[f64], &[f64])> = vec![
        ("quality_r1", &sim.qual_r1, &real.qual_r1),
        ("quality_r2", &sim.qual_r2, &real.qual_r2),
        (
            "quality_first_10pct_cycles",
            &sim.qual_head,
            &real.qual_head,
        ),
        ("quality_last_10pct_cycles", &sim.qual_tail, &real.qual_tail),
        ("read_length_bp", &sim.read_len, &real.read_len),
        ("unspliced_tlen_bp", &sim.frag_len, &real.frag_len),
    ];
    if long {
        cont.push((
            "mismatch_rate_per_read",
            &sim.mismatch_rate,
            &real.mismatch_rate,
        ));
        cont.push(("indel_rate_per_read", &sim.indel_rate, &real.indel_rate));
    }
    let continuous: Vec<_> = cont
        .into_iter()
        .filter_map(|(id, s, r)| continuous(id, s, r))
        .collect();
    let mut disc = vec![
        discrete(
            "indel_length_class",
            &INDEL_CLASSES,
            &sim.indel_class,
            &real.indel_class,
        ),
        discrete(
            "soft_clipped_read",
            &["no", "yes"],
            &sim.soft_clipped,
            &real.soft_clipped,
        ),
        discrete("spliced_read", &["no", "yes"], &sim.spliced, &real.spliced),
        discrete("junction_motif", &MOTIFS, &sim.motif, &real.motif),
    ];
    if !long {
        disc.push(discrete(
            "mismatches_per_read",
            &NM_CLASSES,
            &sim.nm_class,
            &real.nm_class,
        ));
    }
    let discrete: Vec<_> = disc.into_iter().flatten().collect();
    let all_passed = continuous.iter().all(|r| r.passed) && discrete.iter().all(|r| r.passed);
    RealismReport {
        mode,
        real_source: String::from(sources.0),
        sim_source: String::from(sources.1),
        continuous,
        discrete,
        all_passed,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::SimConfig;
    use crate::engine::simulate_run;

    #[test]
    fn identical_inputs_pass_and_shifted_inputs_fail() {
        let cfg = SimConfig {
            read_count: 300,
            ..SimConfig::for_mode(ReadMode::Sr)
        };
        let run = simulate_run(&cfg, None, None).expect("sim");
        let a = ObservedDistributions::from_alignments(
            &run.alignments,
            Some(&run.reference.chroms),
            10_000,
        );
        let self_report = compare_distributions(ReadMode::Sr, ("a", "a"), &a, &a);
        assert!(self_report.all_passed);
        assert!(
            self_report
                .discrete
                .iter()
                .any(|d| d.id == "junction_motif")
        );
        let mut shifted = a.clone();
        shifted.read_len.iter_mut().for_each(|x| *x += 40.0);
        let report = compare_distributions(ReadMode::Sr, ("a", "b"), &shifted, &a);
        assert!(!report.all_passed);
        assert_eq!(classify_motif(b"CT", b"AC"), 0);
        assert_eq!(classify_motif(b"CT", b"GC"), 1);
    }
}
