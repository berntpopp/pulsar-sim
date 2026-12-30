//! Cohort scoring: outlier calls (p-values) vs injected truth, and gene counts vs realised truth counts.
//!
//! Outlier ranking uses only the caller's p-values; truth effect sizes are never used as scores.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs;
use std::path::Path;

use serde::{Deserialize, Serialize};
use sim_core::SimError;
use sim_core::math::{auprc, spearman_rho, usize_to_f64};
use sim_io::io_err;

/// Header-indexed TSV table.
pub(crate) struct Tsv {
    cols: HashMap<String, usize>,
    pub(crate) rows: Vec<Vec<String>>,
}

impl Tsv {
    pub(crate) fn read(path: &Path) -> Result<Self, SimError> {
        Ok(Self::parse(
            &fs::read_to_string(path).map_err(|e| io_err(path, e))?,
        ))
    }

    /// Header line first; later `#` lines are comments.
    pub(crate) fn parse(raw: &str) -> Self {
        let mut lines = raw.lines().filter(|l| !l.is_empty() && !l.starts_with('#'));
        let head = lines.next().unwrap_or_default();
        let cols = head
            .split('\t')
            .enumerate()
            .map(|(i, c)| (c.trim_matches('"').to_owned(), i))
            .collect();
        let rows = lines
            .map(|l| {
                l.split('\t')
                    .map(|c| c.trim_matches('"').to_owned())
                    .collect()
            })
            .collect();
        Self { cols, rows }
    }

    pub(crate) fn col(&self, name: &str) -> Result<usize, SimError> {
        self.cols
            .get(name)
            .copied()
            .ok_or_else(|| SimError::InvalidInput(format!("missing TSV column '{name}'")))
    }

    pub(crate) fn has(&self, name: &str) -> bool {
        self.cols.contains_key(name)
    }

    pub(crate) fn header(&self) -> Vec<&str> {
        let mut h: Vec<(&str, usize)> = self.cols.iter().map(|(k, &v)| (k.as_str(), v)).collect();
        h.sort_by_key(|x| x.1);
        h.into_iter().map(|x| x.0).collect()
    }
}

pub(crate) fn cell(row: &[String], idx: usize) -> &str {
    row.get(idx).map_or("", String::as_str)
}

/// Outlier call table format.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CallFormat {
    /// pulsar `--out-fraser` (`sample_id chrom donor_0b acceptor_0b ... p_value`).
    PulsarFraser,
    /// OUTRIDER `results()` table (`geneID sampleID pValue`).
    Outrider,
    /// Generic `sample_id id p_value` (`id` = `gene_id` or `chrom:start-end`).
    Generic,
}

impl CallFormat {
    /// Parse `pulsar-fraser | outrider | generic`.
    pub fn parse_str(s: &str) -> Result<Self, SimError> {
        match s {
            "pulsar-fraser" => Ok(Self::PulsarFraser),
            "outrider" => Ok(Self::Outrider),
            "generic" => Ok(Self::Generic),
            o => Err(SimError::InvalidInput(format!("unknown call format '{o}'"))),
        }
    }
}

/// Outlier detection metrics.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct OutlierScore {
    /// Injected outliers in the truth table.
    pub n_truth: usize,
    /// Distinct `(sample, feature)` calls tested.
    pub n_calls: usize,
    /// `p < alpha` threshold used for precision/recall.
    pub alpha: f64,
    /// True positives at `alpha`.
    pub tp: usize,
    /// False positives at `alpha`.
    pub fp: usize,
    /// Precision at `alpha`.
    pub precision: f64,
    /// Recall at `alpha` (untested truth outliers count as misses).
    pub recall: f64,
    /// AUPRC over `-log10 p` (untested truth outliers ranked last).
    pub auprc: f64,
}

type Key = (String, String);

fn truth_keys(tsv: &Tsv) -> Result<HashSet<Key>, SimError> {
    let s = tsv.col("sample_id")?;
    if tsv.has("intron_start_0b") {
        let (c, a, b) = (
            tsv.col("chrom")?,
            tsv.col("intron_start_0b")?,
            tsv.col("intron_end_0b")?,
        );
        Ok(tsv
            .rows
            .iter()
            .map(|r| {
                (
                    cell(r, s).to_owned(),
                    format!("{}:{}-{}", cell(r, c), cell(r, a), cell(r, b)),
                )
            })
            .collect())
    } else {
        let g = tsv.col("gene_id")?;
        Ok(tsv
            .rows
            .iter()
            .map(|r| (cell(r, s).to_owned(), cell(r, g).to_owned()))
            .collect())
    }
}

fn call_pvalues(tsv: &Tsv, format: CallFormat) -> Result<BTreeMap<Key, f64>, SimError> {
    let (s, p) = match format {
        CallFormat::PulsarFraser | CallFormat::Generic => (
            tsv.col("sample_id").or_else(|_| tsv.col("sample"))?,
            tsv.col("p_value")?,
        ),
        CallFormat::Outrider => (
            tsv.col("sampleID")
                .or_else(|_| tsv.col("sample"))
                .or_else(|_| tsv.col("sample_id"))?,
            tsv.col("pValue").or_else(|_| tsv.col("p_value"))?,
        ),
    };
    let id = |r: &[String]| -> Result<String, SimError> {
        Ok(match format {
            CallFormat::PulsarFraser => format!(
                "{}:{}-{}",
                cell(r, tsv.col("chrom")?),
                cell(r, tsv.col("donor_0b")?),
                cell(r, tsv.col("acceptor_0b")?)
            ),
            CallFormat::Outrider => {
                cell(r, tsv.col("geneID").or_else(|_| tsv.col("gene_id"))?).to_owned()
            }
            CallFormat::Generic => {
                cell(r, tsv.col("id").or_else(|_| tsv.col("gene_id"))?).to_owned()
            }
        })
    };
    let mut out: BTreeMap<Key, f64> = BTreeMap::new();
    for r in &tsv.rows {
        let pv: f64 = cell(r, p).parse().unwrap_or(1.0);
        let slot = out.entry((cell(r, s).to_owned(), id(r)?)).or_insert(1.0);
        *slot = slot.min(if pv.is_nan() { 1.0 } else { pv });
    }
    Ok(out)
}

/// Score outlier calls against `truth_expression_outliers.tsv` or `truth_splicing_outliers.tsv`.
pub fn score_outliers(
    truth: &Path,
    calls: &Path,
    format: CallFormat,
    alpha: f64,
) -> Result<OutlierScore, SimError> {
    let truth = truth_keys(&Tsv::read(truth)?)?;
    let calls = call_pvalues(&Tsv::read(calls)?, format)?;
    let mut pairs: Vec<(f64, bool)> = calls
        .iter()
        .map(|(k, &p)| (-p.max(1e-300).log10(), truth.contains(k)))
        .collect();
    let untested = truth.iter().filter(|k| !calls.contains_key(*k)).count();
    pairs.extend(std::iter::repeat_n((f64::NEG_INFINITY, true), untested));
    let tp = calls
        .iter()
        .filter(|(k, p)| **p < alpha && truth.contains(*k))
        .count();
    let n_sig = calls.values().filter(|p| **p < alpha).count();
    let ratio = |a: usize, b: usize| {
        if b == 0 {
            0.0
        } else {
            usize_to_f64(a) / usize_to_f64(b)
        }
    };
    Ok(OutlierScore {
        n_truth: truth.len(),
        n_calls: calls.len(),
        alpha,
        tp,
        fp: n_sig - tp,
        precision: ratio(tp, n_sig),
        recall: ratio(tp, truth.len()),
        auprc: auprc(&pairs),
    })
}

/// Pearson correlation (`0` when undefined).
pub(crate) fn pearson(x: &[f64], y: &[f64]) -> f64 {
    let n = usize_to_f64(x.len().min(y.len()));
    if n < 2.0 {
        return 0.0;
    }
    let (mx, my) = (x.iter().sum::<f64>() / n, y.iter().sum::<f64>() / n);
    let (mut cov, mut vx, mut vy) = (0.0, 0.0, 0.0);
    for (a, b) in x.iter().zip(y) {
        cov += (a - mx) * (b - my);
        vx += (a - mx).powi(2);
        vy += (b - my).powi(2);
    }
    let d = (vx * vy).sqrt();
    if d > 0.0 { cov / d } else { 0.0 }
}

/// Agreement between truth and called counts over one feature set.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CountAgreement {
    /// Features compared (truth universe; missing calls count as 0).
    pub n: usize,
    /// Pearson `r` on `log1p` counts.
    pub pearson_log1p: f64,
    /// Spearman `rho` on `log1p` counts.
    pub spearman_log1p: f64,
    /// Mean absolute error on raw counts.
    pub mae: f64,
}

pub(crate) fn agreement(truth: &[f64], called: &[f64]) -> CountAgreement {
    let lt: Vec<f64> = truth.iter().map(|v| v.ln_1p()).collect();
    let lc: Vec<f64> = called.iter().map(|v| v.ln_1p()).collect();
    let n = truth.len();
    let mae = truth
        .iter()
        .zip(called)
        .map(|(a, b)| (a - b).abs())
        .sum::<f64>()
        / usize_to_f64(n.max(1));
    CountAgreement {
        n,
        pearson_log1p: pearson(&lt, &lc),
        spearman_log1p: spearman_rho(&lt, &lc),
        mae,
    }
}

/// Gene count score for one sample.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CountScore {
    /// Scored sample (column of `truth_counts.tsv`).
    pub sample_id: String,
    /// Agreement over all truth genes.
    pub genes: CountAgreement,
    /// Sum of truth counts.
    pub truth_total: f64,
    /// Sum of called counts over truth genes.
    pub called_total: f64,
}

/// Score a gene count table (pulsar `--out-counts`: `gene_id ... raw_fragments`, or `gene_id<TAB>count`)
/// against one sample column of `cohort/truth_counts.tsv`.
pub fn score_counts(
    truth: &Path,
    counts: &Path,
    sample: Option<&str>,
) -> Result<CountScore, SimError> {
    let t = Tsv::read(truth)?;
    let header = t.header();
    let sample_id = match sample {
        Some(s) => s.to_owned(),
        None if header.len() == 2 => header[1].to_owned(),
        None => {
            return Err(SimError::InvalidInput(String::from(
                "--sample is required when truth_counts.tsv has several samples",
            )));
        }
    };
    let (tg, ts) = (t.col("gene_id")?, t.col(&sample_id)?);
    let c = Tsv::read(counts)?;
    let cg = c.col("gene_id")?;
    let cv = if c.has("raw_fragments") {
        c.col("raw_fragments")?
    } else {
        1
    };
    let called: HashMap<&str, f64> = c
        .rows
        .iter()
        .map(|r| (cell(r, cg), cell(r, cv).parse().unwrap_or(0.0)))
        .collect();
    let truth_v: Vec<f64> = t
        .rows
        .iter()
        .map(|r| cell(r, ts).parse().unwrap_or(0.0))
        .collect();
    let called_v: Vec<f64> = t
        .rows
        .iter()
        .map(|r| called.get(cell(r, tg)).copied().unwrap_or(0.0))
        .collect();
    Ok(CountScore {
        sample_id,
        truth_total: truth_v.iter().sum(),
        called_total: called_v.iter().sum(),
        genes: agreement(&truth_v, &called_v),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn outlier_auprc_uses_call_pvalues_and_penalises_untested_truth() {
        let dir = std::env::temp_dir().join("pulsar_sim_score_outliers");
        fs::create_dir_all(&dir).expect("dir");
        let truth = dir.join("truth.tsv");
        fs::write(&truth, "sample_id\tgene_id\tz\nS1\tG1\t3\nS2\tG2\t-3\n").expect("w");
        let calls = dir.join("calls.tsv");
        fs::write(
            &calls,
            "geneID\tsampleID\tpValue\nG1\tS1\t1e-9\nG3\tS1\t1e-4\nG2\tS1\t0.5\n",
        )
        .expect("w");
        let s = score_outliers(&truth, &calls, CallFormat::Outrider, 0.01).expect("score");
        assert_eq!((s.n_truth, s.n_calls, s.tp, s.fp), (2, 3, 1, 1));
        assert!((s.recall - 0.5).abs() < 1e-12 && (s.precision - 0.5).abs() < 1e-12);
        assert!((s.auprc - 0.75).abs() < 1e-9, "auprc {}", s.auprc);
        let native_out = dir.join("pulsar_outrider.tsv");
        fs::write(
            &native_out,
            "sample\tgene_id\tp_value\nS1\tG1\t1e-9\nS2\tG2\t1e-6\n",
        )
        .expect("w");
        for fmt in [CallFormat::Outrider, CallFormat::Generic] {
            let n = score_outliers(&truth, &native_out, fmt, 0.01).expect("native outrider");
            assert_eq!((n.tp, n.fp), (2, 0));
            assert!((n.auprc - 1.0).abs() < 1e-12);
        }
        let sp_truth = dir.join("sp_truth.tsv");
        fs::write(
            &sp_truth,
            "sample_id\tchrom\tintron_start_0b\tintron_end_0b\nS1\tchr1\t100\t200\n",
        )
        .expect("w");
        let sp_calls = dir.join("splice_screen.tsv");
        fs::write(
            &sp_calls,
            "sample\tchrom\tdonor_0b\tacceptor_0b\tp_value\nS1\tchr1\t100\t200\t1e-7\n",
        )
        .expect("w");
        let sp = score_outliers(&sp_truth, &sp_calls, CallFormat::PulsarFraser, 0.01).expect("sp");
        assert_eq!((sp.tp, sp.fp), (1, 0));
        assert!((sp.auprc - 1.0).abs() < 1e-12);
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn counts_score_matches_pulsar_layout() {
        let dir = std::env::temp_dir().join("pulsar_sim_score_counts");
        fs::create_dir_all(&dir).expect("dir");
        let truth = dir.join("truth_counts.tsv");
        fs::write(&truth, "gene_id\tA\tB\nG1\t10\t5\nG2\t100\t50\nG3\t0\t7\n").expect("w");
        let calls = dir.join("counts.tsv");
        fs::write(
            &calls,
            "gene_id\tgene_name\tchrom\tstrand\texonic_length\traw_fragments\nG1\tx\tc\t+\t9\t10\nG2\tx\tc\t+\t9\t100\n",
        )
        .expect("w");
        let s = score_counts(&truth, &calls, Some("A")).expect("score");
        assert!(s.genes.mae.abs() < 1e-12 && (s.genes.pearson_log1p - 1.0).abs() < 1e-9);
        assert!(score_counts(&truth, &calls, None).is_err());
        let _ = fs::remove_dir_all(&dir);
    }
}
