//! `score-junction-counts`: true per-junction split / non-split fragment counts from `truth.bam`
//! (FRASER semantics: non-split = fragments contiguously covering the donor or acceptor exon-intron
//! boundary) vs a PULSAR `--out-fraser` table, by annotated / novel / outlier-injected class.

use std::collections::{BTreeMap, BTreeSet, HashSet};
use std::ops::Bound::Excluded;
use std::path::Path;

use serde::{Deserialize, Serialize};
use sim_core::math::usize_to_f64;
use sim_core::{CigarOp, SimError, TruthAlignment, extract_cigar_introns};
use sim_io::read_sam_or_bam;

use crate::cohort_score::{CountAgreement, Tsv, agreement, cell};

/// `(chrom, intron_start_0b, intron_end_0b)`.
pub(crate) type JunctionKey = (String, usize, usize);

/// Fragment-level `(n_split, u_nonsplit)` per truth junction.
#[must_use]
pub fn true_junction_counts(alns: &[TruthAlignment]) -> BTreeMap<JunctionKey, (usize, usize)> {
    let frags = fragments(alns);
    let mut counts: BTreeMap<JunctionKey, (usize, usize)> = BTreeMap::new();
    for f in &frags {
        let introns: HashSet<JunctionKey> = f
            .iter()
            .flat_map(|a| {
                extract_cigar_introns(a.pos_0b, &a.cigar)
                    .into_iter()
                    .map(|(s, e)| (a.chrom.clone(), s, e))
            })
            .collect();
        for j in introns {
            counts.entry(j).or_default().0 += 1;
        }
    }
    let mut sites: BTreeSet<(String, usize)> = BTreeSet::new();
    for (c, s, e) in counts.keys() {
        sites.insert((c.clone(), *s));
        sites.insert((c.clone(), *e));
    }
    let mut site_cov: BTreeMap<(String, usize), usize> = BTreeMap::new();
    for f in &frags {
        let hit: HashSet<(String, usize)> = f
            .iter()
            .flat_map(|a| {
                aligned_blocks(a).into_iter().flat_map(|(lo, hi)| {
                    let range = (
                        Excluded((a.chrom.clone(), lo)),
                        Excluded((a.chrom.clone(), hi)),
                    );
                    sites.range(range).cloned().collect::<Vec<_>>()
                })
            })
            .collect();
        for s in hit {
            *site_cov.entry(s).or_default() += 1;
        }
    }
    for ((c, s, e), v) in &mut counts {
        let cov = |p: usize| site_cov.get(&(c.clone(), p)).copied().unwrap_or(0);
        v.1 = cov(*s) + cov(*e);
    }
    counts
}

/// Primary + supplementary mapped records grouped by consecutive `QNAME` (mates are adjacent in truth BAMs).
fn fragments(alns: &[TruthAlignment]) -> Vec<Vec<&TruthAlignment>> {
    let mut out: Vec<Vec<&TruthAlignment>> = Vec::new();
    for a in alns.iter().filter(|a| a.flag & (0x4 | 0x100) == 0) {
        match out.last_mut() {
            Some(f) if f[0].qname == a.qname => f.push(a),
            _ => out.push(vec![a]),
        }
    }
    out
}

/// Contiguous reference blocks `[lo, hi)` (split at `N`; deletions stay inside a block).
fn aligned_blocks(a: &TruthAlignment) -> Vec<(usize, usize)> {
    let mut blocks = Vec::new();
    let (mut start, mut pos) = (a.pos_0b, a.pos_0b);
    for &op in &a.cigar {
        match op {
            CigarOp::M(n) | CigarOp::D(n) => pos += n,
            CigarOp::N(n) => {
                blocks.push((start, pos));
                pos += n;
                start = pos;
            }
            CigarOp::I(_) | CigarOp::S(_) => {}
        }
    }
    blocks.push((start, pos));
    blocks
}

/// Agreement for one junction class.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct JunctionClassScore {
    /// Truth junctions in the class (`n_split > 0`).
    pub n_truth: usize,
    /// Of those, junctions present in the calls.
    pub n_called: usize,
    /// `n_called / n_truth`.
    pub recall: f64,
    /// Split-read count agreement.
    pub split: CountAgreement,
    /// Non-split count agreement.
    pub nonsplit: CountAgreement,
}

/// `score-junction-counts` report.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct JunctionCountScore {
    /// Sample scored.
    pub sample_id: String,
    /// Distinct called junctions.
    pub n_calls: usize,
    /// Called junctions that are true junctions.
    pub precision: f64,
    /// All truth junctions.
    pub all: JunctionClassScore,
    /// Annotated truth junctions.
    pub annotated: JunctionClassScore,
    /// Unannotated (novel) truth junctions.
    pub novel: JunctionClassScore,
    /// Junctions carrying an injected splicing outlier in this sample (`--outliers`).
    pub outlier: Option<JunctionClassScore>,
}

type Calls = BTreeMap<JunctionKey, (f64, f64)>;

fn read_calls(path: &Path, sample: &str) -> Result<Calls, SimError> {
    let tsv = Tsv::read(path)?;
    let (sid, chrom, donor, acc) = (
        tsv.col("sample_id").or_else(|_| tsv.col("sample"))?,
        tsv.col("chrom")?,
        tsv.col("donor_0b")?,
        tsv.col("acceptor_0b")?,
    );
    let (ns, un) = (tsv.col("n_split")?, tsv.col("u_nonsplit")?);
    let any_match = tsv.rows.iter().any(|r| cell(r, sid) == sample);
    let mut out = Calls::new();
    for r in tsv
        .rows
        .iter()
        .filter(|r| !any_match || cell(r, sid) == sample)
        // PULSAR >= 0.20 zero-split annotated-intron (retention) rows are not called junctions.
        .filter(|r| cell(r, ns).parse::<f64>().is_ok_and(|n| n > 0.0))
    {
        let key = (
            cell(r, chrom).to_owned(),
            cell(r, donor).parse().unwrap_or(0),
            cell(r, acc).parse().unwrap_or(0),
        );
        let slot = out.entry(key).or_default();
        slot.0 += cell(r, ns).parse::<f64>().unwrap_or(0.0);
        slot.1 += cell(r, un).parse::<f64>().unwrap_or(0.0);
    }
    Ok(out)
}

fn junction_keys(
    path: &Path,
    filter: Option<(&str, &str)>,
) -> Result<HashSet<JunctionKey>, SimError> {
    let tsv = Tsv::read(path)?;
    let (chrom, start, end) = (
        tsv.col("chrom")?,
        tsv.col("intron_start_0b")?,
        tsv.col("intron_end_0b")?,
    );
    let keep = filter
        .map(|(col, v)| tsv.col(col).map(|i| (i, v)))
        .transpose()?;
    Ok(tsv
        .rows
        .iter()
        .filter(|r| keep.is_none_or(|(i, v)| cell(r, i) == v))
        .map(|r| {
            (
                cell(r, chrom).to_owned(),
                cell(r, start).parse().unwrap_or(0),
                cell(r, end).parse().unwrap_or(0),
            )
        })
        .collect())
}

fn class_score<F: Fn(&JunctionKey) -> bool>(
    truth: &BTreeMap<JunctionKey, (usize, usize)>,
    calls: &Calls,
    keep: F,
) -> JunctionClassScore {
    let (mut ts, mut cs, mut tu, mut cu, mut hit) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new(), 0);
    for (k, &(s, u)) in truth.iter().filter(|(k, _)| keep(k)) {
        let c = calls.get(k).copied();
        hit += usize::from(c.is_some());
        let (c_s, c_u) = c.unwrap_or_default();
        ts.push(usize_to_f64(s));
        tu.push(usize_to_f64(u));
        cs.push(c_s);
        cu.push(c_u);
    }
    JunctionClassScore {
        n_truth: ts.len(),
        n_called: hit,
        recall: if ts.is_empty() {
            0.0
        } else {
            usize_to_f64(hit) / usize_to_f64(ts.len())
        },
        split: agreement(&ts, &cs),
        nonsplit: agreement(&tu, &cu),
    }
}

/// Score PULSAR `--out-fraser` junction counts for one simulated sample directory.
pub fn score_junction_counts(
    truth_dir: &Path,
    calls: &Path,
    outliers: Option<&Path>,
) -> Result<JunctionCountScore, SimError> {
    let sample_id = truth_dir
        .file_name()
        .map_or_else(String::new, |n| n.to_string_lossy().into_owned());
    let alns = read_sam_or_bam(sim_io::truth_alignment_path(truth_dir))?;
    let truth = true_junction_counts(&alns);
    let annotated = junction_keys(
        &truth_dir.join("truth_junctions.tsv"),
        Some(("is_annotated", "true")),
    )?;
    let calls_map = read_calls(calls, &sample_id)?;
    let outlier_keys = outliers
        .map(|p| junction_keys(p, Some(("sample_id", sample_id.as_str()))))
        .transpose()?;
    let tp = calls_map.keys().filter(|k| truth.contains_key(*k)).count();
    Ok(JunctionCountScore {
        n_calls: calls_map.len(),
        precision: if calls_map.is_empty() {
            0.0
        } else {
            usize_to_f64(tp) / usize_to_f64(calls_map.len())
        },
        all: class_score(&truth, &calls_map, |_| true),
        annotated: class_score(&truth, &calls_map, |k| annotated.contains(k)),
        novel: class_score(&truth, &calls_map, |k| !annotated.contains(k)),
        outlier: outlier_keys.map(|o| class_score(&truth, &calls_map, |k| o.contains(k))),
        sample_id,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use sim_core::{SimConfig, simulate_run};
    use sim_io::{parse_sam_str, write_simulation_outputs};
    use std::fmt::Write as _;
    use std::fs;

    #[test]
    fn split_and_nonsplit_follow_fraser_semantics() {
        let sam = "\
q1\t99\tc\t91\t60\t10M100N10M\t=\t300\t0\tAAAAAAAAAAAAAAAAAAAA\tIIIIIIIIIIIIIIIIIIII
q1\t147\tc\t291\t60\t10M\t=\t91\t0\tAAAAAAAAAA\tIIIIIIIIII
q2\t0\tc\t96\t60\t20M\t*\t0\t0\tAAAAAAAAAAAAAAAAAAAA\tIIIIIIIIIIIIIIIIIIII
q3\t0\tc\t196\t60\t5M2D15M\t*\t0\t0\tAAAAAAAAAAAAAAAAAAAA\tIIIIIIIIIIIIIIIIIIII
";
        let alns = parse_sam_str(sam).expect("sam");
        let c = true_junction_counts(&alns);
        // intron [100, 200): q1 split; q2 covers donor 99|100; q3 covers acceptor 199|200 across a deletion.
        assert_eq!(c.get(&(String::from("c"), 100, 200)), Some(&(1, 2)));
    }

    #[test]
    fn perfect_calls_score_exactly() {
        let out = std::env::temp_dir()
            .join("pulsar_sim_junction_score")
            .join("SIM001");
        let _ = fs::remove_dir_all(&out);
        let cfg = SimConfig {
            read_count: 300,
            out_dir: out.clone(),
            ..SimConfig::default()
        };
        let run = simulate_run(&cfg, None, None).expect("run");
        write_simulation_outputs(&cfg, &run).expect("write");
        let truth = true_junction_counts(&run.alignments);
        let mut tsv = String::from(
            "sample_id\tchrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\tu_nonsplit\tp_value\n",
        );
        for ((c, s, e), (n, u)) in &truth {
            let _ = writeln!(tsv, "SIM001\t{c}\t{s}\t{e}\t+\t{n}\t{u}\t1");
        }
        // PULSAR >= 0.20 also writes zero-split annotated-intron rows: not called junctions.
        let _ = writeln!(tsv, "SIM001\tchr1\t1\t2\t+\t0\t5\t1");
        let calls = out.join("fraser.tsv");
        fs::write(&calls, tsv).expect("w");
        let s = score_junction_counts(&out, &calls, None).expect("score");
        assert!(
            s.all.n_truth > 3
                && (s.all.recall - 1.0).abs() < 1e-12
                && (s.precision - 1.0).abs() < 1e-12
                && s.n_calls == truth.len(),
            "n_calls {} vs truth {}, precision {}",
            s.n_calls,
            truth.len(),
            s.precision
        );
        assert!(s.all.split.mae.abs() < 1e-12 && s.all.nonsplit.mae.abs() < 1e-12);
        assert!(s.annotated.n_truth + s.novel.n_truth == s.all.n_truth && s.novel.n_truth > 0);
        let _ = fs::remove_dir_all(out.parent().expect("parent"));
    }
}
