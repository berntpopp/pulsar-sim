//! Fusion call scoring: breakpoint pairs vs `truth_fusions.tsv` within `+-tolerance` bp, with
//! recall by SV class and by junction support (split reads + spanning pairs).

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

use serde::{Deserialize, Serialize};
use sim_core::SimError;
use sim_core::math::usize_to_f64;
use sim_io::io_err;

use crate::cohort_score::{Tsv, cell};

/// Recall of one truth stratum.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FusionRecall {
    /// Truth fusions in the stratum.
    pub truth: usize,
    /// Truth fusions matched by at least one call.
    pub found: usize,
    /// `found / truth`.
    pub recall: f64,
}

/// Fusion detection metrics.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FusionScore {
    /// Breakpoint match tolerance (bp, each side).
    pub tolerance: usize,
    /// Truth fused transcripts.
    pub n_truth: usize,
    /// Distinct called breakpoint pairs.
    pub n_calls: usize,
    /// Calls matching a truth fusion.
    pub tp_calls: usize,
    /// `tp_calls / n_calls`.
    pub precision: f64,
    /// Matched truth fusions / `n_truth`.
    pub recall: f64,
    /// Harmonic mean of precision and recall.
    pub f1: f64,
    /// Recall per SV class.
    pub by_class: BTreeMap<String, FusionRecall>,
    /// Recall per truth support bin (split reads + spanning pairs).
    pub by_support: BTreeMap<String, FusionRecall>,
    /// Truth fusions (`name`) no call matched.
    pub missed: Vec<String>,
}

/// `(chrom1, pos1_1b, chrom2, pos2_1b)`.
type Pair = (String, usize, String, usize);

/// `chr:pos` or `chr:pos:strand` (Arriba, STAR-Fusion, CTAT-LR-Fusion).
fn breakpoint(raw: &str) -> Option<(String, usize)> {
    let s = raw
        .strip_suffix(":+")
        .or_else(|| raw.strip_suffix(":-"))
        .unwrap_or(raw);
    let (chrom, pos) = s.rsplit_once(':')?;
    Some((String::from(chrom), pos.parse().ok()?))
}

/// Breakpoint pairs of a call table: Arriba `breakpoint1/2`, STAR-Fusion `LeftBreakpoint` /
/// `RightBreakpoint`, native pulsar `chrom_a bp_a_0b chrom_b bp_b_0b` (0-based -> `+1` 1-based),
/// or headed BEDPE (`chrom1 .. end1 chrom2 .. end2`, `end` = 1-based base).
fn read_pairs(tsv: &Tsv) -> Result<BTreeSet<Pair>, SimError> {
    let named = [
        ("breakpoint1", "breakpoint2"),
        ("LeftBreakpoint", "RightBreakpoint"),
    ]
    .into_iter()
    .find(|(a, b)| tsv.has(a) && tsv.has(b));
    if let Some((a, b)) = named {
        let (ia, ib) = (tsv.col(a)?, tsv.col(b)?);
        let pair = |row: &Vec<String>| {
            let ((c1, p1), (c2, p2)) = (breakpoint(cell(row, ia))?, breakpoint(cell(row, ib))?);
            Some((c1, p1, c2, p2))
        };
        return Ok(tsv.rows.iter().filter_map(pair).collect());
    }
    if tsv.has("chrom_a") && tsv.has("bp_a_0b") && tsv.has("chrom_b") && tsv.has("bp_b_0b") {
        let cols = [
            tsv.col("chrom_a")?,
            tsv.col("bp_a_0b")?,
            tsv.col("chrom_b")?,
            tsv.col("bp_b_0b")?,
        ];
        return Ok(tsv
            .rows
            .iter()
            .filter_map(|r| pulsar_fusion_pair(r, cols))
            .collect());
    }
    let cols = bedpe_cols(tsv)?;
    Ok(tsv
        .rows
        .iter()
        .filter_map(|r| bedpe_pair(r, cols))
        .collect())
}

/// Convert native pulsar 0-based `bp_a_0b`/`bp_b_0b` to 1-based `end1`/`end2` coordinates (`+1`).
fn pulsar_fusion_pair(row: &[String], [c1, b1, c2, b2]: [usize; 4]) -> Option<Pair> {
    let p1 = cell(row, b1).parse::<usize>().ok()?.checked_add(1)?;
    let p2 = cell(row, b2).parse::<usize>().ok()?.checked_add(1)?;
    Some((cell(row, c1).to_owned(), p1, cell(row, c2).to_owned(), p2))
}

/// `chrom1 end1 chrom2 end2` column indices.
fn bedpe_cols(tsv: &Tsv) -> Result<[usize; 4], SimError> {
    Ok([
        tsv.col("chrom1")?,
        tsv.col("end1")?,
        tsv.col("chrom2")?,
        tsv.col("end2")?,
    ])
}

/// Header-indexed table whose header line may follow `##` metadata lines and start with `#`.
fn read_table(path: &Path) -> Result<Tsv, SimError> {
    let raw = std::fs::read_to_string(path).map_err(|e| io_err(path, e))?;
    let mut out = String::with_capacity(raw.len());
    let mut saw_head = false;
    for line in raw.lines() {
        if line.is_empty() || line.starts_with("##") {
            continue;
        }
        if saw_head {
            out.push_str(line);
            out.push('\n');
        } else {
            out.push_str(line.strip_prefix('#').unwrap_or(line));
            out.push('\n');
            saw_head = true;
        }
    }
    Ok(Tsv::parse(&out))
}

fn bedpe_pair(row: &[String], [c1, e1, c2, e2]: [usize; 4]) -> Option<Pair> {
    let (p1, p2) = (cell(row, e1).parse().ok()?, cell(row, e2).parse().ok()?);
    Some((cell(row, c1).to_owned(), p1, cell(row, c2).to_owned(), p2))
}

/// Support bin label of `n` junction reads.
fn support_bin(n: usize) -> &'static str {
    match n {
        0 => "0",
        1..=2 => "1-2",
        3..=9 => "3-9",
        10..=29 => "10-29",
        _ => "30+",
    }
}

fn near(a: &Pair, b: &Pair, tol: usize) -> bool {
    let same = |c1: &str, p1: usize, c2: &str, p2: usize| {
        c1 == b.0 && c2 == b.2 && p1.abs_diff(b.1) <= tol && p2.abs_diff(b.3) <= tol
    };
    same(&a.0, a.1, &a.2, a.3) || same(&a.2, a.3, &a.0, a.1)
}

fn bump(map: &mut BTreeMap<String, FusionRecall>, key: &str, found: bool) {
    let r = map.entry(String::from(key)).or_insert(FusionRecall {
        truth: 0,
        found: 0,
        recall: 0.0,
    });
    r.truth += 1;
    r.found += usize::from(found);
    r.recall = usize_to_f64(r.found) / usize_to_f64(r.truth);
}

/// Score fusion calls against `truth_fusions.tsv` (breakpoints matched in either order).
pub fn score_fusions(
    truth: &Path,
    calls: &Path,
    tolerance: usize,
) -> Result<FusionScore, SimError> {
    let t = read_table(truth)?;
    let (cols, class, split, span, name) = (
        bedpe_cols(&t)?,
        t.col("class")?,
        t.col("split_reads")?,
        t.col("spanning_pairs")?,
        t.col("name")?,
    );
    let truths: Vec<(Pair, &str, usize, &str)> = t
        .rows
        .iter()
        .filter_map(|r| {
            let n = cell(r, split).parse::<usize>().ok()? + cell(r, span).parse::<usize>().ok()?;
            Some((bedpe_pair(r, cols)?, cell(r, class), n, cell(r, name)))
        })
        .collect();
    let calls = read_pairs(&read_table(calls)?)?;
    let tp_calls = calls
        .iter()
        .filter(|c| truths.iter().any(|t| near(c, &t.0, tolerance)))
        .count();
    let (mut by_class, mut by_support, mut found) = (BTreeMap::new(), BTreeMap::new(), 0);
    let mut missed = Vec::new();
    for (pair, cls, n, id) in &truths {
        let hit = calls.iter().any(|c| near(c, pair, tolerance));
        found += usize::from(hit);
        if !hit {
            missed.push((*id).to_owned());
        }
        bump(&mut by_class, cls, hit);
        bump(&mut by_support, support_bin(*n), hit);
    }
    let precision = usize_to_f64(tp_calls) / usize_to_f64(calls.len().max(1));
    let recall = usize_to_f64(found) / usize_to_f64(truths.len().max(1));
    let f1 = if precision + recall > 0.0 {
        2.0 * precision * recall / (precision + recall)
    } else {
        0.0
    };
    Ok(FusionScore {
        tolerance,
        n_truth: truths.len(),
        n_calls: calls.len(),
        tp_calls,
        precision,
        recall,
        f1,
        by_class,
        by_support,
        missed,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const TRUTH: &str = "chrom1\tstart1\tend1\tchrom2\tstart2\tend2\tname\tscore\tstrand1\tstrand2\tclass\tsplit_reads\tspanning_pairs\n\
        chr1\t1239\t1240\tchr2\t5839\t5840\tA\t.\t+\t-\ttranslocation\t12\t3\n\
        chr1\t5000\t5001\tchr1\t9000\t9001\tB\t.\t+\t+\tdeletion/read-through\t1\t0\n";

    fn write(dir: &Path, name: &str, body: &str) -> std::path::PathBuf {
        let p = dir.join(name);
        std::fs::write(&p, body).expect("write");
        p
    }

    #[test]
    fn arriba_star_fusion_and_bedpe_calls_score_alike() {
        let dir = std::env::temp_dir().join("pulsar_sim_fusion_score");
        std::fs::create_dir_all(&dir).expect("dir");
        let truth = write(&dir, "truth.tsv", TRUTH);
        let calls = [
            (
                "arriba.tsv",
                "#gene1\tgene2\tbreakpoint1\tbreakpoint2\nX\tY\tchr1:1243\tchr2:5840\nX\tY\tchr3:5\tchr4:9\n",
            ),
            (
                "sf.tsv",
                "#FusionName\tLeftBreakpoint\tRightBreakpoint\nX--Y\tchr2:5838:-\tchr1:1240:+\nP--Q\tchr3:5:+\tchr4:9:+\n",
            ),
            (
                "calls.bedpe",
                "##fileformat=BEDPE\n#chrom1\tstart1\tend1\tchrom2\tstart2\tend2\nchr1\t1239\t1240\tchr2\t5839\t5840\nchr3\t4\t5\tchr4\t8\t9\n",
            ),
        ];
        for (name, body) in calls {
            let s = score_fusions(&truth, &write(&dir, name, body), 5).expect("score");
            assert_eq!((s.n_truth, s.n_calls, s.tp_calls), (2, 2, 1), "{name}");
            assert!((s.precision - 0.5).abs() < 1e-12 && (s.recall - 0.5).abs() < 1e-12);
            assert!((s.by_class["translocation"].recall - 1.0).abs() < 1e-12);
            assert_eq!(s.by_class["deletion/read-through"].found, 0);
            assert_eq!(
                (s.by_support["10-29"].found, s.by_support["1-2"].found),
                (1, 0)
            );
        }
        let strict = score_fusions(&truth, &dir.join("arriba.tsv"), 2).expect("strict");
        assert_eq!(strict.tp_calls, 0);
        let pulsar = write(
            &dir,
            "pulsar_fusions.tsv",
            "chrom_a\tbp_a_0b\tstrand_a\tchrom_b\tbp_b_0b\tstrand_b\tn_reads\tread_ids\tgene_a\tgene_b\n\
             chr1\t1239\t+\tchr2\t5839\t-\t15\tr1\tG1\tG2\n\
             chr1\t5000\t+\tchr1\t9000\t+\t2\tr2\tG1\tG3\n",
        );
        let exact = score_fusions(&truth, &pulsar, 0).expect("pulsar tolerance 0");
        assert_eq!((exact.n_truth, exact.n_calls, exact.tp_calls), (2, 2, 2));
        assert!((exact.f1 - 1.0).abs() < 1e-12);
    }

    #[test]
    fn simulated_fusion_outputs_roundtrip_through_the_scorer() {
        let mut cfg = sim_core::SimConfig::for_mode(sim_core::ReadMode::Sr);
        cfg.read_count = 3000;
        cfg.out_dir = std::env::temp_dir().join("pulsar_sim_fusion_e2e");
        cfg.event = sim_core::parse_events_toml(
            "[[event]]\nid = \"F\"\nkind = \"fusion\"\ntx = \"GENE1.1\"\nexon = 2\n\
             partner_tx = \"GENE5.1\"\npartner_exon = 3\nreciprocal = true\n",
        )
        .expect("events");
        let run = sim_core::simulate_run(&cfg, None, None).expect("sim");
        sim_io::write_simulation_outputs(&cfg, &run).expect("write");
        let read = |f: &str| std::fs::read_to_string(cfg.out_dir.join(f)).expect("read");
        let vcf = read("truth_variants.vcf");
        let bnd: Vec<&str> = vcf.lines().filter(|l| l.contains("SVTYPE=BND")).collect();
        assert_eq!(bnd.len(), 4);
        assert!(bnd[0].contains("MATEID=") && vcf.contains("##INFO=<ID=MATEID"));
        let sam = read("truth.sam");
        assert!(sam.lines().any(|l| l.contains("\tSA:Z:chr")));
        assert_eq!(read("truth_fusions.fa").matches('>').count(), 2);
        let truth = cfg.out_dir.join("truth_fusions.tsv");
        let s = score_fusions(&truth, &truth, 0).expect("self score");
        assert_eq!((s.n_truth, s.tp_calls, s.n_calls), (2, 2, 2));
        assert!((s.by_class["translocation"].recall - 1.0).abs() < 1e-12);
        let bundle = sim_io::load_truth_bundle(&cfg.out_dir).expect("bundle");
        let report = crate::score_bundle(&bundle, &bundle.alignments, None);
        assert!(
            (report.mapping_f1 - 1.0).abs() < 1e-12,
            "{}",
            report.mapping_f1
        );
    }
}
