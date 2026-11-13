//! `aligner.gtf` (the annotation an aligner is given, not the truth), `truth_hidden_transcripts.tsv`
//! and `truth_junction_novelty.tsv`; written only when `aligner_gtf_hide_fraction` is set.

use std::fmt::Write as _;
use std::fs;
use std::path::Path;

use sim_core::{
    JunctionTruth, KnownSplicing, SimConfig, SimError, Transcript, in_aligner_gtf, is_hidden,
};

use crate::{io_err, write_gtf_file};

fn aligner_txs<'a>(cfg: &SimConfig, f: f64, txs: &'a [Transcript]) -> Vec<&'a Transcript> {
    txs.iter()
        .filter(|t| in_aligner_gtf(t, f, cfg.seed))
        .collect()
}

/// `aligner.gtf` and `truth_hidden_transcripts.tsv` next to `transcripts.gtf`.
pub(crate) fn write_aligner_annotation(
    cfg: &SimConfig,
    out_dir: &Path,
    txs: &[Transcript],
) -> Result<(), SimError> {
    let Some(f) = cfg.aligner_gtf_hide_fraction else {
        return Ok(());
    };
    let kept = aligner_txs(cfg, f, txs);
    let known = KnownSplicing::from_transcripts(kept.iter().copied());
    write_gtf_file(out_dir.join("aligner.gtf"), kept)?;
    let mut out = String::from("tx_id\tgene_id\tchrom\tstrand\texons\tnovel_introns\n");
    for t in txs.iter().filter(|t| is_hidden(t, f, cfg.seed)) {
        let novel = t
            .introns()
            .iter()
            .filter(|&&(s, e)| !known.has_intron(&t.chrom, s, e))
            .count();
        let _ = writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}\t{novel}",
            t.tx_id,
            t.gene_id,
            t.chrom,
            t.strand.as_char(),
            t.exons.len()
        );
    }
    let path = out_dir.join("truth_hidden_transcripts.tsv");
    fs::write(&path, out).map_err(|e| io_err(&path, e))
}

/// `truth_junction_novelty.tsv`: every `truth_junctions.tsv` row classed against `aligner.gtf`.
pub(crate) fn write_junction_novelty(
    cfg: &SimConfig,
    txs: &[Transcript],
    rows: &[JunctionTruth],
) -> Result<(), SimError> {
    let Some(f) = cfg.aligner_gtf_hide_fraction else {
        return Ok(());
    };
    let known = KnownSplicing::from_transcripts(aligner_txs(cfg, f, txs));
    let mut out = String::from("junction_id\tnovelty\n");
    for r in rows {
        let class = known.novelty(&r.chrom, r.intron_start_0b, r.intron_end_0b);
        let _ = writeln!(out, "{}\t{class}", r.junction_id);
    }
    let path = cfg.out_dir.join("truth_junction_novelty.tsv");
    fs::write(&path, out).map_err(|e| io_err(&path, e))
}

#[cfg(test)]
mod tests {
    use std::collections::{HashMap, HashSet};
    use std::path::PathBuf;

    use sim_core::{CohortDesign, plan_cohort, plan_run};

    use crate::{parse_gtf_file, simulate_cohort_to_dir};

    use super::*;

    const DESIGN: &str = "samples = 3\ncases = 1\ndepth = 3000.0\nlatent_factors = 1\n\
        [[sample_event]]\nsample = \"CASE_01\"\nid = \"PE1\"\nkind = \"pseudoexon\"\n\
        gene = \"GENE5\"\nhaplotype = 1\npsi = 0.8\n";

    fn cohort(hide: Option<f64>, tag: &str) -> PathBuf {
        let out = std::env::temp_dir().join(format!("pulsar_sim_aligner_gtf_{tag}"));
        let _ = fs::remove_dir_all(&out);
        let cfg = SimConfig {
            out_dir: out.clone(),
            write_sam: false,
            aligner_gtf_hide_fraction: hide,
            event: sim_core::parse_events_toml(
                "[[event]]\nid = \"SK\"\nkind = \"exon_skip\"\ngene = \"GENE4\"\nexon = 2\npsi = 0.5\n",
            )
            .expect("events"),
            ..SimConfig::default()
        };
        let design = CohortDesign::from_toml_str(DESIGN).expect("design");
        let mut plan = plan_run(&cfg, None, None, None).expect("plan");
        let c = plan_cohort(&cfg, &design, &plan.reference, None).expect("cohort");
        simulate_cohort_to_dir(&cfg, &mut plan, &c).expect("cohort run");
        out
    }

    fn table(path: &Path) -> Vec<Vec<String>> {
        let raw = fs::read_to_string(path).expect("read");
        raw.lines()
            .skip(1)
            .map(|l| l.split('\t').map(String::from).collect())
            .collect()
    }

    #[test]
    fn cohort_shares_one_aligner_gtf_without_event_or_hidden_isoforms() {
        let out = cohort(Some(0.5), "on");
        let truth = parse_gtf_file(out.join("cohort/transcripts.gtf")).expect("truth gtf");
        let aligner = parse_gtf_file(out.join("cohort/aligner.gtf")).expect("aligner gtf");
        let ids: HashSet<&str> = aligner.iter().map(|t| t.tx_id.as_str()).collect();
        let hidden: Vec<String> = table(&out.join("cohort/truth_hidden_transcripts.tsv"))
            .into_iter()
            .map(|r| r[0].clone())
            .collect();
        assert!(!hidden.is_empty() && aligner.len() + hidden.len() < truth.len());
        assert!(hidden.iter().all(|h| !ids.contains(h.as_str())));
        assert!(
            ids.iter().all(|t| t.rsplit('.').next() != Some("SK")),
            "event isoforms leak"
        );
        let known = KnownSplicing::from_transcripts(&aligner);
        for s in ["CTRL_01", "CASE_01"] {
            let jx = table(&out.join(s).join("truth_junctions.tsv"));
            let class: HashMap<String, String> =
                table(&out.join(s).join("truth_junction_novelty.tsv"))
                    .into_iter()
                    .map(|r| (r[0].clone(), r[1].clone()))
                    .collect();
            assert_eq!(class.len(), jx.len(), "{s}");
            for r in &jx {
                let (st, en) = (r[4].parse().expect("s"), r[5].parse().expect("e"));
                assert_eq!(class[&r[0]], known.novelty(&r[3], st, en), "{s} {}", r[0]);
            }
            let skip = jx
                .iter()
                .find(|r| r[2].rsplit('.').next() == Some("SK"))
                .expect("skip junction");
            assert_ne!(
                class[&skip[0]], "annotated",
                "{s}: event junction must be novel"
            );
        }
        let pe = table(&out.join("CASE_01/truth_junctions.tsv"));
        let pe = pe
            .iter()
            .find(|r| r[2].rsplit('.').next() == Some("PE1"))
            .expect("private junction");
        assert_eq!(
            known.novelty(&pe[3], pe[4].parse().expect("s"), pe[5].parse().expect("e")),
            "novel_not_in_catalog"
        );
    }

    #[test]
    fn off_by_default() {
        let out = cohort(None, "off");
        for f in [
            "cohort/aligner.gtf",
            "cohort/truth_hidden_transcripts.tsv",
            "CTRL_01/truth_junction_novelty.tsv",
        ] {
            assert!(!out.join(f).exists(), "{f}");
        }
        let cfg = fs::read_to_string(out.join("CTRL_01/truth.config.toml")).expect("cfg");
        assert!(!cfg.contains("aligner_gtf"), "config TOML unchanged");
    }
}
