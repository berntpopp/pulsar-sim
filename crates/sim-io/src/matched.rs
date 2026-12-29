//! Matched multi-platform runner (`sr`, `ont-drna`, `ont-cdna`, `hifi`) with zero genome clones
//! and hard-linked `reference.fa` across platform directories.

use std::fs;
use std::path::{Path, PathBuf};

use sim_core::haplotype::synthesize_phased_variants;
use sim_core::{ReadMode, ReferenceData, SimConfig, SimError, build_synthetic_reference, plan_run};

use crate::{
    aligner_gtf, io_err, load_external_reference, parse_vcf_file, prehash_inputs,
    stream_sample_to_dir, write_fasta_file, write_gtf_file,
};

const MATCHED_MODES: [ReadMode; 4] = [
    ReadMode::Sr,
    ReadMode::OntDrna,
    ReadMode::OntCdna,
    ReadMode::Hifi,
];

/// Simulate all four platforms from the same genome, variants, seed, and biology without cloning
/// `chroms` or rewriting `reference.fa` four times.
pub fn simulate_matched_to_dir(cfg: &SimConfig) -> Result<(), SimError> {
    cfg.validate()?;
    prehash_inputs(cfg);
    let mut reference = match (&cfg.fasta_path, &cfg.gtf_path) {
        (Some(fa), Some(gtf)) => load_external_reference(fa, gtf)?,
        _ => build_synthetic_reference(cfg),
    };
    let mut variants = match &cfg.vcf_path {
        Some(vp) => parse_vcf_file(vp)?,
        None => synthesize_phased_variants(cfg, &reference),
    };
    let tpm = cfg
        .expression_tsv
        .as_ref()
        .map(crate::parse_tpm_table)
        .transpose()?;
    let mut base_txs = std::mem::take(&mut reference.transcripts);
    let has_events = !cfg.event.is_empty();
    let mut first_fa: Option<PathBuf> = None;

    for (idx, mode) in MATCHED_MODES.into_iter().enumerate() {
        let last = idx + 1 == MATCHED_MODES.len();
        let mut m_cfg = cfg.with_platform(mode);
        m_cfg.out_dir = cfg.out_dir.join(mode.as_str());
        let ref_in = ReferenceData {
            chroms: std::mem::take(&mut reference.chroms),
            transcripts: if last {
                std::mem::take(&mut base_txs)
            } else {
                base_txs.clone()
            },
            cds: std::mem::take(&mut reference.cds),
        };
        let vars_in = if has_events && !last {
            variants.clone()
        } else {
            std::mem::take(&mut variants)
        };
        let plan = plan_run(&m_cfg, Some(ref_in), Some(vars_in), tpm.as_ref())?;
        let shared = first_fa.as_deref();
        stream_sample_to_dir(&m_cfg, &plan, true, shared, None)?;
        if first_fa.is_none() {
            first_fa = Some(m_cfg.out_dir.join("reference.fa"));
        }
        reference.chroms = plan.reference.chroms;
        reference.cds = plan.reference.cds;
        if !has_events {
            variants = plan.variants;
        }
    }
    Ok(())
}

pub(crate) fn write_reference_files(
    cfg: &SimConfig,
    out_dir: &Path,
    reference: &ReferenceData,
) -> Result<(), SimError> {
    write_ref_shared(cfg, out_dir, reference, None)
}

/// Write reference files, hard-linking `reference.fa` from `shared_fasta` when provided (falling
/// back to a normal write if hard-linking fails across filesystems).
pub(crate) fn write_ref_shared(
    cfg: &SimConfig,
    out_dir: &Path,
    reference: &ReferenceData,
    shared_fasta: Option<&Path>,
) -> Result<(), SimError> {
    fs::create_dir_all(out_dir).map_err(|e| io_err(out_dir, e))?;
    let dst_fa = out_dir.join("reference.fa");
    // Unlink before either hard-link or plain write so overwriting never mutates hard-linked siblings.
    let _ = fs::remove_file(&dst_fa);
    let linked = shared_fasta.is_some_and(|src| fs::hard_link(src, &dst_fa).is_ok());
    if !linked {
        write_fasta_file(&dst_fa, &reference.chroms)?;
    }
    write_gtf_file(out_dir.join("transcripts.gtf"), &reference.transcripts)?;
    aligner_gtf::write_aligner_annotation(cfg, out_dir, &reference.transcripts)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[cfg(unix)]
    use std::os::unix::fs::MetadataExt;

    #[test]
    fn matched_hardlinks_reference_and_protects_siblings_on_overwrite() {
        let dir = std::env::temp_dir().join("pulsar_sim_matched_hardlink_test");
        let _ = fs::remove_dir_all(&dir);
        let cfg = SimConfig {
            out_dir: dir.clone(),
            read_count: 16,
            seed: 42,
            ..SimConfig::for_mode(ReadMode::Sr)
        };
        simulate_matched_to_dir(&cfg).expect("matched");
        let sr_path = dir.join("sr/reference.fa");
        let sr_fa = fs::read(&sr_path).expect("sr fa");
        #[cfg(unix)]
        let sr_ino = fs::metadata(&sr_path).expect("sr meta").ino();
        for mode in ["ont-drna", "ont-cdna", "hifi"] {
            let p = dir.join(mode).join("reference.fa");
            assert_eq!(fs::read(&p).expect("mode fa"), sr_fa);
            #[cfg(unix)]
            assert_eq!(fs::metadata(&p).expect("mode meta").ino(), sr_ino);
            assert!(dir.join(mode).join("truth.bam").exists());
        }
        // Re-running sr/ must unlink before rewriting so hifi/ keeps its original reference.
        let rerun_cfg = SimConfig {
            out_dir: dir.join("sr"),
            read_count: 8,
            seed: 7,
            ..SimConfig::for_mode(ReadMode::Sr)
        };
        let mut rerun_ref = build_synthetic_reference(&rerun_cfg);
        rerun_ref.chroms[0].seq.truncate(64);
        write_reference_files(&rerun_cfg, &rerun_cfg.out_dir, &rerun_ref).expect("rewrite sr");
        assert_eq!(
            fs::read(dir.join("hifi/reference.fa")).expect("hifi"),
            sr_fa
        );
        assert_ne!(fs::read(&sr_path).expect("sr new"), sr_fa);
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn matched_with_events_keeps_identical_gtf_across_platforms() {
        let dir = std::env::temp_dir().join("pulsar_sim_matched_events_test");
        let _ = fs::remove_dir_all(&dir);
        let mut cfg = SimConfig::for_scenario(sim_core::ScenarioPreset::LongCassetteSkip);
        cfg.out_dir = dir.clone();
        cfg.read_count = 12;
        cfg.event = sim_core::parse_events_toml(
            "[[event]]\nid = \"ev1\"\nkind = \"exon_skip\"\ngene = \"GENE3\"\nexon = 2\nhaplotype = 1\npsi = 0.5\n",
        )
        .expect("event");
        simulate_matched_to_dir(&cfg).expect("matched events");
        let sr_gtf = fs::read_to_string(dir.join("sr/transcripts.gtf")).expect("sr gtf");
        for mode in ["ont-drna", "ont-cdna", "hifi"] {
            let gtf = fs::read_to_string(dir.join(mode).join("transcripts.gtf")).expect("gtf");
            assert_eq!(gtf, sr_gtf);
        }
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn matched_honors_expression_tsv() {
        let dir = std::env::temp_dir().join("pulsar_sim_matched_tpm_test");
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).expect("dir");
        let tpm_path = dir.join("tpm.tsv");
        fs::write(&tpm_path, "GENE3\t1000.0\n").expect("write tpm");
        let cfg = SimConfig {
            out_dir: dir.join("out"),
            read_count: 16,
            seed: 42,
            expression_tsv: Some(tpm_path),
            ..SimConfig::for_mode(ReadMode::Sr)
        };
        simulate_matched_to_dir(&cfg).expect("matched tpm");
        for mode in ["sr", "ont-drna", "ont-cdna", "hifi"] {
            let reads = fs::read_to_string(cfg.out_dir.join(mode).join("truth_reads.tsv"))
                .expect("truth_reads");
            assert!(
                reads
                    .lines()
                    .skip(1)
                    .all(|l| l.split('\t').nth(2) == Some("GENE3")),
                "{mode} did not honor expression_tsv"
            );
        }
        let _ = fs::remove_dir_all(&dir);
    }
}
