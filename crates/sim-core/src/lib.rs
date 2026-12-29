//! `sim-core` — Pure, synchronous, zero-I/O RNA-seq simulation engine and invariant verifier.

pub mod aligner_annotation;
pub mod cigar;
pub mod cohort;
mod cohort_fit;
pub mod cohort_model;
mod cohort_outliers;
pub mod cohort_qtl;
pub mod cohort_technical;
#[cfg(test)]
mod cohort_tests;
pub mod config;
pub mod engine;
mod event_apply;
mod event_ops;
mod event_siblings;
pub mod events;
pub mod expression;
mod fusion;
mod fusion_lift;
#[cfg(test)]
mod fusion_tests;
pub mod genome;
pub mod haplotype;
mod homopolymer;
pub mod libprep;
pub mod library;
pub mod loci;
pub mod long_read;
pub mod math;
pub mod molecules;
mod poison_exon;
pub mod profile;
mod pseudoexon_sites;
pub mod quality;
mod read_ends;
pub mod read_gen;
pub mod realism;
pub mod sites;
mod smn;
mod splice_noise;
mod trace_window;

#[cfg(test)]
mod event_tests;

pub use aligner_annotation::{KnownSplicing, in_aligner_gtf, is_hidden};
pub use cigar::{
    AlignmentMeta, CigarOp, ReadBaseStep, ReplayEdit, TruthAlignment, cigar_read_len,
    cigar_ref_span, compose_and_verify_alignment, extract_cigar_introns, format_cigar, parse_cigar,
    verify_read_invariant, write_cigar,
};
pub use cohort::{build_de_truth, build_gene_ase_priors};
pub use cohort_model::{
    CohortDesign, CohortGene, CohortPlan, CohortSample, ExpressionOutlier, FIT, FittedParams,
    Residuals, SampleEvent, plan_cohort, plan_cohort_with_qtl,
};
pub use cohort_outliers::{SplicingOutlier, residual_sd_log2};
pub use cohort_qtl::{CohortGenotypes, Qtl, QtlKind, winners_curse_z};
pub use cohort_technical::{Composition, TECHNICAL_COLUMNS, Technical, TechnicalTable};
pub use config::{
    DrnaChemistry, HifiQualityBins, ReadMode, ScenarioPreset, SimConfig, SimError, derive_rng_seed,
    hex_encode,
};
pub use engine::{
    RunPlan, RunTally, RunTruth, finalize_truth, plan_run, simulate_matched_platforms,
    simulate_run, stream_run,
};
pub use events::{
    AltSite, DogTruth, EventKind, EventSpec, EventTruth, merge_causal_variants, parse_events_toml,
};
pub use expression::{ExprUnits, ExpressionPlan, TpmTable};
pub use fusion::{Breakend, FusionClass, FusionFrame, FusionModel, FusionTruth};
pub use genome::{
    Chrom, Exon, ReferenceData, SpliceEventKind, Strand, Transcript, build_synthetic_reference,
};
pub use haplotype::{
    AllelicRegime, AsjTruth, DifferentialGeneTruth, EditingEnzyme, GeneAseTruth, Haplotype,
    JunctionTruth, PhasedVariant, RnaEditingSite, SpliceOutlierTruth, TxBase,
};
pub use libprep::{LibPrep, PcrFamilies, UmiLocation};
pub use library::Strandedness;
pub use molecules::{SampledMolecule, gc_survival_multiplier, sample_molecule, trace_gc_fraction};
pub use profile::{EmpiricalProfile, learn_profile_from_alignments};
pub use read_gen::{
    FastqRecord, MoleculeResult, PreparedTx, ReadArtifact, SimRunOutput, TruthReadRow,
};
pub use realism::{
    ContinuousMetricRow, DiscreteMetricRow, ObservedDistributions, RealismReport,
    compare_distributions,
};

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn background_rna_defaults_are_per_platform_and_off_in_scenarios() {
        assert!(SimConfig::for_mode(ReadMode::Sr).pre_mrna_fraction > 0.04);
        assert!(SimConfig::for_mode(ReadMode::OntCdna).pre_mrna_fraction > 0.06);
        assert!(
            SimConfig::for_mode(ReadMode::OntDrna)
                .pre_mrna_fraction
                .abs()
                < f64::EPSILON
        );
        assert!(SimConfig::for_mode(ReadMode::Hifi).pre_mrna_fraction.abs() < f64::EPSILON);
        assert!((SimConfig::for_mode(ReadMode::Hifi).splice_noise - 1.0).abs() < f64::EPSILON);
        let s = SimConfig::for_scenario(ScenarioPreset::ShortIndelGrid);
        assert!(s.splice_noise.abs() < f64::EPSILON && s.pre_mrna_fraction.abs() < f64::EPSILON);
        assert!(
            SimConfig::default().splice_noise.abs() < f64::EPSILON,
            "old configs keep noise off"
        );
    }

    #[test]
    fn all_modes_and_presets_satisfy_h1_invariants() {
        for mode in [
            ReadMode::Sr,
            ReadMode::OntCdna,
            ReadMode::OntDrna,
            ReadMode::Hifi,
        ] {
            let mut cfg = SimConfig::for_mode(mode);
            cfg.read_count = 32;
            if mode == ReadMode::OntDrna {
                cfg.uracil_alphabet = true;
            }
            let out = simulate_run(&cfg, None, None).expect("simulation must succeed");
            assert_eq!(out.r1_fastq.len(), 32);
            for aln in &out.alignments {
                let seq = out
                    .reference
                    .chrom_seq(&aln.chrom)
                    .expect("chrom must exist");
                verify_read_invariant(aln, seq).expect("invariant must hold");
            }
        }
        for preset in ScenarioPreset::ALL {
            let mut cfg = SimConfig::for_scenario(preset);
            cfg.read_count = 24;
            let out = simulate_run(&cfg, None, None).expect("scenario must succeed");
            assert_eq!(out.truth_reads.len(), 24);
        }
    }

    #[test]
    fn multithreaded_simulation_is_bitwise_deterministic_h2() {
        let cfg1 = SimConfig {
            read_count: 60,
            threads: 1,
            ..SimConfig::default()
        };
        let cfg16 = SimConfig {
            threads: 16,
            ..cfg1.clone()
        };

        let out1 = simulate_run(&cfg1, None, None).expect("t1 run");
        let out16 = simulate_run(&cfg16, None, None).expect("t16 run");
        assert_eq!(out1, out16);
    }

    #[test]
    fn editing_sites_excluded_from_variants() {
        let cfg = SimConfig::for_scenario(ScenarioPreset::AdarEditingStrand);
        let out = simulate_run(&cfg, None, None).expect("editing scenario");
        assert!(out.editing_sites.len() >= 2);
        for ed in &out.editing_sites {
            assert!(
                !out.variants
                    .iter()
                    .any(|v| v.chrom == ed.chrom && v.pos_0b == ed.pos_0b),
                "RNA editing site must never appear in truth_variants.vcf"
            );
        }
    }

    #[test]
    fn toxic_pseudoexon_nmd_and_zero_psi_skip_mechanistics() {
        let mut cfg = SimConfig::for_scenario(ScenarioPreset::LongCassetteSkip);
        cfg.read_count = 160;
        let out = simulate_run(&cfg, None, None).expect("cassette skip");
        assert!(
            !out.truth_reads.iter().any(|r| r.tx_id == "GENE1.SE1"),
            "Psi=0 isoform GENE1.SE1 must never emit reads"
        );
        let cryptic_tx = out
            .reference
            .transcripts
            .iter()
            .find(|t| t.event_kind == SpliceEventKind::CrypticPseudoexon)
            .expect("cryptic tx");
        let seq = out.reference.chrom_seq(&cryptic_tx.chrom).expect("chrom");
        let pe = cryptic_tx.exons[2];
        assert_eq!(&seq[pe.start_0b + 13..pe.start_0b + 16], b"TGA");
        assert!(
            out.variants
                .iter()
                .any(|v| v.chrom == cryptic_tx.chrom && v.pos_0b == pe.start_0b - 2 && v.h1_alt),
            "causal H1 splice variant must be stamped at pseudo_start - 2"
        );
        let de1 = out
            .de_truth
            .iter()
            .find(|d| d.gene_id == "GENE1")
            .expect("GENE1 DE");
        assert!(
            de1.has_toxic_exon && de1.log2_fc < -0.4 && de1.regime == AllelicRegime::NmdDepleted
        );

        let mut chx_cfg = cfg.clone();
        chx_cfg.nmd_inhibition = true;
        let chx_out = simulate_run(&chx_cfg, None, None).expect("cycloheximide run");
        let chx_de1 = chx_out
            .de_truth
            .iter()
            .find(|d| d.gene_id == "GENE1")
            .expect("GENE1 CHX");
        assert!(chx_de1.log2_fc.abs() < 1e-6);
    }

    #[test]
    fn profile_learning_roundtrip() {
        let mut cfg = SimConfig::for_mode(ReadMode::Sr);
        cfg.read_count = 600;
        cfg.sample_id = String::from("CASE_01");
        cfg.seed = 542;
        let orig = simulate_run(&cfg, None, None).expect("source run");
        let learned = learn_profile_from_alignments("learned-sr", &orig.alignments);
        let toml_s = learned.to_toml_string().expect("profile toml");
        let parsed = EmpiricalProfile::from_toml_str(&toml_s).expect("parse profile");
        assert_eq!(parsed.read_len, 150);

        let mut replay_cfg = SimConfig::for_mode(ReadMode::Sr);
        replay_cfg.apply_profile(&parsed);
        replay_cfg.read_count = 600;
        let replay = simulate_run(&replay_cfg, None, None).expect("replay sim");
        let q_orig: Vec<f64> = orig
            .r1_fastq
            .iter()
            .flat_map(|r| r.qual.iter().map(|&q| f64::from(q - 33)))
            .collect();
        let q_rep: Vec<f64> = replay
            .r1_fastq
            .iter()
            .flat_map(|r| r.qual.iter().map(|&q| f64::from(q - 33)))
            .collect();
        assert!(math::ks_two_sample(&q_orig, &q_rep) <= 0.10);
        assert!(math::wasserstein_iqr_norm(&q_orig, &q_rep) <= 0.10);
        assert!(math::jsd_bits(&parsed.indel_len_probs, &[0.74, 0.14, 0.07, 0.05]) <= 0.02);
    }

    #[test]
    fn matched_platforms_and_literature_artifacts_satisfy_invariants() {
        let mut cfg = SimConfig::for_mode(ReadMode::Sr);
        cfg.read_count = 80;
        cfg.pre_mrna_fraction = 0.18;
        cfg.chimera_rate = 0.15;
        cfg.pcr_dup_rate = 0.20;
        cfg.gc_bias_strength = 3.5;

        let matched =
            simulate_matched_platforms(&cfg, &[ReadMode::Sr, ReadMode::OntDrna, ReadMode::Hifi])
                .expect("matched platform simulation");
        assert_eq!(matched.len(), 3);
        // Same biology: allele-specific truth is shared across platforms (HiFi size selection only
        // reweights transcripts, so compare genes, not per-isoform mixtures).
        let pis =
            |i: usize| -> Vec<f64> { matched[i].1.ase_truth.iter().map(|g| g.pi_truth).collect() };
        assert_eq!(pis(0), pis(1));
        let genes = |i: usize| -> Vec<&str> {
            matched[i]
                .1
                .ase_truth
                .iter()
                .map(|g| g.gene_id.as_str())
                .collect()
        };
        assert_eq!(genes(1), genes(2));

        for (_, run) in &matched {
            assert!(run.truth_reads.iter().any(|r| r.tx_id.ends_with("_PRE")));
            assert!(run.alignments.iter().any(|a| a.flag & 0x400 != 0));
            for aln in &run.alignments {
                let seq = run.reference.chrom_seq(&aln.chrom).expect("chrom");
                verify_read_invariant(aln, seq).expect("CIGAR replay invariant");
            }
        }
        let prof = learn_profile_from_alignments("drna-art", &matched[1].1.alignments);
        assert!(prof.pre_mrna_fraction > 0.05);
        assert!(prof.chimera_rate > 0.05);
        assert!(prof.pcr_dup_rate > 0.05);
    }

    #[test]
    fn drna_chemistry_switches_error_model_only_in_drna_mode() {
        let rna004 = SimConfig::for_mode(ReadMode::OntDrna);
        assert_eq!(rna004.drna_chemistry, DrnaChemistry::Rna004);
        let mut rna002 = rna004.clone();
        rna002.set_drna_chemistry(DrnaChemistry::parse_str("rna002").expect("valid"));
        assert!(rna002.sub_rate > 5.0 * rna004.sub_rate);
        assert!((rna002.chimera_rate - 0.026).abs() < 1e-12);
        // Re-targeting keeps the chosen chemistry's rates; other modes are untouched.
        let back = SimConfig::for_mode(ReadMode::Sr).with_platform(ReadMode::OntDrna);
        assert!((back.sub_rate - rna004.sub_rate).abs() < 1e-12);
        assert!((back.chimera_rate - rna004.chimera_rate).abs() < 1e-12);
        let mut sr = SimConfig::for_mode(ReadMode::Sr);
        sr.set_drna_chemistry(DrnaChemistry::Rna002);
        assert!((sr.sub_rate - SimConfig::for_mode(ReadMode::Sr).sub_rate).abs() < 1e-12);
        assert!(DrnaChemistry::parse_str("rna003").is_err());
    }
}
