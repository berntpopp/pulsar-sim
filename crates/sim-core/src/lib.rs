//! `sim-core` — Pure, synchronous, zero-I/O RNA-seq simulation engine and invariant verifier.

pub mod cigar;
pub mod config;
pub mod genome;
pub mod haplotype;
pub mod math;
pub mod read_gen;
pub mod realism;

pub use cigar::{
    AlignmentMeta, CigarOp, ReadBaseStep, ReplayEdit, TruthAlignment, cigar_read_len,
    cigar_ref_span, compose_and_verify_alignment, extract_cigar_introns, format_cigar, parse_cigar,
    verify_read_invariant,
};
pub use config::{ReadMode, ScenarioPreset, SimConfig, SimError, derive_rng_seed, hex_encode};
pub use genome::{
    Chrom, Exon, ReferenceData, SpliceEventKind, Strand, Transcript, build_synthetic_reference,
};
pub use haplotype::{
    AsjTruth, EditingEnzyme, GeneAseTruth, Haplotype, JunctionTruth, PhasedVariant, RnaEditingSite,
    SpliceOutlierTruth, TxBase,
};
pub use read_gen::{FastqRecord, SimRunOutput, TruthReadRow, simulate_run};
pub use realism::{ContinuousMetricRow, DiscreteMetricRow, RealismReport, evaluate_realism};

#[cfg(test)]
mod tests {
    use super::*;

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
    fn editing_sites_excluded_from_variants_and_realism_passes_h4() {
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
        let report = evaluate_realism(42).expect("realism eval");
        assert!(
            report.all_passed,
            "all H4 realism gates must pass: {report:#?}"
        );
    }
}
