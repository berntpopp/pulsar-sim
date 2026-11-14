//! `sim-io` — Filesystem I/O for FASTA, GTF, VCF, FASTQ/FASTQ.gz, SAM/BAM, truth TSVs, and provenance sidecars.

mod aligner_gtf;
pub mod bam;
#[cfg(test)]
mod cohort_geno_tests;
pub mod cohort_io;
#[cfg(test)]
mod cohort_private_tests;
pub mod genotypes;
pub mod parsers;
pub mod sam_bam;
pub mod truth_events;
pub mod writer;

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;
use std::path::Path;

use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use sim_core::{
    AllelicRegime, AsjTruth, DifferentialGeneTruth, EditingEnzyme, EmpiricalProfile, EventTruth,
    GeneAseTruth, JunctionTruth, PhasedVariant, RealismReport, ReferenceData, RnaEditingSite,
    RunPlan, RunTally, RunTruth, SimConfig, SimError, SimRunOutput, SpliceEventKind,
    SpliceOutlierTruth, Strand, TruthAlignment, finalize_truth, stream_run,
};

pub use cohort_io::{
    load_cohort_design, parse_tpm_table, simulate_cohort_counts_only, simulate_cohort_to_dir,
};
pub use genotypes::{load_cohort_genotypes, parse_qtl_tsv, parse_vcf_sample, truth_qtl_tsv};
pub use parsers::{
    load_external_reference, parse_fasta_file, parse_fasta_str, parse_gtf_file, parse_gtf_str,
    parse_vcf_column, parse_vcf_file, parse_vcf_str, read_fastq_file, read_text_file,
    write_fasta_file, write_fastq_file, write_gtf_file, write_vcf_file,
};
pub use sam_bam::{
    parse_sam_str, read_primary_alignments, read_sam_or_bam, render_sam_string, write_bam_file,
    write_sam_file,
};
pub use truth_events::{load_events_file, write_dog_tsv, write_events_tsv, write_fusions};
pub use writer::{RunWriter, prehash_inputs};

/// Provenance sidecar manifest written to `<out>.prov.json`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ProvenanceManifest {
    /// Tool name (`pulsar-sim`).
    pub tool: String,
    /// Semantic version (`0.1.0`).
    pub version: String,
    /// Master deterministic seed.
    pub seed: u64,
    /// Sample identifier.
    pub sample_id: String,
    /// Sequencing platform mode.
    pub read_mode: String,
    /// Optional adversarial scenario preset name.
    pub scenario: Option<String>,
    /// Hex-encoded SHA-256 digest of the canonical TOML configuration.
    pub config_sha256: String,
    /// Hex-encoded SHA-256 digest of every streamed output file (`file_name -> sha256`).
    pub output_sha256: BTreeMap<String, String>,
    /// SHA-256 of each input file by config field (`fasta_path`, `gtf_path`, ...): the config hash
    /// only covers paths, so a changed file behind the same path must still change provenance.
    #[serde(default)]
    pub input_sha256: BTreeMap<String, String>,
    /// Total simulated RNA molecules.
    pub read_count: usize,
    /// Total emitted SAM alignment records.
    pub alignment_count: usize,
}

/// Loaded ground-truth bundle from a simulation output directory for `sim-score`.
#[derive(Debug, Clone)]
pub struct LoadedTruthBundle {
    /// Ground-truth SAM alignments (`truth.sam`).
    pub alignments: Vec<TruthAlignment>,
    /// Phased germline variants (`truth_variants.vcf`).
    pub variants: Vec<PhasedVariant>,
    /// Strand-aware RNA editing sites (`truth_editing.tsv`).
    pub editing_sites: Vec<RnaEditingSite>,
    /// Per-gene ASE truth (`truth_ase.tsv`).
    pub ase_truth: Vec<GeneAseTruth>,
    /// Per-junction ASJ truth (`truth_asj.tsv`).
    pub asj_truth: Vec<AsjTruth>,
    /// Splice junction truth (`truth_junctions.tsv`).
    pub junction_truth: Vec<JunctionTruth>,
    /// Cohort splicing outlier truth (`truth_outliers.tsv`).
    pub outlier_truth: Vec<SpliceOutlierTruth>,
    /// Differential gene expression and NMD truth (`truth_de.tsv`).
    pub de_truth: Vec<DifferentialGeneTruth>,
}

/// Truth alignments of a simulation directory: `truth.bam` (always written), else `truth.sam`.
#[must_use]
pub fn truth_alignment_path(dir: &Path) -> std::path::PathBuf {
    let bam = dir.join("truth.bam");
    if bam.exists() {
        bam
    } else {
        dir.join("truth.sam")
    }
}

/// Convert a `std::io::Error` + path into `SimError::Io`.
#[must_use]
pub fn io_err(path: impl AsRef<Path>, source: std::io::Error) -> SimError {
    SimError::Io {
        path: path.as_ref().display().to_string(),
        source,
    }
}

/// Load a `SimConfig` from a `.toml` file on disk.
pub fn load_config_file(path: impl AsRef<Path>) -> Result<SimConfig, SimError> {
    let raw = fs::read_to_string(path.as_ref()).map_err(|e| io_err(path, e))?;
    SimConfig::from_toml_str(&raw)
}

/// Load an `EmpiricalProfile` from a `.toml` file on disk.
pub fn load_profile_file(path: impl AsRef<Path>) -> Result<EmpiricalProfile, SimError> {
    let raw = fs::read_to_string(path.as_ref()).map_err(|e| io_err(path, e))?;
    EmpiricalProfile::from_toml_str(&raw)
}

/// Write an `EmpiricalProfile` to a `.toml` file on disk.
pub fn write_profile_file(
    path: impl AsRef<Path>,
    profile: &EmpiricalProfile,
) -> Result<(), SimError> {
    if let Some(parent) = path.as_ref().parent() {
        fs::create_dir_all(parent).map_err(|e| io_err(parent, e))?;
    }
    let text = profile.to_toml_string()?;
    fs::write(path.as_ref(), text).map_err(|e| io_err(path, e))
}

/// Write all outputs of an in-memory run (reads via the streaming encoders, then truth tables).
pub fn write_simulation_outputs(
    cfg: &SimConfig,
    run: &SimRunOutput,
) -> Result<ProvenanceManifest, SimError> {
    let mut writer = RunWriter::create(cfg, &run.reference)?;
    writer.write_parts(
        &run.r1_fastq.iter().collect::<Vec<_>>(),
        &run.r2_fastq.iter().collect::<Vec<_>>(),
        &run.alignments.iter().collect::<Vec<_>>(),
        &run.truth_reads.iter().collect::<Vec<_>>(),
    )?;
    let digests = writer.finish()?;
    write_truth_tables(cfg, run)?;
    write_sidecars(cfg, digests, run.alignments.len())
}

/// Stream a run straight to disk: bounded memory regardless of `read_count`.
pub fn simulate_to_dir(cfg: &SimConfig, plan: &RunPlan) -> Result<ProvenanceManifest, SimError> {
    let (manifest, ..) = stream_sample_to_dir(cfg, plan, true)?;
    Ok(manifest)
}

/// Stream one sample to `cfg.out_dir`; returns the manifest, the streamed truth tally, and the
/// finalised event truth rows.
pub(crate) fn stream_sample_to_dir(
    cfg: &SimConfig,
    plan: &RunPlan,
    standalone: bool,
) -> Result<(ProvenanceManifest, RunTally, Vec<EventTruth>), SimError> {
    let (streamed, copied) = std::thread::scope(|s| {
        // The reference copy does not depend on the reads: write it while they stream.
        let copy = standalone
            .then(|| s.spawn(|| write_reference_files(cfg, &cfg.out_dir, &plan.reference)));
        let streamed = RunWriter::create(cfg, &plan.reference).and_then(|mut writer| {
            let tally = stream_run(cfg, plan, |chunk| writer.write_chunk(chunk))?;
            Ok((tally, writer.finish()?))
        });
        let copied = copy.map_or(Ok(()), |h| {
            h.join().unwrap_or_else(|_| {
                Err(SimError::InvalidInput(String::from(
                    "reference writer thread panicked",
                )))
            })
        });
        (streamed, copied)
    });
    let (tally, digests) = streamed?;
    copied?;
    let truth = finalize_truth(cfg, plan, &tally);
    let de = standalone.then_some(plan.de_truth.as_slice());
    write_tables(cfg, &plan.variants, &truth, de)?;
    aligner_gtf::write_junction_novelty(cfg, &plan.reference.transcripts, &truth.junction_truth)?;
    let manifest = write_sidecars(cfg, digests, tally.alignments)?;
    Ok((manifest, tally, truth.event_truth))
}

/// Write reference, annotation, and all non-read truth tables for a run.
pub fn write_truth_tables(cfg: &SimConfig, run: &SimRunOutput) -> Result<(), SimError> {
    write_reference_files(cfg, &cfg.out_dir, &run.reference)?;
    let truth = RunTruth {
        event_truth: run.event_truth.clone(),
        dog_truth: run.dog_truth.clone(),
        fusion_truth: run.fusion_truth.clone(),
        editing_sites: run.editing_sites.clone(),
        ase_truth: run.ase_truth.clone(),
        asj_truth: run.asj_truth.clone(),
        junction_truth: run.junction_truth.clone(),
        outlier_truth: run.outlier_truth.clone(),
    };
    write_tables(cfg, &run.variants, &truth, Some(&run.de_truth))?;
    aligner_gtf::write_junction_novelty(cfg, &run.reference.transcripts, &truth.junction_truth)
}

pub(crate) fn write_reference_files(
    cfg: &SimConfig,
    out_dir: &Path,
    reference: &ReferenceData,
) -> Result<(), SimError> {
    fs::create_dir_all(out_dir).map_err(|e| io_err(out_dir, e))?;
    write_fasta_file(out_dir.join("reference.fa"), &reference.chroms)?;
    write_gtf_file(out_dir.join("transcripts.gtf"), &reference.transcripts)?;
    aligner_gtf::write_aligner_annotation(cfg, out_dir, &reference.transcripts)
}

type TableJob<'a> = Box<dyn Fn() -> Result<(), SimError> + Send + Sync + 'a>;

fn write_tables(
    cfg: &SimConfig,
    variants: &[PhasedVariant],
    truth: &RunTruth,
    de: Option<&[DifferentialGeneTruth]>,
) -> Result<(), SimError> {
    let out_dir = &cfg.out_dir;
    fs::create_dir_all(out_dir).map_err(|e| io_err(out_dir, e))?;
    let p = |name: &str| out_dir.join(name);
    // Independent files: write them in parallel (the variant VCF alone is ~180 MB on HG002).
    let jobs: [TableJob<'_>; 10] = [
        Box::new(|| {
            let fusions = &truth.fusion_truth;
            write_vcf_file(p("truth_variants.vcf"), &cfg.sample_id, variants, fusions)
        }),
        Box::new(|| {
            let fusions = &truth.fusion_truth;
            if fusions.is_empty() {
                Ok(())
            } else {
                write_fusions(out_dir, fusions)
            }
        }),
        Box::new(|| write_editing_tsv(&p("truth_editing.tsv"), &truth.editing_sites)),
        Box::new(|| write_ase_tsv(&p("truth_ase.tsv"), &truth.ase_truth)),
        Box::new(|| write_asj_tsv(&p("truth_asj.tsv"), &truth.asj_truth)),
        Box::new(|| write_junctions_tsv(&p("truth_junctions.tsv"), &truth.junction_truth)),
        Box::new(|| write_outliers_tsv(&p("truth_outliers.tsv"), &truth.outlier_truth)),
        Box::new(|| write_events_tsv(&p("truth_events.tsv"), &truth.event_truth)),
        Box::new(|| write_dog_tsv(&p("truth_dog.tsv"), &truth.dog_truth)),
        Box::new(|| de.map_or(Ok(()), |rows| write_de_tsv(&p("truth_de.tsv"), rows))),
    ];
    jobs.par_iter().try_for_each(|job| job())
}

fn write_sidecars(
    cfg: &SimConfig,
    output_sha256: BTreeMap<String, String>,
    alignment_count: usize,
) -> Result<ProvenanceManifest, SimError> {
    let out_dir = &cfg.out_dir;
    let toml_str = cfg.to_toml_string()?;
    let manifest = ProvenanceManifest {
        tool: String::from("pulsar-sim"),
        version: String::from(env!("CARGO_PKG_VERSION")),
        seed: cfg.seed,
        sample_id: cfg.sample_id.clone(),
        read_mode: String::from(cfg.read_mode.as_str()),
        scenario: cfg.scenario.map(|s| String::from(s.as_str())),
        config_sha256: cfg.config_sha256()?,
        output_sha256,
        input_sha256: writer::input_sha256(cfg)?,
        read_count: cfg.read_count,
        alignment_count,
    };
    let prov_json = serde_json::to_string_pretty(&manifest)
        .map_err(|e| SimError::Serialization(e.to_string()))?;
    let cfg_p = out_dir.join("truth.config.toml");
    let prov_p = out_dir.join("truth.prov.json");
    fs::write(&cfg_p, &toml_str).map_err(|e| io_err(&cfg_p, e))?;
    fs::write(&prov_p, &prov_json).map_err(|e| io_err(&prov_p, e))?;
    Ok(manifest)
}

fn write_editing_tsv(path: &Path, sites: &[RnaEditingSite]) -> Result<(), SimError> {
    let mut out = String::from(
        "chrom\tpos_0b\tstrand\tenzyme\tmotif\tref_base\tedited_base\tphi_truth\tedited_reads\ttotal_reads\n",
    );
    for s in sites {
        let _ = writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{}",
            s.chrom,
            s.pos_0b,
            s.strand.as_char(),
            s.enzyme.as_str(),
            s.motif,
            char::from(s.ref_base),
            char::from(s.edited_base),
            s.phi_truth,
            s.edited_reads,
            s.total_reads
        );
    }
    fs::write(path, out).map_err(|e| io_err(path, e))
}

fn write_ase_tsv(path: &Path, rows: &[GeneAseTruth]) -> Result<(), SimError> {
    let mut out = String::from("gene_id\tchrom\tregime\tpi_truth\th1_reads\th2_reads\tis_skewed\n");
    for r in rows {
        let _ = writeln!(
            out,
            "{}\t{}\t{}\t{:.4}\t{}\t{}\t{}",
            r.gene_id,
            r.chrom,
            r.regime.as_str(),
            r.pi_truth,
            r.h1_reads,
            r.h2_reads,
            r.is_skewed
        );
    }
    fs::write(path, out).map_err(|e| io_err(path, e))
}

fn write_de_tsv(path: &Path, rows: &[DifferentialGeneTruth]) -> Result<(), SimError> {
    let mut out = String::from(
        "gene_id\tchrom\tregime\tcontrol_tpm\tcase_tpm\tlog2_fc\tnmd_survival_h1\thas_toxic_exon\tcausal_variant_pos_0b\tis_de\n",
    );
    for r in rows {
        let v_pos = r
            .causal_variant_pos_0b
            .map_or_else(|| String::from("*"), |p| p.to_string());
        let _ = writeln!(
            out,
            "{}\t{}\t{}\t{:.2}\t{:.2}\t{:.4}\t{:.4}\t{}\t{}\t{}",
            r.gene_id,
            r.chrom,
            r.regime.as_str(),
            r.control_tpm,
            r.case_tpm,
            r.log2_fc,
            r.nmd_survival_h1,
            r.has_toxic_exon,
            v_pos,
            r.is_de
        );
    }
    fs::write(path, out).map_err(|e| io_err(path, e))
}

fn write_asj_tsv(path: &Path, rows: &[AsjTruth]) -> Result<(), SimError> {
    let mut out = String::from(
        "junction_id\tgene_id\tchrom\tintron_start_0b\tintron_end_0b\tstrand\tpsi_h1\tpsi_h2\tdelta_psi\th1_reads\th2_reads\n",
    );
    for r in rows {
        let _ = writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{:.4}\t{}\t{}",
            r.junction_id,
            r.gene_id,
            r.chrom,
            r.intron_start_0b,
            r.intron_end_0b,
            r.strand.as_char(),
            r.psi_h1,
            r.psi_h2,
            r.delta_psi,
            r.h1_reads,
            r.h2_reads
        );
    }
    fs::write(path, out).map_err(|e| io_err(path, e))
}

fn write_junctions_tsv(path: &Path, rows: &[JunctionTruth]) -> Result<(), SimError> {
    let mut out = String::from(
        "junction_id\tgene_id\ttx_id\tchrom\tintron_start_0b\tintron_end_0b\tstrand\tmotif\tevent_kind\tis_annotated\tpsi_truth\tread_count\n",
    );
    for r in rows {
        let _ = writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{}",
            r.junction_id,
            r.gene_id,
            r.tx_id,
            r.chrom,
            r.intron_start_0b,
            r.intron_end_0b,
            r.strand.as_char(),
            r.motif,
            r.event_kind.as_str(),
            r.is_annotated,
            r.psi_truth,
            r.read_count
        );
    }
    fs::write(path, out).map_err(|e| io_err(path, e))
}

fn write_outliers_tsv(path: &Path, rows: &[SpliceOutlierTruth]) -> Result<(), SimError> {
    let mut out = String::from(
        "sample_id\tgene_id\tjunction_id\tchrom\tintron_start_0b\tintron_end_0b\tbaseline_psi\tsample_psi\tdelta_psi\tnmd_attenuation\tis_outlier\n",
    );
    for r in rows {
        let _ = writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{}",
            r.sample_id,
            r.gene_id,
            r.junction_id,
            r.chrom,
            r.intron_start_0b,
            r.intron_end_0b,
            r.baseline_psi,
            r.sample_psi,
            r.delta_psi,
            r.nmd_attenuation,
            r.is_outlier
        );
    }
    fs::write(path, out).map_err(|e| io_err(path, e))
}

/// Load a `LoadedTruthBundle` from a simulation directory on disk.
pub fn load_truth_bundle(truth_dir: impl AsRef<Path>) -> Result<LoadedTruthBundle, SimError> {
    let dir = truth_dir.as_ref();
    let alignments = read_sam_or_bam(truth_alignment_path(dir))?;
    let variants = parse_vcf_file(dir.join("truth_variants.vcf"))?;
    let editing_sites = read_editing_tsv(&dir.join("truth_editing.tsv"))?;
    let gene_ase_rows = read_ase_tsv(&dir.join("truth_ase.tsv"))?;
    let splice_asj_rows = read_asj_tsv(&dir.join("truth_asj.tsv"))?;
    let junction_truth = read_junctions_tsv(&dir.join("truth_junctions.tsv"))?;
    let outlier_truth = read_outliers_tsv(&dir.join("truth_outliers.tsv"))?;
    let de_truth = read_de_tsv(&dir.join("truth_de.tsv")).unwrap_or_default();
    Ok(LoadedTruthBundle {
        alignments,
        variants,
        editing_sites,
        ase_truth: gene_ase_rows,
        asj_truth: splice_asj_rows,
        junction_truth,
        outlier_truth,
        de_truth,
    })
}

fn read_editing_tsv(path: &Path) -> Result<Vec<RnaEditingSite>, SimError> {
    let raw = fs::read_to_string(path).map_err(|e| io_err(path, e))?;
    let mut out = Vec::new();
    for line in raw.lines().skip(1) {
        let c: Vec<&str> = line.split('\t').collect();
        if c.len() < 10 {
            continue;
        }
        out.push(RnaEditingSite {
            chrom: String::from(c[0]),
            pos_0b: c[1].parse().unwrap_or(0),
            strand: if c[2] == "-" {
                Strand::Minus
            } else {
                Strand::Plus
            },
            enzyme: if c[3] == "APOBEC" {
                EditingEnzyme::Apobec
            } else {
                EditingEnzyme::Adar
            },
            motif: String::from(c[4]),
            ref_base: c[5].as_bytes().first().copied().unwrap_or(b'A'),
            edited_base: c[6].as_bytes().first().copied().unwrap_or(b'G'),
            phi_truth: c[7].parse().unwrap_or(0.0),
            edited_reads: c[8].parse().unwrap_or(0),
            total_reads: c[9].parse().unwrap_or(0),
        });
    }
    Ok(out)
}

fn read_ase_tsv(path: &Path) -> Result<Vec<GeneAseTruth>, SimError> {
    let raw = fs::read_to_string(path).map_err(|e| io_err(path, e))?;
    let mut out = Vec::new();
    for line in raw.lines().skip(1) {
        let c: Vec<&str> = line.split('\t').collect();
        if c.len() >= 7 {
            out.push(GeneAseTruth {
                gene_id: String::from(c[0]),
                chrom: String::from(c[1]),
                regime: AllelicRegime::parse_str(c[2]),
                pi_truth: c[3].parse().unwrap_or(0.5),
                h1_reads: c[4].parse().unwrap_or(0),
                h2_reads: c[5].parse().unwrap_or(0),
                is_skewed: c[6] == "true",
            });
        } else if c.len() == 6 {
            out.push(GeneAseTruth {
                gene_id: String::from(c[0]),
                chrom: String::from(c[1]),
                regime: AllelicRegime::Balanced,
                pi_truth: c[2].parse().unwrap_or(0.5),
                h1_reads: c[3].parse().unwrap_or(0),
                h2_reads: c[4].parse().unwrap_or(0),
                is_skewed: c[5] == "true",
            });
        }
    }
    Ok(out)
}

fn read_de_tsv(path: &Path) -> Result<Vec<DifferentialGeneTruth>, SimError> {
    let raw = fs::read_to_string(path).map_err(|e| io_err(path, e))?;
    let mut out = Vec::new();
    for line in raw.lines().skip(1) {
        let c: Vec<&str> = line.split('\t').collect();
        if c.len() < 10 {
            continue;
        }
        out.push(DifferentialGeneTruth {
            gene_id: String::from(c[0]),
            chrom: String::from(c[1]),
            regime: AllelicRegime::parse_str(c[2]),
            control_tpm: c[3].parse().unwrap_or(150_000.0),
            case_tpm: c[4].parse().unwrap_or(150_000.0),
            log2_fc: c[5].parse().unwrap_or(0.0),
            nmd_survival_h1: c[6].parse().unwrap_or(1.0),
            has_toxic_exon: c[7] == "true",
            causal_variant_pos_0b: if c[8] == "*" { None } else { c[8].parse().ok() },
            is_de: c[9] == "true",
        });
    }
    Ok(out)
}

fn read_asj_tsv(path: &Path) -> Result<Vec<AsjTruth>, SimError> {
    let raw = fs::read_to_string(path).map_err(|e| io_err(path, e))?;
    let mut out = Vec::new();
    for line in raw.lines().skip(1) {
        let c: Vec<&str> = line.split('\t').collect();
        if c.len() < 11 {
            continue;
        }
        out.push(AsjTruth {
            junction_id: String::from(c[0]),
            gene_id: String::from(c[1]),
            chrom: String::from(c[2]),
            intron_start_0b: c[3].parse().unwrap_or(0),
            intron_end_0b: c[4].parse().unwrap_or(0),
            strand: if c[5] == "-" {
                Strand::Minus
            } else {
                Strand::Plus
            },
            psi_h1: c[6].parse().unwrap_or(0.5),
            psi_h2: c[7].parse().unwrap_or(0.5),
            delta_psi: c[8].parse().unwrap_or(0.0),
            h1_reads: c[9].parse().unwrap_or(0),
            h2_reads: c[10].parse().unwrap_or(0),
        });
    }
    Ok(out)
}

fn read_junctions_tsv(path: &Path) -> Result<Vec<JunctionTruth>, SimError> {
    let raw = fs::read_to_string(path).map_err(|e| io_err(path, e))?;
    let mut out = Vec::new();
    for line in raw.lines().skip(1) {
        let c: Vec<&str> = line.split('\t').collect();
        if c.len() < 12 {
            continue;
        }
        out.push(JunctionTruth {
            junction_id: String::from(c[0]),
            gene_id: String::from(c[1]),
            tx_id: String::from(c[2]),
            chrom: String::from(c[3]),
            intron_start_0b: c[4].parse().unwrap_or(0),
            intron_end_0b: c[5].parse().unwrap_or(0),
            strand: if c[6] == "-" {
                Strand::Minus
            } else {
                Strand::Plus
            },
            motif: String::from(c[7]),
            event_kind: SpliceEventKind::Annotated,
            is_annotated: c[9] == "true",
            psi_truth: c[10].parse().unwrap_or(0.5),
            read_count: c[11].parse().unwrap_or(0),
        });
    }
    Ok(out)
}

fn read_outliers_tsv(path: &Path) -> Result<Vec<SpliceOutlierTruth>, SimError> {
    let raw = fs::read_to_string(path).map_err(|e| io_err(path, e))?;
    let mut out = Vec::new();
    for line in raw.lines().skip(1) {
        let c: Vec<&str> = line.split('\t').collect();
        if c.len() < 11 {
            continue;
        }
        out.push(SpliceOutlierTruth {
            sample_id: String::from(c[0]),
            gene_id: String::from(c[1]),
            junction_id: String::from(c[2]),
            chrom: String::from(c[3]),
            intron_start_0b: c[4].parse().unwrap_or(0),
            intron_end_0b: c[5].parse().unwrap_or(0),
            baseline_psi: c[6].parse().unwrap_or(0.5),
            sample_psi: c[7].parse().unwrap_or(0.5),
            delta_psi: c[8].parse().unwrap_or(0.0),
            nmd_attenuation: c[9].parse().unwrap_or(1.0),
            is_outlier: c[10] == "true",
        });
    }
    Ok(out)
}

/// Write the `H4` realism JSON and Markdown report files.
pub fn write_realism_outputs(
    report: &RealismReport,
    json_path: impl AsRef<Path>,
    md_path: impl AsRef<Path>,
    git_sha: &str,
) -> Result<(), SimError> {
    if let Some(parent) = json_path.as_ref().parent() {
        fs::create_dir_all(parent).map_err(|e| io_err(parent, e))?;
    }
    if let Some(parent) = md_path.as_ref().parent() {
        fs::create_dir_all(parent).map_err(|e| io_err(parent, e))?;
    }
    let json_str =
        serde_json::to_string_pretty(report).map_err(|e| SimError::Serialization(e.to_string()))?;
    fs::write(json_path.as_ref(), json_str).map_err(|e| io_err(json_path, e))?;
    let md_str = render_realism_markdown(report, git_sha);
    fs::write(md_path.as_ref(), md_str).map_err(|e| io_err(md_path, e))
}

fn render_realism_markdown(report: &RealismReport, git_sha: &str) -> String {
    let mut out = String::new();
    let verdict = if report.all_passed { "PASS" } else { "FAIL" };
    let _ = writeln!(
        out,
        "# `pulsar-sim` Realism Report (`H4`, mode `{}`)\n\n- **Gate Verdict:** `{verdict}`\n- **Real:** `{}`\n- **Simulated:** `{}`\n- **Git SHA:** `{git_sha}`\n",
        report.mode.as_str(),
        report.real_source,
        report.sim_source
    );
    out.push_str("| Metric | N real | N sim | Real median | Sim median | `D_KS` | `W_1 / IQR` | Gate |\n|---|---:|---:|---:|---:|---:|---:|---|\n");
    for r in &report.continuous {
        let g = if r.passed { "PASS" } else { "FAIL" };
        let _ = writeln!(
            out,
            "| `{}` | {} | {} | {:.4} | {:.4} | {:.4} | {:.4} | `{g}` |",
            r.id, r.n_real, r.n_sim, r.ref_median, r.sim_median, r.d_ks, r.w1_iqr
        );
    }
    out.push_str("\n| Metric | Categories | Real probs | Sim probs | `JSD (bits)` | Gate |\n|---|---|---|---|---:|---|\n");
    let fmt = |v: &[f64]| {
        v.iter()
            .map(|x| format!("{x:.4}"))
            .collect::<Vec<_>>()
            .join(", ")
    };
    for d in &report.discrete {
        let g = if d.passed { "PASS" } else { "FAIL" };
        let _ = writeln!(
            out,
            "| `{}` | `{}` | {} | {} | {:.5} | `{g}` |",
            d.id,
            d.categories.join(", "),
            fmt(&d.ref_probs),
            fmt(&d.sim_probs),
            d.jsd_bits
        );
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use sim_core::simulate_run;

    #[test]
    fn roundtrip_simulation_io_and_bam() {
        let cfg = SimConfig {
            read_count: 16,
            out_dir: std::env::temp_dir().join("pulsar_sim_io_test"),
            ..SimConfig::default()
        };
        let run = simulate_run(&cfg, None, None).expect("sim");
        let prov = write_simulation_outputs(&cfg, &run).expect("write io");
        assert_eq!(prov.read_count, 16);

        let bundle = load_truth_bundle(&cfg.out_dir).expect("load truth");
        assert_eq!(bundle.alignments.len(), run.alignments.len());

        let bam_alns = read_sam_or_bam(cfg.out_dir.join("truth.bam")).expect("read bam");
        assert_eq!(bam_alns.len(), run.alignments.len());

        let _ = fs::remove_dir_all(&cfg.out_dir);
    }
}
