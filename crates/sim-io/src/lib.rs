//! `sim-io` — Filesystem I/O for FASTA, GTF, VCF, FASTQ/FASTQ.gz, SAM/BAM, truth TSVs, and provenance sidecars.

pub mod parsers;
pub mod sam_bam;

use std::fmt::Write as _;
use std::fs;
use std::path::Path;

use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use sim_core::{
    AllelicRegime, AsjTruth, CohortRunOutput, DifferentialGeneTruth, EditingEnzyme,
    EmpiricalProfile, GeneAseTruth, JunctionTruth, PhasedVariant, RealismReport, RnaEditingSite,
    SimConfig, SimError, SimRunOutput, SpliceEventKind, SpliceOutlierTruth, Strand, TruthAlignment,
    TruthReadRow, hex_encode,
};

pub use parsers::{
    load_external_reference, parse_fasta_file, parse_fasta_str, parse_gtf_file, parse_gtf_str,
    parse_vcf_file, parse_vcf_str, write_fasta_file, write_fastq_file, write_gtf_file,
    write_vcf_file,
};
pub use sam_bam::{
    parse_sam_str, read_sam_or_bam, render_sam_string, write_bam_file, write_sam_file,
};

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
    /// Hex-encoded SHA-256 digest of `truth.sam`.
    pub truth_sam_sha256: String,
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

/// Write all simulation outputs (`R1.fq`, `R2.fq`, `truth.sam`, `truth.bam`, truth TSVs/VCF, and sidecars).
pub fn write_simulation_outputs(
    cfg: &SimConfig,
    run: &SimRunOutput,
) -> Result<ProvenanceManifest, SimError> {
    let out_dir = &cfg.out_dir;
    fs::create_dir_all(out_dir).map_err(|e| io_err(out_dir, e))?;

    write_fasta_file(out_dir.join("reference.fa"), &run.reference.chroms)?;
    write_gtf_file(out_dir.join("transcripts.gtf"), &run.reference.transcripts)?;
    write_fastq_file(out_dir.join("R1.fq"), &run.r1_fastq)?;
    if !run.r2_fastq.is_empty() {
        write_fastq_file(out_dir.join("R2.fq"), &run.r2_fastq)?;
    }

    let sam_text = render_sam_string(
        &cfg.sample_id,
        cfg.read_mode,
        &run.reference.chroms,
        &run.alignments,
    );
    let sam_path = out_dir.join("truth.sam");
    fs::write(&sam_path, &sam_text).map_err(|e| io_err(&sam_path, e))?;
    write_bam_file(
        out_dir.join("truth.bam"),
        &cfg.sample_id,
        cfg.read_mode,
        &run.reference.chroms,
        &run.alignments,
    )?;

    write_vcf_file(
        out_dir.join("truth_variants.vcf"),
        &cfg.sample_id,
        &run.variants,
    )?;
    write_truth_reads_tsv(&out_dir.join("truth_reads.tsv"), &run.truth_reads)?;
    write_editing_tsv(&out_dir.join("truth_editing.tsv"), &run.editing_sites)?;
    write_ase_tsv(&out_dir.join("truth_ase.tsv"), &run.ase_truth)?;
    write_asj_tsv(&out_dir.join("truth_asj.tsv"), &run.asj_truth)?;
    write_junctions_tsv(&out_dir.join("truth_junctions.tsv"), &run.junction_truth)?;
    write_outliers_tsv(&out_dir.join("truth_outliers.tsv"), &run.outlier_truth)?;
    write_de_tsv(&out_dir.join("truth_de.tsv"), &run.de_truth)?;

    write_sidecars(cfg, out_dir, &sam_text, run.alignments.len())
}

/// Write a complete Case-vs-Control cohort (`CTRL_*`, `CASE_*`, `truth_de.tsv`, `cohort_counts.tsv`).
pub fn write_cohort_outputs(
    out_dir: impl AsRef<Path>,
    cohort: &CohortRunOutput,
) -> Result<(), SimError> {
    let root = out_dir.as_ref();
    fs::create_dir_all(root).map_err(|e| io_err(root, e))?;
    write_de_tsv(&root.join("truth_de.tsv"), &cohort.de_truth)?;

    let mut counts_tsv =
        String::from("sample_id\tgroup\tgene_id\ttotal_reads\th1_reads\th2_reads\n");
    for sample in cohort.controls.iter().chain(cohort.cases.iter()) {
        let mut s_cfg = sample.sample_cfg.clone();
        s_cfg.out_dir = root.join(&sample.sample_id);
        write_simulation_outputs(&s_cfg, &sample.output)?;
        let grp = if sample.is_case { "CASE" } else { "CTRL" };
        for g in &sample.output.ase_truth {
            let _ = writeln!(
                counts_tsv,
                "{}\t{}\t{}\t{}\t{}\t{}",
                sample.sample_id,
                grp,
                g.gene_id,
                g.h1_reads + g.h2_reads,
                g.h1_reads,
                g.h2_reads
            );
        }
    }
    let c_path = root.join("cohort_counts.tsv");
    fs::write(&c_path, counts_tsv).map_err(|e| io_err(&c_path, e))
}

fn write_sidecars(
    cfg: &SimConfig,
    out_dir: &Path,
    sam_text: &str,
    alignment_count: usize,
) -> Result<ProvenanceManifest, SimError> {
    let toml_str = cfg.to_toml_string()?;
    let config_sha256 = cfg.config_sha256()?;
    let sam_sha256 = hex_encode(&Sha256::digest(sam_text.as_bytes()));
    let manifest = ProvenanceManifest {
        tool: String::from("pulsar-sim"),
        version: String::from("0.1.0"),
        seed: cfg.seed,
        sample_id: cfg.sample_id.clone(),
        read_mode: String::from(cfg.read_mode.as_str()),
        scenario: cfg.scenario.map(|s| String::from(s.as_str())),
        config_sha256,
        truth_sam_sha256: sam_sha256,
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

fn write_truth_reads_tsv(path: &Path, rows: &[TruthReadRow]) -> Result<(), SimError> {
    let mut out = String::from(
        "qname\tsample_id\tgene_id\ttx_id\tchrom\tstrand\thaplotype\tphase_set\tr1_pos_0b\tr1_cigar\tr1_nm\tr2_pos_0b\tr2_cigar\tr2_nm\tevent_kind\tedited_loci_count\ttrunc_permille\n",
    );
    for r in rows {
        let r2_pos = r
            .r2_pos_0b
            .map_or_else(|| String::from("*"), |p| p.to_string());
        let _ = writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            r.qname,
            r.sample_id,
            r.gene_id,
            r.tx_id,
            r.chrom,
            r.strand.as_char(),
            r.haplotype,
            r.phase_set,
            r.r1_pos_0b,
            r.r1_cigar,
            r.r1_nm,
            r2_pos,
            r.r2_cigar,
            r.r2_nm,
            r.event_kind.as_str(),
            r.edited_loci_count,
            r.trunc_permille
        );
    }
    fs::write(path, out).map_err(|e| io_err(path, e))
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
    let alignments = read_sam_or_bam(dir.join("truth.sam"))?;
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

/// Write the Slice 7 realism JSON and Markdown report files.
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
        "# `pulsar-sim` Realism Evaluation Report (`H4`)\n\n- **Gate Verdict:** `{verdict}`\n- **Seed:** `{}`\n- **Git SHA:** `{git_sha}`\n- **Command:** `cargo run --release -- realism --out-json results/raw/SIM_realism.json --out-md results/realism.md`\n",
        report.seed
    );
    out.push_str("## 1. Continuous Distributions (`D_KS <= 0.10`, `W_1 / IQR <= 0.10`)\n\n");
    out.push_str("| Metric | Reference Dataset | N | Sim Median | Ref Median | `D_KS` | `W_1 / IQR` | Gate |\n|---|---|---:|---:|---:|---:|---:|---|\n");
    for r in &report.continuous {
        let g = if r.passed { "PASS" } else { "FAIL" };
        let _ = writeln!(
            out,
            "| `{}` | {} | {} | {:.3} | {:.3} | {:.4} | {:.4} | `{g}` |",
            r.id, r.reference_dataset, r.n_sim, r.sim_median, r.ref_median, r.d_ks, r.w1_iqr
        );
    }
    out.push_str("\n## 2. Discrete Distributions (`JSD <= 0.02 bits`)\n\n");
    out.push_str("| Metric | Reference Dataset | Categories | `JSD (bits)` | Gate |\n|---|---|---|---:|---|\n");
    for d in &report.discrete {
        let g = if d.passed { "PASS" } else { "FAIL" };
        let _ = writeln!(
            out,
            "| `{}` | {} | `{}` | {:.5} | `{g}` |",
            d.id,
            d.reference_dataset,
            d.categories.join(", "),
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
