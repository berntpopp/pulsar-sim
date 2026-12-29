//! Streaming cohort writer (`<out>/<sample_id>/` per sample + `<out>/cohort/` truth matrices),
//! `cohort.toml` design loader, and TPM table parser (salmon `quant.sf`, RSEM, generic `id<TAB>TPM`).

use std::fmt::Write as _;
use std::fs;
use std::path::Path;

use serde::{Deserialize, Serialize};

use sim_core::{
    CohortDesign, CohortPlan, EventTruth, RunPlan, RunTally, SimConfig, SimError, TechnicalTable,
    TpmTable, residual_sd_log2,
};

use crate::genotypes::{parse_vcf_sample, truth_qtl_tsv};
use crate::truth_events::sample_events_tsv;
use crate::{SharedVcf, io_err, stream_sample_to_dir, write_reference_files};

/// Load and validate a `cohort.toml` design.
/// Not validated: callers apply CLI overrides, then call `CohortDesign::validate`.
pub fn load_cohort_design(path: impl AsRef<Path>) -> Result<CohortDesign, SimError> {
    let raw = fs::read_to_string(path.as_ref()).map_err(|e| io_err(path, e))?;
    CohortDesign::parse_toml_str(&raw)
}

/// Load `technical_tsv` into `design.technical`; with `rrna_fraction`, also the `rRNA` /
/// `rRNA_pseudogene` gene ids (GTF `gene_type`) of `gtf`.
pub fn load_cohort_technical(
    design: &mut CohortDesign,
    gtf: Option<&Path>,
) -> Result<(), SimError> {
    let Some(p) = &design.technical_tsv else {
        return Ok(());
    };
    let mut table = TechnicalTable::parse(&fs::read_to_string(p).map_err(|e| io_err(p, e))?)?;
    if let (true, Some(g)) = (table.needs_rrna_genes(), gtf) {
        crate::parsers::for_each_chunk(g, |block| {
            for line in block.lines() {
                let attrs = line.split('\t').nth(8).unwrap_or_default();
                if attrs.contains("gene_type \"rRNA\"")
                    || attrs.contains("gene_type \"rRNA_pseudogene\"")
                {
                    let id = attrs
                        .split("gene_id \"")
                        .nth(1)
                        .and_then(|r| r.split('"').next());
                    table.rrna_genes.extend(id.map(String::from));
                }
            }
            Ok(())
        })?;
    }
    design.technical = table;
    Ok(())
}

/// Parse an abundance table: first column = gene/transcript id, `TPM` column by header name
/// (case-insensitive), or the second column of a header-less two-column file.
pub fn parse_tpm_table(path: impl AsRef<Path>) -> Result<TpmTable, SimError> {
    let p = path.as_ref();
    let raw = fs::read_to_string(p).map_err(|e| io_err(p, e))?;
    let mut lines = raw
        .lines()
        .filter(|l| !l.trim().is_empty() && !l.starts_with('#'));
    let bad = |m: String| SimError::InvalidInput(format!("{}: {m}", p.display()));
    let first = lines
        .next()
        .ok_or_else(|| bad(String::from("empty TPM table")))?;
    let head: Vec<&str> = first.split_whitespace().collect();
    let tpm_col = head.iter().position(|c| c.eq_ignore_ascii_case("tpm"));
    let mut table = TpmTable::new();
    let mut add = |line: &str, col: usize| -> Result<(), SimError> {
        let cols: Vec<&str> = line.split_whitespace().collect();
        let (Some(id), Some(v)) = (cols.first(), cols.get(col)) else {
            return Err(bad(format!("short line '{line}'")));
        };
        let tpm: f64 = v.parse().map_err(|_| bad(format!("bad TPM '{v}'")))?;
        if !tpm.is_finite() || tpm < 0.0 {
            return Err(bad(format!("TPM must be finite and >= 0, got {v}")));
        }
        table.insert(String::from(*id), tpm);
        Ok(())
    };
    let col = match tpm_col {
        Some(c) => c,
        None if head.len() == 2 && head[1].parse::<f64>().is_ok() => {
            add(first, 1)?;
            1
        }
        None => return Err(bad(String::from("no TPM column in header"))),
    };
    for line in lines {
        add(line, col)?;
    }
    Ok(table)
}

/// Realised per-sample tallies collected while streaming.
struct Realised {
    /// `counts[gene][sample]` molecules.
    counts: Vec<Vec<usize>>,
    /// `junctions[splicing_outlier][sample]` spliced alignment records.
    junctions: Vec<Vec<usize>>,
    molecules: Vec<usize>,
}

/// Which part of a cohort run this process does: everything, the samples `i % n == k` (no cohort
/// tables; each sample leaves a `cohort_tally.json` sidecar), or the cohort tables from those sidecars.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CohortPart {
    /// Simulate every sample and write the cohort tables.
    All,
    /// Simulate samples `i % n == k` (0-based `k < n`) only.
    Shard {
        /// Shard index.
        k: usize,
        /// Shard count.
        n: usize,
    },
    /// Simulate nothing; write the cohort tables from every sample's sidecar.
    Merge,
}

/// One sample's share of the cohort tables (`<out>/<sample_id>/cohort_tally.json`).
#[derive(Serialize, Deserialize)]
struct SampleTally {
    /// Plan fingerprint checked on merge (stale sidecar of another design / seed / config).
    sample_id: String,
    seed: u64,
    config_sha256: String,
    read_count: usize,
    molecules: usize,
    /// In `cohort.genes` order.
    gene_counts: Vec<usize>,
    /// In `cohort.splicing_outliers` order.
    junction_reads: Vec<usize>,
    private_rows: Vec<(String, EventTruth)>,
}

const TALLY: &str = "cohort_tally.json";

/// Simulate every cohort sample to `<out>/<sample_id>/` (one at a time, bounded memory) and
/// write the cohort truth tables to `<out>/cohort/` from the streamed tallies.
pub fn simulate_cohort_to_dir(
    cfg: &SimConfig,
    plan: &mut RunPlan,
    cohort: &CohortPlan,
) -> Result<(), SimError> {
    simulate_cohort_part(cfg, plan, cohort, CohortPart::All)
}

/// [`simulate_cohort_to_dir`] split across processes; shards then `Merge` give the same bytes.
pub fn simulate_cohort_part(
    cfg: &SimConfig,
    plan: &mut RunPlan,
    cohort: &CohortPlan,
    part: CohortPart,
) -> Result<(), SimError> {
    let root = cfg.out_dir.join("cohort");
    match part {
        CohortPart::Shard { k, n } if k >= n => {
            return Err(SimError::InvalidInput(format!(
                "shard {k}/{n}: need 0 <= K < N"
            )));
        }
        CohortPart::Shard { .. } => {}
        CohortPart::All | CohortPart::Merge => {
            fs::create_dir_all(&root).map_err(|e| io_err(&root, e))?;
            write_reference_files(cfg, &root, &plan.reference)?;
        }
    }
    let mut tallies = Vec::with_capacity(cohort.samples.len());
    let mut shared_vcf: Option<SharedVcf> = None;
    for i in 0..cohort.samples.len() {
        let s_cfg = cohort.sample_config(cfg, i);
        let path = s_cfg.out_dir.join(TALLY);
        match part {
            CohortPart::Merge => tallies.push(read_tally(&path, cohort, &s_cfg)?),
            CohortPart::Shard { k, n } if i % n != k => {}
            _ => {
                // A job killed mid-sample must not leave a previous run's sidecar for merge.
                let _ = fs::remove_file(&path);
                let t = simulate_sample(cfg, plan, cohort, i, &mut shared_vcf)?;
                let json = serde_json::to_string(&t)
                    .map_err(|e| SimError::Serialization(e.to_string()))?;
                write(&path, &json)?;
                tallies.push(t);
            }
        }
    }
    if let CohortPart::Shard { .. } = part {
        return Ok(());
    }
    write_cohort_tables(&root, cohort, &tallies)
}

fn read_tally(
    path: &Path,
    cohort: &CohortPlan,
    s_cfg: &SimConfig,
) -> Result<SampleTally, SimError> {
    let raw = fs::read_to_string(path).map_err(|e| io_err(path, e))?;
    let t: SampleTally = serde_json::from_str(&raw)
        .map_err(|e| SimError::Serialization(format!("{}: {e}", path.display())))?;
    if t.sample_id != s_cfg.sample_id
        || t.seed != s_cfg.seed
        || t.config_sha256 != s_cfg.config_sha256()?
        || t.read_count != s_cfg.read_count
        || t.gene_counts.len() != cohort.genes.len()
        || t.junction_reads.len() != cohort.splicing_outliers.len()
    {
        return Err(SimError::InvalidInput(format!(
            "{}: tally does not match this cohort plan (different design/seed/reference?)",
            path.display()
        )));
    }
    Ok(t)
}

fn write_cohort_tables(
    root: &Path,
    cohort: &CohortPlan,
    tallies: &[SampleTally],
) -> Result<(), SimError> {
    let n = tallies.len();
    let mut real = Realised {
        counts: vec![vec![0; n]; cohort.genes.len()],
        junctions: vec![vec![0; n]; cohort.splicing_outliers.len()],
        molecules: vec![0; n],
    };
    let mut private_rows = Vec::new();
    for (i, t) in tallies.iter().enumerate() {
        private_rows.extend(t.private_rows.iter().cloned());
        for (g, &c) in t.gene_counts.iter().enumerate() {
            real.counts[g][i] = c;
        }
        for (k, &c) in t.junction_reads.iter().enumerate() {
            real.junctions[k][i] = c;
        }
        real.molecules[i] = t.molecules;
    }
    write(
        &root.join("truth_sample_events.tsv"),
        &sample_events_tsv(&private_rows),
    )?;
    write(
        &root.join("truth_event_expression.tsv"),
        &event_expression_tsv(cohort, &real, &private_rows),
    )?;
    write_expression_tables(root, cohort, &real)?;
    write(
        &root.join("truth_splicing_outliers.tsv"),
        &splicing_outliers_tsv(cohort, &real),
    )
}

/// Counts-only cohort (no reads): `K_gi ~ Poisson(lambda_gi)` (the streaming engine's multinomial
/// molecule draw, up to the fixed total), expression truth tables only. Private events are not applied.
pub fn simulate_cohort_counts_only(cfg: &SimConfig, cohort: &CohortPlan) -> Result<(), SimError> {
    let root = cfg.out_dir.join("cohort");
    fs::create_dir_all(&root).map_err(|e| io_err(&root, e))?;
    let n = cohort.samples.len();
    let mut real = Realised {
        counts: vec![vec![0; n]; cohort.genes.len()],
        junctions: Vec::new(),
        molecules: vec![0; n],
    };
    for i in 0..n {
        for (g, k) in cohort.poisson_counts(cfg, i).into_iter().enumerate() {
            real.counts[g][i] = k;
            real.molecules[i] += k;
        }
    }
    write_expression_tables(&root, cohort, &real)
}

fn write_expression_tables(
    root: &Path,
    cohort: &CohortPlan,
    real: &Realised,
) -> Result<(), SimError> {
    write(&root.join("design.toml"), &cohort.design.to_toml_string()?)?;
    write(&root.join("samples.tsv"), &samples_tsv(cohort, real))?;
    write(&root.join("truth_counts.tsv"), &counts_tsv(cohort, real))?;
    write(&root.join("truth_de.tsv"), &de_tsv(cohort))?;
    if let Some(g) = &cohort.genotypes {
        write(&root.join("truth_qtl.tsv"), &truth_qtl_tsv(cohort, g))?;
    }
    write(
        &root.join("truth_expression_outliers.tsv"),
        &expression_outliers_tsv(cohort, real),
    )
}

/// Stream sample `i`: the shared plan, or (with `[[sample_event]]`s or genotypes) a fork carrying
/// them. Returns the sample's cohort-table tally (with its private event truth rows).
fn simulate_sample(
    cfg: &SimConfig,
    plan: &mut RunPlan,
    cohort: &CohortPlan,
    i: usize,
    shared_vcf: &mut Option<SharedVcf>,
) -> Result<SampleTally, SimError> {
    let s_cfg = cohort.sample_config(cfg, i);
    let expr = cohort.sample_expression(i);
    let specs = cohort.design.private_events(&s_cfg.sample_id);
    let (vcf, panel) = (
        &cohort.design.genotype_vcf,
        cohort.design.genotype_samples.get(i),
    );
    let genotype = match (vcf, panel) {
        (Some(v), Some(p)) => Some(parse_vcf_sample(v, p)?),
        _ => None,
    };
    if specs.is_empty() && genotype.is_none() {
        plan.set_expression(&s_cfg, &expr);
        let (_, tally, _, vcf_off) =
            stream_sample_to_dir(&s_cfg, plan, false, None, shared_vcf.as_ref())?;
        if shared_vcf.is_none() {
            *shared_vcf = Some(SharedVcf {
                path: s_cfg.out_dir.join("truth_variants.vcf"),
                body_offset: vcf_off,
                has_fusions: !plan.events.fusions.is_empty(),
            });
        }
        return sample_tally(cohort, &s_cfg, &tally, Vec::new());
    }
    let mut all = specs.clone();
    all.extend(cohort.qtl_events(i, &plan.reference));
    let mut fork = plan.fork_with_events(&s_cfg, &all, genotype)?;
    cohort.apply_eqtl_ase(i, &mut fork.ase_truth);
    fork.set_expression(&s_cfg, &expr);
    let run = stream_sample_to_dir(&s_cfg, &fork, false, None, None);
    plan.rejoin(fork);
    let (_, tally, truth, _) = run?;
    let rows = truth
        .into_iter()
        .filter(|r| specs.iter().any(|s| s.id == r.event_id))
        .map(|r| (s_cfg.sample_id.clone(), r))
        .collect();
    sample_tally(cohort, &s_cfg, &tally, rows)
}

fn sample_tally(
    cohort: &CohortPlan,
    s_cfg: &SimConfig,
    tally: &RunTally,
    private_rows: Vec<(String, EventTruth)>,
) -> Result<SampleTally, SimError> {
    Ok(SampleTally {
        sample_id: s_cfg.sample_id.clone(),
        seed: s_cfg.seed,
        config_sha256: s_cfg.config_sha256()?,
        read_count: s_cfg.read_count,
        molecules: tally.molecules,
        gene_counts: cohort
            .genes
            .iter()
            .map(|g| tally.gene_molecules(&g.gene_id))
            .collect(),
        junction_reads: cohort
            .splicing_outliers
            .iter()
            .map(|o| tally.junction_reads(&o.chrom, o.intron_start_0b, o.intron_end_0b))
            .collect(),
        private_rows,
    })
}

fn write(path: &Path, body: &str) -> Result<(), SimError> {
    fs::write(path, body).map_err(|e| io_err(path, e))
}

fn samples_tsv(cohort: &CohortPlan, real: &Realised) -> String {
    let q = cohort.design.latent_factors;
    let mut out = String::from("sample_id\tgroup\tbatch\tsex\tlibrary_size\trealised_molecules");
    for k in 1..=q {
        let _ = write!(out, "\tlatent_{k}");
    }
    let panel = &cohort.design.genotype_samples;
    if !panel.is_empty() {
        out.push_str("\tgenotype_sample");
    }
    let tech = !cohort.design.technical.rows.is_empty();
    if tech {
        out.push_str(
            "\ttechnical_row\tpre_mrna_fraction\tdegradation_per_kb\tmt_share\trrna_share",
        );
    }
    out.push('\n');
    for (i, (s, m)) in cohort.samples.iter().zip(&real.molecules).enumerate() {
        let grp = if s.is_case { "case" } else { "control" };
        let sex = if s.is_female { "F" } else { "M" };
        let _ = write!(
            out,
            "{}\t{grp}\t{}\t{sex}\t{:.2}\t{m}",
            s.sample_id, s.batch, s.library_size
        );
        for h in &s.latent {
            let _ = write!(out, "\t{h:.6}");
        }
        if let Some(p) = panel.get(i) {
            let _ = write!(out, "\t{p}");
        }
        if let (true, Some(t)) = (tech, s.technical) {
            let v = |k: usize| t.values[k].map_or_else(|| String::from("."), |x| format!("{x:.6}"));
            let (mt, rrna) = cohort.expected_composition(i);
            let _ = write!(out, "\t{}\t{}\t{}\t{mt:.6}\t{rrna:.6}", t.row, v(0), v(1));
        }
        out.push('\n');
    }
    out
}

fn counts_tsv(cohort: &CohortPlan, real: &Realised) -> String {
    let mut out = String::from("gene_id");
    for s in &cohort.samples {
        out.push('\t');
        out.push_str(&s.sample_id);
    }
    out.push('\n');
    for (g, row) in cohort.genes.iter().zip(&real.counts) {
        out.push_str(&g.gene_id);
        for c in row {
            let _ = write!(out, "\t{c}");
        }
        out.push('\n');
    }
    out
}

fn de_tsv(cohort: &CohortPlan) -> String {
    let mut out = String::from("gene_id\tbaseline_tpm\tbase_mean\tdispersion\tlog2_fc\tis_de\n");
    for g in &cohort.genes {
        let _ = writeln!(
            out,
            "{}\t{:.4}\t{:.4}\t{:.6}\t{:.6}\t{}",
            g.gene_id,
            g.baseline_tpm,
            cohort.design.depth * g.q,
            g.dispersion,
            g.log2_fc,
            g.log2_fc.abs() > 0.0
        );
    }
    out
}

fn median(mut v: Vec<f64>) -> f64 {
    if v.is_empty() {
        return 0.0;
    }
    v.sort_by(f64::total_cmp);
    let mid = v.len().div_euclid(2);
    if v.len() % 2 == 1 {
        v[mid]
    } else {
        f64::midpoint(v[mid - 1], v[mid])
    }
}

fn usize_f(n: usize) -> f64 {
    sim_core::math::usize_to_f64(n)
}

fn median_of_others(row: &[usize], skip: usize) -> f64 {
    median(
        row.iter()
            .enumerate()
            .filter(|(i, _)| *i != skip)
            .map(|(_, &c)| usize_f(c))
            .collect(),
    )
}

fn expression_outliers_tsv(cohort: &CohortPlan, real: &Realised) -> String {
    let mut out = String::from(
        "sample_id\tgene_id\tdirection\tlog2_fc\tz_resid\tsd_resid_log2\texpected_mean\texpected_before\texpected_after\trealised_count\tcohort_median_count\ttracer\n",
    );
    for o in &cohort.expression_outliers {
        let row = &real.counts[o.gene_idx];
        let _ = writeln!(
            out,
            "{}\t{}\t{}\t{:.4}\t{:.4}\t{:.6}\t{:.4}\t{:.4}\t{:.4}\t{}\t{:.1}\t{}",
            cohort.samples[o.sample_idx].sample_id,
            cohort.genes[o.gene_idx].gene_id,
            if o.log2_fc > 0.0 { "up" } else { "down" },
            o.log2_fc,
            o.z_resid,
            o.sd_resid_log2,
            o.mu,
            o.lambda_before,
            o.lambda_after,
            row[o.sample_idx],
            median_of_others(row, o.sample_idx),
            o.tracer
        );
    }
    out
}

/// Gene-level expression change of each private event (NMD, monoallelic, ...), realised in the reads:
/// `log2_fc_realised = log2((K + 1) / (lambda + 1))` against the sample's own planned `lambda`.
fn event_expression_tsv(
    cohort: &CohortPlan,
    real: &Realised,
    rows: &[(String, EventTruth)],
) -> String {
    let mut out = String::from(
        "sample_id\tgene_id\tevent_id\tkind\texpected_mean\texpected_before\trealised_count\tlog2_fc_realised\tz_resid_realised\tcohort_median_count\n",
    );
    for (sample, r) in rows {
        let Some(i) = cohort.samples.iter().position(|s| &s.sample_id == sample) else {
            continue;
        };
        let Some(g) = cohort.genes.iter().position(|g| g.gene_id == r.gene_id) else {
            continue;
        };
        let gene = &cohort.genes[g];
        let (mu, lam, k) = (
            gene.mean_for(&cohort.samples[i]),
            cohort.lambda[i][g],
            real.counts[g][i],
        );
        let lfc = (usize_f(k) + 1.0).log2() - (lam + 1.0).log2();
        let _ = writeln!(
            out,
            "{sample}\t{}\t{}\t{}\t{mu:.4}\t{lam:.4}\t{k}\t{lfc:.4}\t{:.4}\t{:.1}",
            r.gene_id,
            r.event_id,
            r.kind.as_str(),
            lfc / residual_sd_log2(mu, gene.dispersion).max(1e-12),
            median_of_others(&real.counts[g], i)
        );
    }
    out
}

fn splicing_outliers_tsv(cohort: &CohortPlan, real: &Realised) -> String {
    let mut out = String::from(
        "sample_id\tgene_id\tjunction_id\tchrom\tintron_start_0b\tintron_end_0b\tstrand\tbaseline_psi\ttarget_psi\tdelta_psi\tdirection\trealised_junction_reads\trealised_gene_molecules\tcohort_median_junction_fraction\n",
    );
    let gene_idx: std::collections::HashMap<&str, usize> = cohort
        .genes
        .iter()
        .enumerate()
        .map(|(i, g)| (g.gene_id.as_str(), i))
        .collect();
    for (k, o) in cohort.splicing_outliers.iter().enumerate() {
        let genes = gene_idx.get(o.gene_id.as_str()).map(|&g| &real.counts[g]);
        let gene_count = |i: usize| genes.map_or(0, |r| r[i]);
        let frac = |i: usize| usize_f(real.junctions[k][i]) / usize_f(gene_count(i).max(1));
        let others: Vec<f64> = (0..cohort.samples.len())
            .filter(|&i| i != o.sample_idx)
            .map(frac)
            .collect();
        let delta = o.target_psi - o.baseline_psi;
        let _ = writeln!(
            out,
            "{}\t{}\t{}:{}-{}:{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{:.4}\t{}\t{}\t{}\t{:.6}",
            cohort.samples[o.sample_idx].sample_id,
            o.gene_id,
            o.chrom,
            o.intron_start_0b,
            o.intron_end_0b,
            o.strand.as_char(),
            o.chrom,
            o.intron_start_0b,
            o.intron_end_0b,
            o.strand.as_char(),
            o.baseline_psi,
            o.target_psi,
            delta,
            if delta > 0.0 { "up" } else { "down" },
            real.junctions[k][o.sample_idx],
            gene_count(o.sample_idx),
            median(others)
        );
    }
    out
}

#[cfg(test)]
#[path = "cohort_io_tests.rs"]
mod tests;
