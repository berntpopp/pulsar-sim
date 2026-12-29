//! Cohort count model: per-sample expected molecules `lambda_gi` realised by the read sampler.
//!
//! `log mu_gi = log s_i + log q_g + x_i beta_g + gamma_{g,batch(i)} + delta_g female_i + c_g W_g . h_i`
//! (`DESeq2` / `ComBat-seq` / RUV-style generative model, papers only). `lambda_gi ~ mu_gi Gamma(1/alpha_g,
//! alpha_g)` with `alpha_g = (a0 + a1 / mu_g^p) exp(N(0, sd^2) + hv_shift Bernoulli(hv_frac))`; the
//! multinomial molecule draw of the streaming engine then supplies the Poisson layer, so realised counts
//! are `NB(mu_gi, alpha_g)`. Latent loadings `W_gk ~ N(0, (latent_sd decay^(k-1))^2)`, gene
//! sensitivity `c_g ~ LogNormal(0, latent_gene_sdlog^2)` (confounders hit some genes much harder).
//! Defaults are fitted to `GTEx` v8 EBV-transformed lymphocytes (`scripts/fit_expression.py`,
//! `results/H12_expression_model.md`). `residuals = "t5"` (stress test only) swaps the Gamma for a
//! Student-t5 log-scale residual of equal variance, redrawn (not clipped) outside `|t| <= 8`.

use std::collections::{BTreeMap, HashMap};

use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use serde::{Deserialize, Serialize};

use crate::cohort_outliers::{
    SplicingOutlier, inject_expression_outliers, inject_tracers, plan_splicing_outliers,
};
use crate::cohort_qtl::CohortGenotypes;
use crate::cohort_technical::{
    Composition, Technical, TechnicalTable, classify_genes, draw_technical,
    rescale_to_library_size, set_composition,
};
use crate::config::{SimConfig, SimError, derive_rng_seed};
use crate::events::{EventSpec, validate_specs};
use crate::expression::{
    ExprUnits, ExpressionPlan, TpmTable, baseline_expression, gene_mean_effective_length,
    sample_de_log2_fc,
};
use crate::genome::ReferenceData;
use crate::math::{
    f64_to_usize, sample_gamma, sample_normal, sample_poisson, sample_std_normal, usize_to_f64,
};

pub use crate::cohort_fit::{FIT, FittedParams};
pub use crate::cohort_outliers::ExpressionOutlier;

/// Residual (biological noise) model around `mu_gi`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Residuals {
    /// Gamma (-> Negative Binomial after Poisson sampling).
    #[default]
    Nb,
    /// Stress test: Student-t (5 df) on the log scale, truncated to `|t| <= 8` by redrawing,
    /// variance-matched to `alpha`.
    T5,
}

/// `cohort.toml` design: sizes, count model, and outlier injection parameters.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields, default)]
pub struct CohortDesign {
    /// Total samples.
    pub samples: usize,
    /// Case samples (`x_i = 1`), listed after the controls.
    pub cases: usize,
    /// Mean library size in molecules (`s_i ~ LogNormal(ln depth, depth_sdlog)`).
    pub depth: f64,
    /// Log-scale SD of library size.
    pub depth_sdlog: f64,
    /// Rescale each sample's expected molecules to its drawn library size (effects move composition only).
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub exact_library_size: bool,
    /// Number of batches (assigned round-robin; `1` = no batch effect).
    pub batches: usize,
    /// SD of per-gene batch shifts `gamma_{g,b}` (natural log).
    pub batch_sd: f64,
    /// Number of latent confounders `q` (`h_i ~ N(0, I_q)`).
    pub latent_factors: usize,
    /// SD of the first factor's loadings `W_g1`.
    pub latent_sd: f64,
    /// Ratio of successive factors' loading SDs (`W_gk` SD = `latent_sd * latent_decay^(k-1)`).
    pub latent_decay: f64,
    /// Log SD of the per-gene confounder sensitivity `c_g` (`0` = all genes alike).
    pub latent_gene_sdlog: f64,
    /// SD of per-gene female-vs-male shifts `delta_g` (natural log; sex drawn 50/50 per sample).
    pub sex_sd: f64,
    /// Asymptotic dispersion `a0`.
    pub dispersion_a0: f64,
    /// Extra-Poisson dispersion `a1` (`alpha = a0 + a1 / mu^dispersion_power`).
    pub dispersion_a1: f64,
    /// Exponent of the `1/mu` trend term (`1` = `DESeq2` parametric trend).
    pub dispersion_power: f64,
    /// Gene-wise log-normal scatter SD around the dispersion trend.
    pub dispersion_scatter_sd: f64,
    /// Fraction of hypervariable genes (dispersion multiplied by `exp(dispersion_hv_shift)`).
    pub dispersion_hv_frac: f64,
    /// Log-scale dispersion shift of hypervariable genes.
    pub dispersion_hv_shift: f64,
    /// Fraction of genes that are DE between cases and controls (`FC = 1.5 + Exp(1)`).
    pub de_fraction: f64,
    /// Residual model.
    pub residuals: Residuals,
    /// Expression outlier frequency per `(gene, sample)`.
    pub expression_outlier_freq: f64,
    /// Fraction of expression outliers with a modest fold change (`|log2 FC|` in `[0.5, 1)`); the
    /// rest are strong (`|log2 FC|` in `[1, log2 expression_outlier_max_fc]`), log-uniform, either sign.
    pub expression_outlier_modest_frac: f64,
    /// Largest outlier fold change (`>= 2`; down-outliers mirror it, e.g. `10` -> `0.1x`).
    pub expression_outlier_max_fc: f64,
    /// Tracer outliers at fixed residual `|z|` (power curves comparable across cohort sizes).
    pub expression_tracer_z: Vec<f64>,
    /// Tracers per `|z|` value per cohort (genes with cohort mean >= 50 molecules).
    pub expression_tracers_per_z: usize,
    /// Splicing outlier frequency per `(gene, sample)` (genes with an alternative junction).
    pub splicing_outlier_freq: f64,
    /// Minimum `|Delta Psi|`.
    pub splicing_delta_min: f64,
    /// Maximum `|Delta Psi|`.
    pub splicing_delta_max: f64,
    /// Multi-sample phased VCF: each sample gets the haplotypes of its `genotype_samples` entry.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub genotype_vcf: Option<std::path::PathBuf>,
    /// Panel sample of each cohort sample, in sample order (`CTRL_01..`, then `CASE_01..`).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub genotype_samples: Vec<String>,
    /// cis-QTL table (`kind gene_id variant_id effect tx_id`) driven by the `genotype_vcf` genotypes.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub qtl_tsv: Option<std::path::PathBuf>,
    /// Winner's-curse correction of eQTL effects (`qtl_tsv` columns `z`, `z_threshold`; Ghosh et al. 2008).
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub eqtl_winners_curse: bool,
    /// Per-sample technical covariate table (`cohort_technical`): each sample draws one row.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub technical_tsv: Option<std::path::PathBuf>,
    /// Parsed `technical_tsv` (`sim_io::load_cohort_technical`).
    #[serde(skip)]
    pub technical: TechnicalTable,
    /// Proband-private events (`[[sample_event]]`), each applied to one sample only.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub sample_event: Vec<SampleEvent>,
}

/// `[[sample_event]]`: an `[[event]]` (same fields) plus the `sample` id it applies to.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct SampleEvent {
    /// Target sample id (`CTRL_NN` / `CASE_NN`).
    pub sample: String,
    /// The private event.
    #[serde(flatten)]
    pub event: EventSpec,
}

// Manual impl: `#[serde(flatten)]` would silently drop misspelt event fields.
impl<'de> Deserialize<'de> for SampleEvent {
    fn deserialize<D: serde::Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        use serde::de::Error as _;
        let mut table = toml::Table::deserialize(d)?;
        let Some(toml::Value::String(sample)) = table.remove("sample") else {
            return Err(D::Error::custom(
                "[[sample_event]] needs sample = \"<sample_id>\"",
            ));
        };
        let event = table.try_into().map_err(D::Error::custom)?;
        Ok(Self { sample, event })
    }
}

impl Default for CohortDesign {
    fn default() -> Self {
        Self {
            samples: 10,
            cases: 0,
            depth: 1_000_000.0,
            depth_sdlog: FIT.depth_sdlog,
            exact_library_size: false,
            batches: 1,
            batch_sd: FIT.batch_sd,
            latent_factors: FIT.latent_factors,
            latent_sd: FIT.latent_sd,
            latent_decay: FIT.latent_decay,
            latent_gene_sdlog: FIT.latent_gene_sdlog,
            sex_sd: FIT.sex_sd,
            dispersion_a0: FIT.dispersion_a0,
            dispersion_a1: FIT.dispersion_a1,
            dispersion_power: FIT.dispersion_power,
            dispersion_scatter_sd: FIT.dispersion_scatter_sd,
            dispersion_hv_frac: FIT.dispersion_hv_frac,
            dispersion_hv_shift: FIT.dispersion_hv_shift,
            de_fraction: 0.05,
            residuals: Residuals::Nb,
            expression_outlier_freq: 1e-3,
            expression_outlier_modest_frac: 0.3,
            expression_outlier_max_fc: 10.0,
            expression_tracer_z: Vec::new(),
            expression_tracers_per_z: 0,
            splicing_outlier_freq: 1e-3,
            splicing_delta_min: 0.2,
            splicing_delta_max: 0.8,
            genotype_vcf: None,
            genotype_samples: Vec::new(),
            qtl_tsv: None,
            eqtl_winners_curse: false,
            technical_tsv: None,
            technical: TechnicalTable::default(),
            sample_event: Vec::new(),
        }
    }
}

/// Largest confounder shift of one gene in one sample (natural log, 100-fold): the log-normal gene
/// sensitivity has a tail (1 in ~10^5 genes x 30) that would otherwise give a single gene most of a
/// library (a 16-sample H12 run drew a sample with ~45x its depth).
pub const MAX_LATENT_SHIFT: f64 = 4.605_170_185_988_091;

impl CohortDesign {
    /// Parse and validate a design from TOML.
    pub fn from_toml_str(raw: &str) -> Result<Self, SimError> {
        let d = Self::parse_toml_str(raw)?;
        d.validate()?;
        Ok(d)
    }

    /// Parse without validating, so CLI overrides (`--samples`, `--cases`) apply first.
    pub fn parse_toml_str(raw: &str) -> Result<Self, SimError> {
        toml::from_str(raw).map_err(|e| SimError::Serialization(e.to_string()))
    }

    /// Serialize to TOML (written to `cohort/design.toml` for provenance).
    pub fn to_toml_string(&self) -> Result<String, SimError> {
        toml::to_string_pretty(self).map_err(|e| SimError::Serialization(e.to_string()))
    }

    /// Validate sizes and ranges.
    pub fn validate(&self) -> Result<(), SimError> {
        let bad = |m: &str| Err(SimError::InvalidInput(format!("cohort design: {m}")));
        if self.samples == 0 || self.cases > self.samples || self.batches == 0 {
            return bad("need samples >= 1, cases <= samples, batches >= 1");
        }
        if !self.depth.is_finite() || self.depth < 1.0 {
            return bad("depth must be >= 1");
        }
        let probs = [
            self.de_fraction,
            self.expression_outlier_freq,
            self.splicing_outlier_freq,
            self.dispersion_hv_frac,
            self.expression_outlier_modest_frac,
        ];
        if probs.iter().any(|p| !(0.0..=1.0).contains(p)) {
            return bad("fractions/frequencies must be in [0, 1]");
        }
        let sds = [
            self.depth_sdlog,
            self.batch_sd,
            self.latent_sd,
            self.dispersion_a0,
            self.dispersion_a1,
            self.dispersion_scatter_sd,
            self.sex_sd,
            self.latent_decay,
            self.latent_gene_sdlog,
            self.dispersion_power,
        ];
        if sds.iter().any(|v| !v.is_finite() || *v < 0.0) {
            return bad("SDs, dispersion terms and latent_decay must be >= 0");
        }
        if self.expression_outlier_max_fc.is_nan()
            || self.expression_outlier_max_fc < 2.0
            || !self.dispersion_hv_shift.is_finite()
        {
            return bad("need expression_outlier_max_fc >= 2 and a finite dispersion_hv_shift");
        }
        if !(0.0 < self.splicing_delta_min && self.splicing_delta_min <= self.splicing_delta_max)
            || self.splicing_delta_max > 1.0
        {
            return bad("need 0 < splicing_delta_min <= splicing_delta_max <= 1");
        }
        let geno = self.genotype_vcf.is_some();
        if (geno && self.genotype_samples.len() != self.samples)
            || (!geno && (self.qtl_tsv.is_some() || !self.genotype_samples.is_empty()))
        {
            return bad(
                "genotype_vcf needs one genotype_samples entry per sample; qtl_tsv needs genotype_vcf",
            );
        }
        if (self.eqtl_winners_curse && self.qtl_tsv.is_none())
            || (self.technical_tsv.is_some() && self.technical.rows.is_empty())
        {
            return bad("eqtl_winners_curse needs qtl_tsv; technical_tsv must be loaded");
        }
        self.validate_sample_events()
    }

    /// Sample ids in output order (`CTRL_01..`, then `CASE_01..`).
    #[must_use]
    pub fn sample_ids(&self) -> Vec<String> {
        let n_ctrl = self.samples.saturating_sub(self.cases);
        (0..self.samples)
            .map(|i| match i.checked_sub(n_ctrl) {
                Some(c) => format!("CASE_{:02}", c + 1),
                None => format!("CTRL_{:02}", i + 1),
            })
            .collect()
    }

    /// Private event specs of `sample_id` in file order.
    #[must_use]
    pub fn private_events(&self, sample_id: &str) -> Vec<EventSpec> {
        self.sample_event
            .iter()
            .filter(|e| e.sample == sample_id)
            .map(|e| e.event.clone())
            .collect()
    }

    /// Private events must target existing samples; ids must be unique across `shared` + private.
    pub fn validate_sample_events_against(&self, shared: &[EventSpec]) -> Result<(), SimError> {
        let all: Vec<EventSpec> = shared
            .iter()
            .cloned()
            .chain(self.sample_event.iter().map(|e| e.event.clone()))
            .collect();
        validate_specs(&all)
    }

    fn validate_sample_events(&self) -> Result<(), SimError> {
        let ids = self.sample_ids();
        if let Some(e) = self.sample_event.iter().find(|e| !ids.contains(&e.sample)) {
            return Err(SimError::InvalidInput(format!(
                "cohort design: [[sample_event]] '{}' targets unknown sample '{}' (samples: {})",
                e.event.id,
                e.sample,
                ids.join(", ")
            )));
        }
        self.validate_sample_events_against(&[])
    }
}

/// One simulated cohort sample.
#[derive(Debug, Clone, PartialEq)]
pub struct CohortSample {
    /// `CTRL_NN` or `CASE_NN`.
    pub sample_id: String,
    /// Case group membership (`x_i`).
    pub is_case: bool,
    /// Batch index `0..batches`.
    pub batch: usize,
    /// Library size `s_i` (expected molecules before effects).
    pub library_size: f64,
    /// Latent confounders `h_i`.
    pub latent: Vec<f64>,
    /// Sex covariate (`delta_g` applies when `true`).
    pub is_female: bool,
    /// eQTL genotype effects `gene -> (ln mean multiplier, H1 allelic ratio)` (empty without genotypes).
    pub cis: BTreeMap<String, (f64, f64)>,
    /// Technical covariate row (`technical_tsv` cohorts).
    pub technical: Option<Technical>,
    /// Mean multipliers per [`Composition`] class (`[1, 1, 1]` without `technical_tsv`).
    pub composition: [f64; 3],
}

/// Per-gene cohort parameters (`truth_de.tsv`).
#[derive(Debug, Clone, PartialEq)]
pub struct CohortGene {
    /// Gene identifier.
    pub gene_id: String,
    /// Baseline TPM.
    pub baseline_tpm: f64,
    /// Molecule share `q_g` (length-aware for short reads; sums to 1).
    pub q: f64,
    /// Gene-wise dispersion `alpha_g`.
    pub dispersion: f64,
    /// Case-vs-control `log2` fold change (`0` when not DE).
    pub log2_fc: f64,
    /// Batch shifts `gamma_{g,b}` (natural log).
    pub batch_effects: Vec<f64>,
    /// Latent loadings `W_g`.
    pub loadings: Vec<f64>,
    /// Female-vs-male shift `delta_g` (natural log).
    pub sex_effect: f64,
    /// Library-composition class (chrM, `rRNA`, other).
    pub composition: Composition,
}

impl CohortGene {
    /// Expected molecules `mu_gi` for `sample` before residual noise and outliers.
    #[must_use]
    pub fn mean_for(&self, sample: &CohortSample) -> f64 {
        let de = if sample.is_case {
            self.log2_fc * std::f64::consts::LN_2
        } else {
            0.0
        };
        let batch = self.batch_effects.get(sample.batch).copied().unwrap_or(0.0)
            + if sample.is_female {
                self.sex_effect
            } else {
                0.0
            };
        let latent: f64 = self
            .loadings
            .iter()
            .zip(&sample.latent)
            .map(|(w, h)| w * h)
            .sum::<f64>()
            .clamp(-MAX_LATENT_SHIFT, MAX_LATENT_SHIFT);
        let cis = sample.cis.get(&self.gene_id).map_or(0.0, |c| c.0);
        sample.library_size
            * self.q
            * (de + batch + latent + cis).exp()
            * sample.composition[self.composition.idx()]
    }
}

/// Complete cohort plan: samples, gene parameters, `lambda` matrix, and injected outliers.
#[derive(Debug, Clone, PartialEq)]
pub struct CohortPlan {
    /// Design the plan was drawn from.
    pub design: CohortDesign,
    /// Samples in output order.
    pub samples: Vec<CohortSample>,
    /// Genes in sorted `gene_id` order.
    pub genes: Vec<CohortGene>,
    /// Expected molecules `lambda[sample][gene]` after residuals and outliers.
    pub lambda: Vec<Vec<f64>>,
    /// Injected expression outliers.
    pub expression_outliers: Vec<ExpressionOutlier>,
    /// Injected splicing outliers.
    pub splicing_outliers: Vec<SplicingOutlier>,
    /// Per-sample QTL genotypes (`genotype_vcf` cohorts).
    pub genotypes: Option<CohortGenotypes>,
    base_tx_scale: HashMap<String, f64>,
}

impl CohortPlan {
    /// Per-sample expression plan (`Molecules` units) including that sample's splicing outliers.
    #[must_use]
    pub fn sample_expression(&self, idx: usize) -> ExpressionPlan {
        let mut tx_scale = self.base_tx_scale.clone();
        for o in self
            .splicing_outliers
            .iter()
            .filter(|o| o.sample_idx == idx)
        {
            for (tx_id, m) in &o.tx_multipliers {
                *tx_scale.entry(tx_id.clone()).or_insert(1.0) *= m;
            }
        }
        let row = self.lambda.get(idx).map_or(&[][..], Vec::as_slice);
        ExpressionPlan {
            units: ExprUnits::Molecules,
            gene_weight: self
                .genes
                .iter()
                .zip(row)
                .map(|(g, &l)| (g.gene_id.clone(), l))
                .collect(),
            tx_scale,
        }
    }

    /// Counts-only realisation of sample `idx`: `K_g ~ Poisson(lambda_g)` (seeded per sample).
    #[must_use]
    pub fn poisson_counts(&self, cfg: &SimConfig, idx: usize) -> Vec<usize> {
        let id = self.samples.get(idx).map_or("", |s| s.sample_id.as_str());
        let mut rng = ChaCha8Rng::from_seed(derive_rng_seed(cfg.seed, "cohort_counts_only", id, 0));
        self.lambda
            .get(idx)
            .map_or(&[][..], Vec::as_slice)
            .iter()
            .map(|&l| sample_poisson(&mut rng, l))
            .collect()
    }

    /// Per-sample config: `sample_id`, `read_count = round(sum lambda)`, `out_dir = base/<sample_id>`.
    #[must_use]
    pub fn sample_config(&self, base: &SimConfig, idx: usize) -> SimConfig {
        let mut cfg = base.clone();
        if let Some(s) = self.samples.get(idx) {
            cfg.sample_id.clone_from(&s.sample_id);
            cfg.out_dir = base.out_dir.join(&s.sample_id);
        }
        let total: f64 = self.lambda.get(idx).map_or(0.0, |r| r.iter().sum());
        cfg.read_count = f64_to_usize(total.round()).max(1);
        if let Some(t) = self.samples.get(idx).and_then(|s| s.technical) {
            t.apply_to(&mut cfg);
        }
        cfg
    }
}

/// Draw a complete cohort plan over the genes of `reference`.
pub fn plan_cohort(
    cfg: &SimConfig,
    design: &CohortDesign,
    reference: &ReferenceData,
    table: Option<&TpmTable>,
) -> Result<CohortPlan, SimError> {
    plan_cohort_with_qtl(cfg, design, reference, table, None)
}

/// [`plan_cohort`] with per-sample QTL genotypes: eQTLs scale each sample's NB mean.
pub fn plan_cohort_with_qtl(
    cfg: &SimConfig,
    design: &CohortDesign,
    reference: &ReferenceData,
    table: Option<&TpmTable>,
    genotypes: Option<CohortGenotypes>,
) -> Result<CohortPlan, SimError> {
    design.validate()?;
    design.validate_sample_events_against(&cfg.event)?;
    let (tpm, base_tx_scale) = baseline_expression(cfg, reference, table);
    let eff = gene_mean_effective_length(cfg, reference, &base_tx_scale);
    let mut genes = draw_genes(cfg, design, &tpm, &eff);
    let mut samples = draw_samples(cfg, design);
    if !design.technical.rows.is_empty() {
        classify_genes(&mut genes, reference, &design.technical);
    }
    let genotypes = genotypes.map(|g| g.applicable(reference, &genes));
    for (s, cis) in samples
        .iter_mut()
        .zip(genotypes.iter().flat_map(CohortGenotypes::eqtl_effects))
    {
        s.cis = cis;
    }
    set_composition(&mut samples, &genes);
    let mut lambda: Vec<Vec<f64>> = samples
        .iter()
        .map(|s| draw_lambda_row(cfg, design, s, &genes))
        .collect();
    crate::smn::apply_cohort_cn(cfg, &genes, &mut lambda);
    if design.exact_library_size {
        rescale_to_library_size(&samples, &mut lambda);
    }
    let mut expression_outliers =
        inject_expression_outliers(cfg, design, &samples, &genes, &mut lambda);
    expression_outliers.extend(inject_tracers(cfg, design, &samples, &genes, &mut lambda));
    let splicing_outliers =
        plan_splicing_outliers(cfg, design, reference, (&genes, &base_tx_scale), &lambda);
    Ok(CohortPlan {
        design: design.clone(),
        samples,
        genes,
        lambda,
        expression_outliers,
        splicing_outliers,
        genotypes,
        base_tx_scale,
    })
}

fn draw_genes(
    cfg: &SimConfig,
    design: &CohortDesign,
    tpm: &BTreeMap<String, f64>,
    eff: &HashMap<String, f64>,
) -> Vec<CohortGene> {
    let mass: Vec<f64> = tpm
        .iter()
        .map(|(g, t)| t * eff.get(g).copied().unwrap_or(1.0))
        .collect();
    let total: f64 = mass.iter().sum::<f64>().max(1e-300);
    tpm.iter()
        .zip(mass)
        .map(|((gene_id, &baseline_tpm), m)| {
            let mut rng =
                ChaCha8Rng::from_seed(derive_rng_seed(cfg.seed, "cohort_gene", gene_id, 0));
            let q = m / total;
            let mu = (design.depth * q).max(1e-9);
            let hv = if rng.gen_bool(design.dispersion_hv_frac) {
                design.dispersion_hv_shift
            } else {
                0.0
            };
            let scatter = (sample_normal(&mut rng, 0.0, design.dispersion_scatter_sd) + hv).exp();
            let dispersion = (design.dispersion_a0
                + design.dispersion_a1 / mu.powf(design.dispersion_power))
                * scatter;
            let is_de = rng.gen_bool(design.de_fraction) && design.cases > 0;
            let log2_fc = if is_de {
                sample_de_log2_fc(&mut rng)
            } else {
                0.0
            };
            let batch_effects = if design.batches > 1 {
                (0..design.batches)
                    .map(|_| sample_normal(&mut rng, 0.0, design.batch_sd))
                    .collect()
            } else {
                Vec::new()
            };
            let sensitivity = sample_normal(&mut rng, 0.0, design.latent_gene_sdlog).exp();
            let loadings = (0..design.latent_factors)
                .scan(design.latent_sd * sensitivity, |sd, _| {
                    let w = sample_normal(&mut rng, 0.0, *sd);
                    *sd *= design.latent_decay;
                    Some(w)
                })
                .collect();
            let sex_effect = sample_normal(&mut rng, 0.0, design.sex_sd);
            CohortGene {
                gene_id: gene_id.clone(),
                baseline_tpm,
                q,
                dispersion,
                log2_fc,
                batch_effects,
                loadings,
                sex_effect,
                composition: Composition::Other,
            }
        })
        .collect()
}

fn draw_samples(cfg: &SimConfig, design: &CohortDesign) -> Vec<CohortSample> {
    let n_ctrl = design.samples - design.cases;
    design
        .sample_ids()
        .into_iter()
        .enumerate()
        .map(|(i, sample_id)| {
            let is_case = i >= n_ctrl;
            let mut rng =
                ChaCha8Rng::from_seed(derive_rng_seed(cfg.seed, "cohort_sample", &sample_id, 0));
            let library_size = sample_normal(&mut rng, design.depth.ln(), design.depth_sdlog).exp();
            let latent = (0..design.latent_factors)
                .map(|_| sample_std_normal(&mut rng))
                .collect();
            let is_female = rng.gen_bool(0.5);
            let technical = draw_technical(cfg, &design.technical, &sample_id);
            CohortSample {
                sample_id,
                is_case,
                batch: i % design.batches,
                library_size,
                latent,
                is_female,
                cis: BTreeMap::new(),
                technical,
                composition: [1.0; 3],
            }
        })
        .collect()
}

fn draw_lambda_row(
    cfg: &SimConfig,
    design: &CohortDesign,
    sample: &CohortSample,
    genes: &[CohortGene],
) -> Vec<f64> {
    let mut rng = ChaCha8Rng::from_seed(derive_rng_seed(
        cfg.seed,
        "cohort_counts",
        &sample.sample_id,
        0,
    ));
    genes
        .iter()
        .map(|g| {
            let mu = g.mean_for(sample);
            let alpha = g.dispersion;
            if alpha <= 0.0 || mu <= 0.0 {
                return mu.max(0.0);
            }
            match design.residuals {
                Residuals::Nb => {
                    let shape = (1.0 / alpha).max(0.05);
                    sample_gamma(&mut rng, shape, mu / shape)
                }
                Residuals::T5 => {
                    let sigma = alpha.ln_1p().sqrt();
                    let t = truncated_t5(&mut rng);
                    mu * (sigma * t * (3.0_f64 / 5.0).sqrt() - 0.5 * sigma * sigma).exp()
                }
            }
        })
        .collect()
}

/// Student-t5 draw truncated to `|t| <= 8` by rejection (clipping would pile mass at the bound).
pub(crate) fn truncated_t5<R: Rng + ?Sized>(rng: &mut R) -> f64 {
    loop {
        let chi2 = 2.0 * sample_gamma(rng, 2.5, 1.0);
        let t = sample_std_normal(rng) / (chi2 / 5.0).max(1e-12).sqrt();
        if t.abs() <= 8.0 {
            return t;
        }
    }
}

/// Mean of a slice (`0` when empty).
pub(crate) fn mean(v: &[f64]) -> f64 {
    if v.is_empty() {
        0.0
    } else {
        v.iter().sum::<f64>() / usize_to_f64(v.len())
    }
}
