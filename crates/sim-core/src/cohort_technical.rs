//! Per-sample technical covariates (`technical_tsv`): each cohort sample draws one row, with
//! replacement and seeded per sample, of a table of technical parameters fitted on real libraries
//! (an empirical, joint distribution), so samples differ in RNA quality and library composition the way
//! real ones do.
//!
//! - `pre_mrna_fraction`: nascent pre-mRNA share (intronic reads); sets the sample's `pre_mrna_fraction`.
//! - `degradation_per_kb`: 3' coverage bias of degraded RNA under poly(A) capture. A fragment is captured
//!   only if no break lies between it and the poly(A) tail, so fragment starts `d` kb from the 3' end have
//!   density `exp(-k d)` (Gallego Romero et al. 2014 BMC Biol 12:42; Wang et al. 2016 BMC Bioinformatics
//!   17:58). Sets the sample's `degradation_per_kb` (short reads, mature molecules).
//! - `mt_fraction`, `rrna_fraction`: expected share of the library from chrM genes / nuclear `rRNA` and
//!   `rRNA_pseudogene` genes; all other genes are rescaled so the library size is unchanged.

use std::collections::{BTreeSet, HashMap};

use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

use crate::cohort_model::{CohortGene, CohortPlan, CohortSample};
use crate::config::{SimConfig, SimError, derive_rng_seed};
use crate::genome::ReferenceData;

/// Recognised `technical_tsv` columns, in [`Technical::values`] order (other columns are ignored).
pub const TECHNICAL_COLUMNS: [&str; 4] = [
    "pre_mrna_fraction",
    "degradation_per_kb",
    "mt_fraction",
    "rrna_fraction",
];
const PRE_MRNA: usize = 0;
const DEGRADATION: usize = 1;
const MT: usize = 2;
const RRNA: usize = 3;

/// One `technical_tsv` row.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Technical {
    /// Data row index (0-based, header excluded).
    pub row: usize,
    /// Values in [`TECHNICAL_COLUMNS`] order (`None`: column absent, the run default applies).
    pub values: [Option<f64>; 4],
}

/// Parsed `technical_tsv` plus the `rRNA` gene ids of the annotation (when `rrna_fraction` is used).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct TechnicalTable {
    /// Table rows.
    pub rows: Vec<Technical>,
    /// Nuclear `rRNA` / `rRNA_pseudogene` gene ids.
    pub rrna_genes: BTreeSet<String>,
}

impl TechnicalTable {
    /// Parse a tab-separated table (`#` lines skipped) with a header naming any of [`TECHNICAL_COLUMNS`].
    pub fn parse(raw: &str) -> Result<Self, SimError> {
        let bad = |m: String| SimError::InvalidInput(format!("technical_tsv: {m}"));
        let mut lines = raw
            .lines()
            .filter(|l| !l.trim().is_empty() && !l.starts_with('#'));
        let head: Vec<&str> = lines.next().unwrap_or_default().split('\t').collect();
        let cols = TECHNICAL_COLUMNS.map(|c| head.iter().position(|h| h.trim() == c));
        if cols.iter().all(Option::is_none) {
            return Err(bad(format!("header needs one of {TECHNICAL_COLUMNS:?}")));
        }
        let mut rows = Vec::new();
        for (row, line) in lines.enumerate() {
            let f: Vec<&str> = line.split('\t').collect();
            let mut values = [None; 4];
            for (k, c) in cols.iter().enumerate() {
                let Some(c) = c else { continue };
                let v = f.get(*c).and_then(|v| v.trim().parse::<f64>().ok());
                values[k] = Some(v.ok_or_else(|| bad(format!("bad value in '{line}'")))?);
            }
            let t = Technical { row, values };
            if !t.is_valid() {
                return Err(bad(format!(
                    "need fractions in [0, 1), mt + rrna < 1, degradation >= 0: '{line}'"
                )));
            }
            rows.push(t);
        }
        if rows.is_empty() {
            return Err(bad(String::from("no data rows")));
        }
        Ok(Self {
            rows,
            rrna_genes: BTreeSet::new(),
        })
    }

    /// True when some row sets `rrna_fraction` (the `rRNA` gene ids must then be loaded).
    #[must_use]
    pub fn needs_rrna_genes(&self) -> bool {
        self.rows.iter().any(|t| t.values[RRNA].is_some())
    }
}

impl Technical {
    fn is_valid(&self) -> bool {
        let frac = |k: usize| self.values[k].is_none_or(|v| (0.0..1.0).contains(&v));
        let deg = self.values[DEGRADATION].is_none_or(|v| v.is_finite() && v >= 0.0);
        let comp = self.values[MT].unwrap_or(0.0) + self.values[RRNA].unwrap_or(0.0) < 1.0;
        frac(PRE_MRNA) && frac(MT) && frac(RRNA) && deg && comp
    }

    /// Apply the sample-level read-model parameters (`pre_mrna_fraction`, `degradation_per_kb`).
    pub(crate) fn apply_to(&self, cfg: &mut SimConfig) {
        if let Some(p) = self.values[PRE_MRNA] {
            cfg.pre_mrna_fraction = p;
        }
        if let Some(k) = self.values[DEGRADATION] {
            cfg.degradation_per_kb = Some(k);
        }
    }
}

/// Library-composition class of a gene.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Composition {
    /// Any other gene.
    #[default]
    Other,
    /// Gene on the mitochondrial chromosome (`chrM` / `MT`).
    Mito,
    /// Nuclear `rRNA` / `rRNA_pseudogene` gene.
    Rrna,
}

impl Composition {
    /// Index into [`CohortSample::composition`].
    #[must_use]
    pub const fn idx(self) -> usize {
        match self {
            Self::Other => 0,
            Self::Mito => 1,
            Self::Rrna => 2,
        }
    }
}

/// Sample `sample_id`'s technical row (`None` without a table).
pub(crate) fn draw_technical(
    cfg: &SimConfig,
    table: &TechnicalTable,
    sample_id: &str,
) -> Option<Technical> {
    if table.rows.is_empty() {
        return None;
    }
    let mut rng =
        ChaCha8Rng::from_seed(derive_rng_seed(cfg.seed, "cohort_technical", sample_id, 0));
    table.rows.get(rng.gen_range(0..table.rows.len())).copied()
}

/// Set each gene's composition class (chrM genes, `rRNA` genes of `table`).
pub(crate) fn classify_genes(
    genes: &mut [CohortGene],
    reference: &ReferenceData,
    table: &TechnicalTable,
) {
    let chrom: HashMap<&str, &str> = reference
        .transcripts
        .iter()
        .map(|t| (t.gene_id.as_str(), t.chrom.as_str()))
        .collect();
    for g in genes {
        g.composition = match chrom.get(g.gene_id.as_str()) {
            Some(&("chrM" | "MT")) => Composition::Mito,
            _ if table.rrna_genes.contains(&g.gene_id) => Composition::Rrna,
            _ => Composition::Other,
        };
    }
}

/// Expected library share `[other, mito, rrna]` of `sample` (composition multipliers included).
fn class_mass(sample: &CohortSample, genes: &[CohortGene]) -> [f64; 3] {
    let mut mass = [0.0; 3];
    for g in genes {
        mass[g.composition.idx()] += g.mean_for(sample);
    }
    mass
}

/// Per-sample composition multipliers: chrM / `rRNA` genes take their target share of the expected
/// library, every other gene shares the rest (library size unchanged). A class with no expressed gene
/// cannot be scaled and keeps its share.
pub(crate) fn set_composition(samples: &mut [CohortSample], genes: &[CohortGene]) {
    for s in samples {
        let Some(t) = s.technical else { continue };
        let mass = class_mass(s, genes);
        let total: f64 = mass.iter().sum();
        let (mut fixed, mut fixed_mass) = (0.0, 0.0);
        let mut m = [1.0; 3];
        for (class, target) in [(1, t.values[MT]), (2, t.values[RRNA])] {
            if let Some(f) = target.filter(|_| mass[class] > 0.0) {
                m[class] = f * total / mass[class];
                fixed += f;
                fixed_mass += mass[class];
            }
        }
        let rest = (1.0 - fixed) * total / (total - fixed_mass).max(1e-300);
        for (class, target) in [(0, None), (1, t.values[MT]), (2, t.values[RRNA])] {
            if target.is_none() || mass[class] <= 0.0 {
                m[class] = rest;
            }
        }
        s.composition = m;
    }
}

/// `exact_library_size`: scale each sample's expected molecules (latent factors, composition and residual
/// noise included) to its drawn library size, so realised depth follows `LogNormal(ln depth, depth_sdlog)`.
pub(crate) fn rescale_to_library_size(samples: &[CohortSample], lambda: &mut [Vec<f64>]) {
    for (row, s) in lambda.iter_mut().zip(samples) {
        let total: f64 = row.iter().sum();
        for v in row.iter_mut().filter(|_| total > 0.0) {
            *v *= s.library_size / total;
        }
    }
}

impl CohortPlan {
    /// Expected `(mt, rrna)` share of sample `i`'s library (`samples.tsv` truth).
    #[must_use]
    pub fn expected_composition(&self, i: usize) -> (f64, f64) {
        let Some(s) = self.samples.get(i) else {
            return (0.0, 0.0);
        };
        let mass = class_mass(s, &self.genes);
        let total = mass.iter().sum::<f64>().max(1e-300);
        (mass[1] / total, mass[2] / total)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cohort_model::{CohortDesign, plan_cohort};
    use crate::genome::build_synthetic_reference;

    #[test]
    fn table_parses_known_columns_and_rejects_bad_rows() {
        let t = TechnicalTable::parse(
            "# provenance\nsample\tmt_fraction\tdegradation_per_kb\nA\t0.1\t0.5\nB\t0.2\t0\n",
        )
        .expect("table");
        assert_eq!(t.rows.len(), 2);
        assert_eq!(t.rows[1].values, [None, Some(0.0), Some(0.2), None]);
        assert!(!t.needs_rrna_genes());
        assert!(TechnicalTable::parse("sample\nA\n").is_err());
        assert!(TechnicalTable::parse("mt_fraction\n1.0\n").is_err());
        assert!(TechnicalTable::parse("mt_fraction\trrna_fraction\n0.6\t0.5\n").is_err());
        assert!(TechnicalTable::parse("degradation_per_kb\n-1\n").is_err());
        assert!(TechnicalTable::parse("mt_fraction\n").is_err());
    }

    #[test]
    fn degraded_starts_pile_up_at_the_three_prime_end() {
        use crate::genome::{Exon, Strand, Transcript};
        use crate::molecules::degraded_start;
        let mut tx = Transcript {
            tx_id: String::from("T"),
            gene_id: String::from("G"),
            chrom: String::from("chr1"),
            strand: Strand::Plus,
            exons: vec![Exon {
                start_0b: 0,
                end_0b: 4_200,
            }],
            event_kind: crate::genome::SpliceEventKind::Annotated,
            baseline_psi: 1.0,
            psi_h1: 1.0,
            psi_h2: 1.0,
            nmd_survival: 1.0,
            hap_survival: (1.0, 1.0),
            is_annotated: true,
        };
        let mean = |tx: &Transcript, k: f64| {
            (0..=1000u16)
                .map(|u| f64::from(degraded_start(u, k, tx, 200.0)))
                .sum::<f64>()
                / 1001.0
        };
        // 4 kb span, k = 1 / kb: E[x] = 1/a - 1/(e^a - 1) = 0.2313 of the span from the 3' end.
        assert!((mean(&tx, 1.0) - 1000.0 * (1.0 - 0.2313)).abs() < 2.0);
        assert!((mean(&tx, 1e-9) - 500.0).abs() < 1.0);
        tx.strand = Strand::Minus;
        assert!((mean(&tx, 1.0) - 231.3).abs() < 2.0);
    }

    #[test]
    fn composition_hits_the_target_share_and_keeps_library_size() {
        let cfg = SimConfig::default();
        let reference = build_synthetic_reference(&cfg);
        let design = CohortDesign {
            samples: 4,
            technical: TechnicalTable {
                rows: vec![Technical {
                    row: 0,
                    values: [Some(0.2), Some(1.5), Some(0.0), Some(0.25)],
                }],
                rrna_genes: BTreeSet::from([String::from("GENE2")]),
            },
            ..CohortDesign::default()
        };
        let plan = plan_cohort(&cfg, &design, &reference, None).expect("plan");
        let gene = |id: &str| plan.genes.iter().find(|g| g.gene_id == id).expect("gene");
        assert_eq!(gene("GENE2").composition, Composition::Rrna);
        for (i, s) in plan.samples.iter().enumerate() {
            let (mt, rrna) = plan.expected_composition(i);
            assert!(
                mt.abs() < 1e-12 && (rrna - 0.25).abs() < 1e-9,
                "{mt} {rrna}"
            );
            let total: f64 = plan.genes.iter().map(|g| g.mean_for(s)).sum();
            let mut uniform = s.clone();
            uniform.composition = [1.0; 3];
            let before: f64 = plan.genes.iter().map(|g| g.mean_for(&uniform)).sum();
            assert!((total / before - 1.0).abs() < 1e-9);
            let s_cfg = plan.sample_config(&cfg, i);
            assert!((s_cfg.pre_mrna_fraction - 0.2).abs() < 1e-12);
            assert_eq!(s_cfg.degradation_per_kb, Some(1.5));
        }
    }

    #[test]
    fn exact_library_size_makes_realised_depth_the_drawn_library_size() {
        let cfg = SimConfig::default();
        let reference = build_synthetic_reference(&cfg);
        let design = CohortDesign {
            samples: 6,
            latent_sd: 0.5,
            exact_library_size: true,
            ..CohortDesign::default()
        };
        let plan = plan_cohort(&cfg, &design, &reference, None).expect("plan");
        for (i, s) in plan.samples.iter().enumerate() {
            let reads = plan.sample_config(&cfg, i).read_count;
            assert_eq!(reads, crate::math::f64_to_usize(s.library_size.round()));
        }
    }
}
