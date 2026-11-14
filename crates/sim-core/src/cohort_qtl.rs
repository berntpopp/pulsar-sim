//! Per-sample cis-QTL genotypes for cohorts (`genotype_vcf`, `genotype_samples`, `qtl_tsv`).
//!
//! eQTL: allelic fold change model (Mohammadi et al. 2017 Genome Res, PMID 29021289). Haplotype `h`
//! expresses `e_h = 2^(sum_k log2_aFC_k alt_hk)` relative to the reference haplotype; the gene's NB mean
//! is scaled by `(e_1 + e_2) / 2` divided by its cohort mean (the baseline stays the cohort average)
//! and its `H1` allelic ratio is `e_1 / (e_1 + e_2)`. sQTL: the target isoform's share on haplotype `h`
//! is `p0 + (alt_h - AF) delta_psi` (`AF` = cohort alt-allele frequency), applied as an `sqtl` event.

use std::collections::{BTreeMap, HashMap};

use crate::cohort_model::{CohortGene, CohortPlan};
use crate::events::{EventKind, EventSpec};
use crate::genome::{ReferenceData, SpliceEventKind};
use crate::haplotype::{AllelicRegime, GeneAseTruth};
use crate::math::usize_to_f64;

/// QTL class.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum QtlKind {
    /// Expression QTL (`effect` = `log2` allelic fold change of the alt allele).
    Eqtl,
    /// Splicing QTL (`effect` = isoform-share change per alt allele, on `tx_id`).
    Sqtl,
}

/// One cis-QTL (gene, lead variant, effect).
#[derive(Debug, Clone, PartialEq)]
pub struct Qtl {
    /// QTL class.
    pub kind: QtlKind,
    /// Gene id (as in the annotation).
    pub gene_id: String,
    /// Variant id (`chrom_pos_ref_alt`, truth only).
    pub variant_id: String,
    /// `log2` aFC (eQTL) or delta psi per alt allele (sQTL).
    pub effect: f64,
    /// Target transcript (sQTL).
    pub tx_id: Option<String>,
}

/// QTLs and the cohort samples' genotypes at their lead variants.
#[derive(Debug, Clone, PartialEq)]
pub struct CohortGenotypes {
    /// Panel (VCF) sample of each cohort sample.
    pub panel_ids: Vec<String>,
    /// QTLs.
    pub qtls: Vec<Qtl>,
    /// `haps[sample][qtl]` = (alt on `H1`, alt on `H2`).
    pub haps: Vec<Vec<(bool, bool)>>,
}

fn dose(a: bool) -> f64 {
    f64::from(u8::from(a))
}

impl CohortGenotypes {
    /// Keep eQTLs of simulated genes and sQTLs whose target isoform has an expressed sibling.
    #[must_use]
    pub(crate) fn applicable(mut self, reference: &ReferenceData, genes: &[CohortGene]) -> Self {
        let p0 = sqtl_baselines(reference, &self.qtls);
        let keep: Vec<bool> = self
            .qtls
            .iter()
            .zip(&p0)
            .map(|(q, p)| match q.kind {
                QtlKind::Eqtl => genes
                    .binary_search_by(|g| g.gene_id.as_str().cmp(&q.gene_id))
                    .is_ok(),
                QtlKind::Sqtl => p.is_some(),
            })
            .collect();
        let pick = |v: &[(bool, bool)]| -> Vec<(bool, bool)> {
            v.iter()
                .zip(&keep)
                .filter(|(_, k)| **k)
                .map(|(h, _)| *h)
                .collect()
        };
        self.haps = self.haps.iter().map(|r| pick(r)).collect();
        let mut k = keep.iter();
        self.qtls.retain(|_| k.next().copied().unwrap_or(false));
        self
    }

    /// Cohort alt-allele frequency of QTL `k`.
    fn alt_freq(&self, k: usize) -> f64 {
        let alts: f64 = self
            .haps
            .iter()
            .filter_map(|r| r.get(k))
            .map(|&(a, b)| dose(a) + dose(b))
            .sum();
        alts / (2.0 * usize_to_f64(self.haps.len().max(1)))
    }

    /// Per-sample eQTL effects `gene -> (ln mean multiplier, H1 allelic ratio)`.
    #[must_use]
    pub(crate) fn eqtl_effects(&self) -> Vec<BTreeMap<String, (f64, f64)>> {
        let mut sums: Vec<BTreeMap<&str, (f64, f64)>> = vec![BTreeMap::new(); self.haps.len()];
        for (k, q) in self.qtls.iter().enumerate() {
            if q.kind != QtlKind::Eqtl {
                continue;
            }
            for (s, row) in sums.iter_mut().zip(&self.haps) {
                let (a1, a2) = row.get(k).copied().unwrap_or_default();
                let e = s.entry(q.gene_id.as_str()).or_default();
                e.0 += q.effect * dose(a1);
                e.1 += q.effect * dose(a2);
            }
        }
        let n = usize_to_f64(sums.len().max(1));
        let mut mean: HashMap<&str, f64> = HashMap::new();
        for s in &sums {
            for (g, (s1, s2)) in s {
                *mean.entry(g).or_default() += f64::midpoint(s1.exp2(), s2.exp2()) / n;
            }
        }
        sums.iter()
            .map(|s| {
                s.iter()
                    .map(|(g, (s1, s2))| {
                        let (e1, e2) = (s1.exp2(), s2.exp2());
                        let m = f64::midpoint(e1, e2) / mean.get(g).copied().unwrap_or(1.0);
                        (String::from(*g), (m.ln(), e1 / (e1 + e2)))
                    })
                    .collect()
            })
            .collect()
    }
}

/// Baseline `(H1, H2)` share of each sQTL's target isoform in its gene (`None`: not applicable).
fn sqtl_baselines(reference: &ReferenceData, qtls: &[Qtl]) -> Vec<Option<(f64, f64)>> {
    let counted = |t: &&crate::genome::Transcript| {
        t.baseline_psi > 0.0 && t.event_kind != SpliceEventKind::CrypticPseudoexon
    };
    let mut gene_mass: HashMap<&str, (f64, f64)> = HashMap::new();
    let mut by_id = HashMap::new();
    for t in reference.transcripts.iter().filter(counted) {
        let m = gene_mass.entry(t.gene_id.as_str()).or_default();
        m.0 += t.psi_h1;
        m.1 += t.psi_h2;
        by_id.insert(t.tx_id.as_str(), t);
    }
    qtls.iter()
        .map(|q| {
            let t = by_id
                .get(q.tx_id.as_deref()?)
                .filter(|_| q.kind == QtlKind::Sqtl)?;
            let m = gene_mass.get(t.gene_id.as_str())?;
            let other = (m.0 - t.psi_h1, m.1 - t.psi_h2);
            (other.0 > 1e-12 && other.1 > 1e-12 && t.gene_id == q.gene_id)
                .then(|| (t.psi_h1 / m.0, t.psi_h2 / m.1))
        })
        .collect()
}

impl CohortPlan {
    /// Sample `i`'s genotype-driven `sqtl` events (ids `sQTL:<gene>:<variant>`).
    #[must_use]
    pub fn qtl_events(&self, i: usize, reference: &ReferenceData) -> Vec<EventSpec> {
        let Some(g) = &self.genotypes else {
            return Vec::new();
        };
        let p0 = sqtl_baselines(reference, &g.qtls);
        g.qtls
            .iter()
            .zip(p0)
            .enumerate()
            .filter_map(|(k, (q, p0))| {
                let p0 = p0?;
                let (a1, a2) = g.haps.get(i)?.get(k).copied()?;
                let af = g.alt_freq(k);
                let share = |p: f64, a: bool| (p + (dose(a) - af) * q.effect).clamp(0.001, 0.999);
                Some(EventSpec {
                    id: format!("sQTL:{}:{}", q.gene_id, q.variant_id),
                    kind: EventKind::Sqtl,
                    tx: q.tx_id.clone(),
                    psi_h1: Some(share(p0.0, a1)),
                    psi_h2: Some(share(p0.1, a2)),
                    ..EventSpec::default()
                })
            })
            .collect()
    }

    /// Set sample `i`'s eQTL genes to their genotype allelic ratio (`genotype_eqtl` regime).
    pub fn apply_eqtl_ase(&self, i: usize, ase: &mut [GeneAseTruth]) {
        let Some(s) = self.samples.get(i) else {
            return;
        };
        for g in ase {
            if let Some(&(_, pi)) = s.cis.get(&g.gene_id) {
                g.pi_truth = pi;
                g.regime = AllelicRegime::GenotypeEqtl;
                g.is_skewed = (pi - 0.5).abs() > 0.08;
            }
        }
    }
}

/// Upper normal tail `P(Z > x)`: Taylor series of `Phi` below 3, the Mills-ratio continued fraction
/// above (Abramowitz & Stegun 26.2.11, 26.2.14); relative error well below `1e-9`.
fn normal_upper_tail(x: f64) -> f64 {
    if x < 0.0 {
        return 1.0 - normal_upper_tail(-x);
    }
    let pdf = (-0.5 * x * x).exp() / std::f64::consts::TAU.sqrt();
    if x < 3.0 {
        let (mut term, mut sum, mut n) = (x, x, 1.0);
        for _ in 0..200 {
            n += 2.0;
            term *= x * x / n;
            sum += term;
        }
        return 0.5 - pdf * sum;
    }
    let mut t = x;
    for k in (1..=100u32).rev() {
        t = x + f64::from(k) / t;
    }
    pdf / t
}

/// Winner's-curse corrected z of a QTL selected for `|z| >= c`: the mean of the significance-conditional
/// likelihood `phi(z - mu) / P(|Z + mu| >= c)` under a flat prior (Ghosh, Zou & Wright 2008 AJHG
/// 82:1064; conditional likelihood of Zhong & Prentice 2008 Biostatistics 9:621).
#[must_use]
pub fn winners_curse_z(z: f64, c: f64) -> f64 {
    let (mut num, mut den) = (0.0, 0.0);
    for j in 0..=800u32 {
        let mu = z - 10.0 + f64::from(j) * 0.025;
        let selected = normal_upper_tail(c - mu) + normal_upper_tail(c + mu);
        let w = (-0.5 * (z - mu).powi(2)).exp() / selected.max(1e-300);
        num += mu * w;
        den += w;
    }
    num / den
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cohort_model::{CohortDesign, plan_cohort_with_qtl};
    use crate::config::SimConfig;
    use crate::genome::build_synthetic_reference;

    fn eqtl(gene: &str, effect: f64) -> Qtl {
        Qtl {
            kind: QtlKind::Eqtl,
            gene_id: String::from(gene),
            variant_id: String::from("chr1_10_A_G"),
            effect,
            tx_id: None,
        }
    }

    #[test]
    fn normal_tail_and_winners_curse_correction() {
        for (x, q) in [
            (0.0, 0.5),
            (1.959_964, 0.025),
            (-1.0, 0.841_344_746),
            (5.0, 2.866_515_7e-7),
            (8.0, 6.220_960_6e-16),
        ] {
            assert!((normal_upper_tail(x) / q - 1.0).abs() < 1e-6, "{x}");
        }
        // Far above the threshold nothing changes; at the threshold the estimate shrinks hard.
        assert!((winners_curse_z(30.0, 5.0) - 30.0).abs() < 1e-6);
        let (at, above) = (winners_curse_z(5.2, 5.0), winners_curse_z(7.0, 5.0));
        assert!(
            at < 0.7 * 5.2 && at > 0.0 && above > at && above < 7.0,
            "{at} {above}"
        );
        assert!((winners_curse_z(-5.2, 5.0) + at).abs() < 1e-9);
    }

    #[test]
    fn eqtl_afc_scales_the_cohort_mean_and_sets_the_allelic_ratio() {
        let g = CohortGenotypes {
            panel_ids: vec![String::from("A"), String::from("B"), String::from("C")],
            qtls: vec![eqtl("GENE3", 1.0), eqtl("NOT_A_GENE", 1.0)],
            haps: vec![
                vec![(false, false); 2],
                vec![(false, true); 2],
                vec![(true, true); 2],
            ],
        };
        let fx = g.eqtl_effects();
        // e = (1+1)/2, (1+2)/2, (2+2)/2 over a cohort mean of 1.5; pi = e1 / (e1 + e2).
        for (s, (m, pi)) in fx
            .iter()
            .zip([(2.0 / 3.0, 0.5), (1.0, 1.0 / 3.0), (4.0 / 3.0, 0.5)])
        {
            let (lm, p) = s["GENE3"];
            assert!((lm.exp() - m).abs() < 1e-12 && (p - pi).abs() < 1e-12);
        }
        let cfg = SimConfig::default();
        let reference = build_synthetic_reference(&cfg);
        let design = CohortDesign {
            samples: 3,
            genotype_vcf: Some(std::path::PathBuf::from("unused.vcf")),
            genotype_samples: g.panel_ids.clone(),
            ..CohortDesign::default()
        };
        let plan = plan_cohort_with_qtl(&cfg, &design, &reference, None, Some(g)).expect("plan");
        let kept = plan.genotypes.as_ref().expect("genotypes");
        assert_eq!(kept.qtls.len(), 1, "eQTL of an unknown gene is dropped");
        assert_eq!(kept.haps[1], [(false, true)]);
        let gene = plan
            .genes
            .iter()
            .find(|x| x.gene_id == "GENE3")
            .expect("gene");
        let mut no_cis = plan.samples[2].clone();
        no_cis.cis.clear();
        let m = gene.mean_for(&plan.samples[2]) / gene.mean_for(&no_cis);
        assert!((m - 4.0 / 3.0).abs() < 1e-9, "hom alt mean x {m}");
    }
}
