//! Synthetic `SMN1`/`SMN2` paralog reference and cohort copy-number (`0..=4`) model.
//!
//! Models the 5q13 inverted duplication: Exon 1–6 and Introns 1–6 are 100% identical between
//! `SMN1` and `SMN2`; `SMN2` carries the `c.840C>T` transition at `+6 bp` into the 54 bp Exon 7
//! (driving 85% Exon-7 skipping) plus one Exon-8 paralog SNV, and Intron 4 carries a cryptic `+30 bp`
//! `GT` donor site for aberrant-splicing outlier tests.

use std::collections::BTreeMap;

use rand::Rng;
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;

use crate::cohort_model::CohortGene;
use crate::config::{ScenarioPreset, SimConfig, derive_rng_seed};
use crate::genome::{Chrom, Exon, ReferenceData, SpliceEventKind, Strand, Transcript};
use crate::math::usize_to_f64;

const EXON_LENS: [usize; 8] = [180, 150, 200, 160, 140, 180, 54, 240];
const INTRON_LENS: [usize; 7] = [1200, 1400, 1300, 1500, 1100, 1600, 1200];

/// Build the deterministic `SMN1`/`SMN2` (`chr5`) + background (`chr1`) reference.
pub(crate) fn build_smn_reference(cfg: &SimConfig) -> ReferenceData {
    let mut rng = ChaCha8Rng::from_seed(derive_rng_seed(cfg.seed, "smn_genome", &cfg.sample_id, 0));
    let (chr5, mut txs) = build_chr5_paralogs(&mut rng);
    let (chr1, bg_txs) = build_chr1_background(&mut rng);
    txs.extend(bg_txs);
    ReferenceData {
        chroms: vec![
            Chrom {
                name: String::from("chr5"),
                seq: chr5,
            },
            Chrom {
                name: String::from("chr1"),
                seq: chr1,
            },
        ],
        transcripts: txs,
        cds: BTreeMap::new(),
    }
}

fn build_chr5_paralogs<R: Rng + ?Sized>(rng: &mut R) -> (Vec<u8>, Vec<Transcript>) {
    let (mut smn1_dna, rel_exons) = build_smn_locus(rng);
    let c840 = rel_exons[6].start_0b + 5; // +6 bp (1-based) into 54 bp Exon 7
    let e8_snp = rel_exons[7].start_0b + 100;
    smn1_dna[c840] = b'C';
    smn1_dna[e8_snp] = b'G';
    let mut smn2_dna = smn1_dna.clone();
    smn2_dna[c840] = b'T';
    smn2_dna[e8_snp] = b'A';

    let mut chr5 = rand_dna(rng, 1_000);
    let off1 = chr5.len();
    chr5.extend_from_slice(&smn1_dna);
    chr5.extend_from_slice(&rand_dna(rng, 4_000));
    let off2 = chr5.len();
    chr5.extend_from_slice(&smn2_dna);
    chr5.extend_from_slice(&rand_dna(rng, 1_000));

    let smn1_ex = shift_exons(&rel_exons, off1);
    let smn2_ex = shift_exons(&rel_exons, off2);
    let mut smn2_skip = smn2_ex.clone();
    smn2_skip.remove(6);
    let txs = vec![
        tx(
            ("SMN1.1", "SMN1", "chr5"),
            smn1_ex,
            1.0,
            SpliceEventKind::Annotated,
        ),
        tx(
            ("SMN2.1", "SMN2", "chr5"),
            smn2_ex,
            0.15,
            SpliceEventKind::Annotated,
        ),
        tx(
            ("SMN2.E7skip", "SMN2", "chr5"),
            smn2_skip,
            0.85,
            SpliceEventKind::ExonSkip,
        ),
    ];
    (chr5, txs)
}

fn build_chr1_background<R: Rng + ?Sized>(rng: &mut R) -> (Vec<u8>, Vec<Transcript>) {
    let mut chr1 = rand_dna(rng, 16_000);
    let mut txs = Vec::new();
    for (i, base) in [400usize, 4_400, 8_400, 12_400].into_iter().enumerate() {
        let ex: Vec<Exon> = [0, 600, 1_250, 1_900]
            .into_iter()
            .map(|d| Exon {
                start_0b: base + d,
                end_0b: base + d + 240,
            })
            .collect();
        for w in ex.windows(2) {
            stamp_gt_ag(&mut chr1, w[0].end_0b, w[1].start_0b);
        }
        let g = format!("BG{}", i + 1);
        txs.push(tx(
            (&format!("{g}.1"), &g, "chr1"),
            ex,
            1.0,
            SpliceEventKind::Annotated,
        ));
    }
    (chr1, txs)
}

fn shift_exons(rel: &[Exon], off: usize) -> Vec<Exon> {
    rel.iter()
        .map(|e| Exon {
            start_0b: e.start_0b + off,
            end_0b: e.end_0b + off,
        })
        .collect()
}

/// Apply deterministic `SMN2` copy-number (`0..=4`) scaling across cohort samples when running
/// [`ScenarioPreset::Smn1Smn2`].
pub(crate) fn apply_cohort_cn(cfg: &SimConfig, genes: &[CohortGene], lambda: &mut [Vec<f64>]) {
    if cfg.scenario != Some(ScenarioPreset::Smn1Smn2) {
        return;
    }
    let Some(smn2_idx) = genes.iter().position(|g| g.gene_id == "SMN2") else {
        return;
    };
    for (i, row) in lambda.iter_mut().enumerate() {
        if let Some(slot) = row.get_mut(smn2_idx) {
            *slot *= usize_to_f64(i % 5) / 2.0;
        }
    }
}

fn build_smn_locus<R: Rng + ?Sized>(rng: &mut R) -> (Vec<u8>, Vec<Exon>) {
    let mut dna = Vec::new();
    let mut exons = Vec::new();
    for (i, &el) in EXON_LENS.iter().enumerate() {
        let s = dna.len();
        dna.extend_from_slice(&rand_dna(rng, el));
        exons.push(Exon {
            start_0b: s,
            end_0b: s + el,
        });
        if let Some(&il) = INTRON_LENS.get(i) {
            let is = dna.len();
            dna.extend_from_slice(&rand_dna(rng, il));
            stamp_gt_ag(&mut dna, is, is + il);
            if i == 3 && il > 60 {
                // Cryptic 5' donor at +30 bp in Intron 4 (Phase 0 ID-10 CASE_05/06).
                dna[is + 30] = b'G';
                dna[is + 31] = b'T';
            }
        }
    }
    (dna, exons)
}

fn stamp_gt_ag(seq: &mut [u8], s: usize, e: usize) {
    seq[s] = b'G';
    seq[s + 1] = b'T';
    seq[e - 2] = b'A';
    seq[e - 1] = b'G';
}

fn rand_dna<R: Rng + ?Sized>(rng: &mut R, n: usize) -> Vec<u8> {
    const B: &[u8; 4] = b"ACGT";
    (0..n).map(|_| B[rng.gen_range(0..4)]).collect()
}

fn tx(
    (tx_id, gene_id, chrom): (&str, &str, &str),
    exons: Vec<Exon>,
    psi: f64,
    event_kind: SpliceEventKind,
) -> Transcript {
    Transcript {
        tx_id: String::from(tx_id),
        gene_id: String::from(gene_id),
        chrom: String::from(chrom),
        strand: Strand::Plus,
        exons,
        event_kind,
        baseline_psi: psi,
        psi_h1: psi,
        psi_h2: psi,
        nmd_survival: 1.0,
        hap_survival: (1.0, 1.0),
        is_annotated: true,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn smn1_smn2_has_identical_e1_to_e6_and_c840_e7_skip() {
        let cfg = SimConfig::for_scenario(ScenarioPreset::Smn1Smn2);
        let r = build_smn_reference(&cfg);
        let seq = r.chrom_seq("chr5").expect("chr5");
        let s1 = r
            .transcripts
            .iter()
            .find(|t| t.tx_id == "SMN1.1")
            .expect("s1");
        let s2 = r
            .transcripts
            .iter()
            .find(|t| t.tx_id == "SMN2.1")
            .expect("s2");
        let skip = r
            .transcripts
            .iter()
            .find(|t| t.tx_id == "SMN2.E7skip")
            .expect("skip");
        let span1 = &seq[s1.exons[0].start_0b..s1.exons[6].start_0b];
        let span2 = &seq[s2.exons[0].start_0b..s2.exons[6].start_0b];
        assert_eq!(
            span1, span2,
            "Exons 1-6 and Introns 1-6 must be 100% identical"
        );
        assert_eq!(s1.exons[6].len(), 54);
        assert_eq!(seq[s1.exons[6].start_0b + 5], b'C');
        assert_eq!(seq[s2.exons[6].start_0b + 5], b'T');
        assert!((skip.baseline_psi - 0.85).abs() < 1e-12);
        assert!((s2.baseline_psi - 0.15).abs() < 1e-12);
        assert_eq!(skip.exons.len(), 7);
        // Verify presets/smn1_smn2.toml parses cleanly and cohort CN spans 0..=4.
        let toml_path =
            std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../presets/smn1_smn2.toml");
        let raw = std::fs::read_to_string(&toml_path).expect("preset toml");
        let parsed = SimConfig::from_toml_str(&raw).expect("valid preset");
        assert_eq!(parsed.scenario, Some(ScenarioPreset::Smn1Smn2));
        let design = crate::cohort_model::CohortDesign {
            samples: 5,
            cases: 1,
            depth: 2_000.0,
            latent_factors: 1,
            ..crate::cohort_model::CohortDesign::default()
        };
        let cohort = crate::cohort_model::plan_cohort(&parsed, &design, &r, None).expect("cohort");
        let smn2_idx = cohort
            .genes
            .iter()
            .position(|g| g.gene_id == "SMN2")
            .expect("SMN2");
        assert!(cohort.lambda[0][smn2_idx].abs() < 1e-12, "CN=0 must be 0");
        assert!(cohort.lambda[4][smn2_idx] > 0.0, "CN=4 must be expressed");
    }
}
