//! Aligner-facing annotation that is not the truth (`aligner_gtf_hide_fraction`).
//!
//! A real aligner never gets the complete transcriptome: some isoforms in the sample are absent from
//! any annotation. Following the SQANTI-SIM design (Mestre-Tomás et al. 2023, `10.1186/s13059-023-03127-0`;
//! paper only), `aligner.gtf` keeps the annotated isoforms minus a seeded fraction of multi-exon ones,
//! and never contains event-derived or unannotated isoforms. Truth junctions are then classed like
//! SQANTI's FSM / NIC / NNC split: in `aligner.gtf`, novel in catalog (both splice sites are sites of
//! annotated introns), or novel not in catalog.

use std::collections::HashSet;

use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

use crate::config::derive_rng_seed;
use crate::genome::Transcript;

/// Whether `tx` is an annotated multi-exon isoform hidden from `aligner.gtf`. The draw is keyed by
/// the transcript id (not its index), so every cohort sample and fork hides the same isoforms.
#[must_use]
pub fn is_hidden(tx: &Transcript, fraction: f64, seed: u64) -> bool {
    tx.is_annotated
        && tx.exons.len() >= 2
        && fraction > 0.0
        && ChaCha8Rng::from_seed(derive_rng_seed(seed, "aligner_gtf", &tx.tx_id, 0)).r#gen::<f64>()
            < fraction
}

/// Whether `tx` is written to `aligner.gtf`.
#[must_use]
pub fn in_aligner_gtf(tx: &Transcript, fraction: f64, seed: u64) -> bool {
    tx.is_annotated && !is_hidden(tx, fraction, seed)
}

/// Introns and splice sites of `aligner.gtf`, by coordinate (strand-agnostic, as an aligner sees them).
#[derive(Debug, Default)]
pub struct KnownSplicing {
    introns: HashSet<(String, usize, usize)>,
    starts: HashSet<(String, usize)>,
    ends: HashSet<(String, usize)>,
}

impl KnownSplicing {
    /// Collect the introns of every transcript in `txs`.
    #[must_use]
    pub fn from_transcripts<'a>(txs: impl IntoIterator<Item = &'a Transcript>) -> Self {
        let mut k = Self::default();
        for t in txs {
            for (s, e) in t.introns() {
                k.introns.insert((t.chrom.clone(), s, e));
                k.starts.insert((t.chrom.clone(), s));
                k.ends.insert((t.chrom.clone(), e));
            }
        }
        k
    }

    /// Whether intron `[s, e)` on `chrom` is annotated.
    #[must_use]
    pub fn has_intron(&self, chrom: &str, s: usize, e: usize) -> bool {
        self.introns.contains(&(String::from(chrom), s, e))
    }

    /// `annotated`, `novel_in_catalog` (both sites known), or `novel_not_in_catalog`.
    #[must_use]
    pub fn novelty(&self, chrom: &str, s: usize, e: usize) -> &'static str {
        let c = String::from(chrom);
        if self.has_intron(chrom, s, e) {
            "annotated"
        } else if self.starts.contains(&(c.clone(), s)) && self.ends.contains(&(c, e)) {
            "novel_in_catalog"
        } else {
            "novel_not_in_catalog"
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::genome::{Exon, SpliceEventKind, Strand};

    fn tx(id: &str, exons: &[(usize, usize)], annotated: bool) -> Transcript {
        Transcript {
            tx_id: String::from(id),
            gene_id: String::from("G"),
            chrom: String::from("c"),
            strand: Strand::Plus,
            exons: exons
                .iter()
                .map(|&(start_0b, end_0b)| Exon { start_0b, end_0b })
                .collect(),
            event_kind: SpliceEventKind::Annotated,
            baseline_psi: 1.0,
            psi_h1: 1.0,
            psi_h2: 1.0,
            nmd_survival: 1.0,
            hap_survival: (1.0, 1.0),
            is_annotated: annotated,
        }
    }

    #[test]
    fn hides_a_seeded_fraction_of_annotated_multi_exon_isoforms_only() {
        let txs: Vec<Transcript> = (0..2_000)
            .map(|i| tx(&format!("T{i}"), &[(0, 10), (100, 110)], true))
            .collect();
        let hidden = txs.iter().filter(|t| is_hidden(t, 0.1, 42)).count();
        assert!(
            (150..250).contains(&hidden),
            "{hidden} of 2000 hidden at 0.1"
        );
        let again = txs.iter().filter(|t| is_hidden(t, 0.1, 42)).count();
        assert_eq!(hidden, again, "deterministic");
        assert_ne!(
            hidden,
            txs.iter().filter(|t| is_hidden(t, 0.1, 7)).count(),
            "seeded"
        );
        assert!(!txs.iter().any(|t| is_hidden(t, 0.0, 42)), "0 hides none");
        let mono = tx("M", &[(0, 10)], true);
        let event = tx("E", &[(0, 10), (100, 110)], false);
        assert!(!is_hidden(&mono, 1.0, 42) && in_aligner_gtf(&mono, 1.0, 42));
        assert!(
            !in_aligner_gtf(&event, 0.0, 42),
            "event isoforms never in aligner.gtf"
        );
        assert!(!in_aligner_gtf(&txs[0], 1.0, 42));
    }

    #[test]
    fn junction_novelty_classes() {
        let k = KnownSplicing::from_transcripts(&[
            tx("A", &[(0, 10), (100, 110), (200, 210)], true),
            tx("B", &[(0, 10), (150, 160)], true),
        ]);
        assert_eq!(k.novelty("c", 10, 100), "annotated");
        assert_eq!(k.novelty("c", 10, 200), "novel_in_catalog"); // skip of A's middle exon
        assert_eq!(k.novelty("c", 110, 150), "novel_in_catalog"); // A donor + B acceptor
        assert_eq!(k.novelty("c", 110, 170), "novel_not_in_catalog");
        assert_eq!(k.novelty("d", 10, 100), "novel_not_in_catalog");
    }
}
