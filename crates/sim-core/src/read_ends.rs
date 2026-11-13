//! Empirical long-read 5'/3' end loss per transcript-length bin (NanoSim-style, H13 gap 1).
//!
//! Each table holds 256 (5' loss, 3' loss) pairs in permille per transcript-length bin, drawn from
//! the primary transcriptome alignments of one TRAINING run (`scripts/cluster/simbench_fit_ends.py`):
//! ONT cDNA = SG-NEx `Hct116` cDNA rep1 run6, RNA004 = ONT `HG002` rep1, `HiFi` = `PacBio` Revio `HG002` FLNC.
//! Sampling one pair keeps the joint shape of both ends (full-length, 5'-truncated, 3'-truncated).

use rand::Rng;

use crate::config::{DrnaChemistry, ReadMode, SimConfig};

/// 256 (5' loss, 3' loss) permille pairs for each of the 8 transcript-length bins.
pub(crate) type EndTable = [[(u16, u16); 256]; 8];

/// Bin edges in transcript bases: `< 500, 500..1000, ..., >= 6000`.
const LEN_EDGES: [usize; 7] = [500, 1000, 1500, 2000, 3000, 4000, 6000];

include!("read_ends_tables.rs");

/// The fitted table for this platform, or `None` where none was fitted (short reads, RNA002).
pub(crate) const fn end_table(cfg: &SimConfig) -> Option<&'static EndTable> {
    match cfg.read_mode {
        ReadMode::OntCdna => Some(&ONT_CDNA_ENDS),
        ReadMode::OntDrna if matches!(cfg.drna_chemistry, DrnaChemistry::Rna004) => {
            Some(&RNA004_ENDS)
        }
        ReadMode::Hifi => Some(&HIFI_ENDS),
        _ => None,
    }
}

/// Draw `(5' loss, 3' loss)` as fractions of a transcript of `tx_len` bases.
pub(crate) fn sample_end_loss<R: Rng + ?Sized>(
    rng: &mut R,
    table: &EndTable,
    tx_len: usize,
) -> (f64, f64) {
    let bin = LEN_EDGES.iter().filter(|&&e| tx_len >= e).count();
    let (a, b) = table[bin][rng.gen_range(0..256)];
    (f64::from(a) / 1000.0, f64::from(b) / 1000.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;

    #[test]
    fn end_loss_comes_from_the_length_bin_and_stays_inside_the_transcript() {
        let mut t: EndTable = [[(0, 0); 256]; 8];
        t[2] = [(100, 50); 256];
        let mut rng = ChaCha8Rng::seed_from_u64(1);
        assert_eq!(sample_end_loss(&mut rng, &t, 1200), (0.1, 0.05));
        assert_eq!(sample_end_loss(&mut rng, &t, 400), (0.0, 0.0));
        for table in [&ONT_CDNA_ENDS, &RNA004_ENDS, &HIFI_ENDS] {
            for bin in table {
                assert!(bin.iter().all(|&(a, b)| a + b <= 1000), "losses overlap");
            }
        }
        let mut cfg = SimConfig::for_mode(ReadMode::OntDrna);
        assert!(end_table(&cfg).is_some());
        cfg.set_drna_chemistry(DrnaChemistry::Rna002);
        assert!(end_table(&cfg).is_none());
        assert!(end_table(&SimConfig::for_mode(ReadMode::Sr)).is_none());
    }
}
