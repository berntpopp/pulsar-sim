//! Unit tests for `engine`.

use super::*;
use crate::cigar::verify_read_invariant;

#[test]
fn reads_inside_large_insertions_are_redrawn_not_fatal() {
    let mut cfg = SimConfig::for_mode(ReadMode::Sr);
    cfg.read_count = 3000;
    cfg.read_len = 50;
    cfg.frag_len_mean = 120.0;
    cfg.frag_len_sd = 10.0;
    let reference = build_synthetic_reference(&cfg);
    let tx = reference
        .transcripts
        .iter()
        .max_by_key(|t| t.exons.iter().map(|e| e.len()).max())
        .expect("tx");
    let exon = tx.exons.iter().max_by_key(|e| e.len()).expect("exon");
    let pos = exon.start_0b + (exon.len() >> 1);
    let seq = reference.chrom_seq(&tx.chrom).expect("chrom");
    let mut alt = vec![seq[pos]];
    alt.extend(std::iter::repeat_n(b'C', 400));
    let ins = PhasedVariant {
        chrom: tx.chrom.clone(),
        pos_0b: pos,
        ref_bases: vec![seq[pos]],
        alt_bases: alt,
        h1_alt: true,
        h2_alt: true,
        phase_set: 1,
        event_id: None,
    };
    let out = simulate_run(&cfg, Some(reference), Some(vec![ins])).expect("no abort");
    assert_eq!(out.truth_reads.len(), 3000);
    for aln in &out.alignments {
        let chrom = out.reference.chrom_seq(&aln.chrom).expect("chrom");
        verify_read_invariant(aln, chrom).expect("invariant");
    }
}
