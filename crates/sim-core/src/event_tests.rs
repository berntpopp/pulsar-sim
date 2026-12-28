//! One focused test per `[[event]]` kind: the simulated reads must show the effect.

use crate::cigar::{
    CigarOp, TruthAlignment, cigar_ref_span, extract_cigar_introns, verify_read_invariant,
};
use crate::config::SimConfig;
use crate::engine::{finalize_truth, plan_run, simulate_run, stream_run};
use crate::events::{EventKind, EventTruth, parse_events_toml};
use crate::expression::effective_length;
use crate::genome::{SpliceEventKind, Strand};
use crate::math::usize_to_f64;
use crate::read_gen::SimRunOutput;

fn cfg_with(events: &str, reads: usize) -> SimConfig {
    SimConfig {
        read_count: reads,
        event: parse_events_toml(events).expect("events toml"),
        ..SimConfig::default()
    }
}

fn sim(events: &str, reads: usize) -> SimRunOutput {
    simulate_run(&cfg_with(events, reads), None, None).expect("sim")
}

fn row<'a>(out: &'a SimRunOutput, id: &str) -> &'a EventTruth {
    out.event_truth
        .iter()
        .find(|r| r.event_id == id)
        .expect("event row")
}

fn frac(a: usize, b: usize) -> f64 {
    usize_to_f64(a) / usize_to_f64((a + b).max(1))
}

fn alns_of<'a>(
    out: &'a SimRunOutput,
    tx: &'a str,
) -> impl Iterator<Item = &'a TruthAlignment> + 'a {
    out.alignments.iter().filter(move |a| a.tx_id == tx)
}

fn has_intron(a: &TruthAlignment, intron: (usize, usize)) -> bool {
    extract_cigar_introns(a.pos_0b, &a.cigar).contains(&intron)
}

/// Read base aligned to reference position `pos` (`None` if not covered by an `M` block).
fn read_base_at(a: &TruthAlignment, pos: usize) -> Option<u8> {
    let (mut r, mut q) = (a.pos_0b, 0usize);
    for &op in &a.cigar {
        match op {
            CigarOp::M(n) if (r..r + n).contains(&pos) => return a.seq.get(q + pos - r).copied(),
            CigarOp::M(n) => (r, q) = (r + n, q + n),
            CigarOp::I(n) | CigarOp::S(n) => q += n,
            CigarOp::D(n) | CigarOp::N(n) => r += n,
        }
    }
    None
}

#[test]
fn exon_skip_reads_carry_skip_junction_at_configured_psi() {
    let cfg = cfg_with(
        "[[event]]\nid = \"SK\"\nkind = \"exon_skip\"\ngene = \"GENE3\"\nexon = 2\npsi = 0.4\n",
        6000,
    );
    let out = simulate_run(&cfg, None, None).expect("sim");
    let r = row(&out, "SK");
    // `psi` is a molecule fraction; short-read fragments are drawn proportional to effective length.
    let eff = |id: &str| {
        let tx = out.reference.transcripts.iter().find(|t| t.tx_id == id);
        effective_length(tx.expect("tx"), &cfg)
    };
    let (ls, lp) = (0.4 * eff("GENE3.1.SK"), 0.6 * eff("GENE3.1"));
    let want = ls / (ls + lp);
    let share = r.expected_obs_share.expect("expected_obs_share");
    assert!(
        (share - want).abs() < 0.05,
        "expected_obs_share {share} vs {want}"
    );
    let parent = out
        .truth_reads
        .iter()
        .filter(|t| t.tx_id == "GENE3.1")
        .count();
    let event = out
        .truth_reads
        .iter()
        .filter(|t| t.tx_id == "GENE3.1.SK")
        .count();
    assert!(
        (frac(event, parent) - want).abs() < 0.05,
        "fragment fraction {} vs {want}",
        frac(event, parent)
    );
    assert_eq!((r.start_0b, r.end_0b), (9_800, 10_040));
    assert!(alns_of(&out, "GENE3.1.SK").any(|a| has_intron(a, (9_460, 10_450))));
    assert_eq!(r.obs_mols.0 + r.obs_mols.1, event);
}

#[test]
fn intron_retention_reads_cover_the_intron_unspliced() {
    let out = sim(
        "[[event]]\nid = \"RI\"\nkind = \"intron_retention\"\ngene = \"GENE4\"\nintron = 1\npsi = 0.5\n",
        4000,
    );
    let ri: Vec<_> = alns_of(&out, "GENE4.1.RI").collect();
    assert!(ri.len() > 3);
    assert!(ri.iter().all(|a| !has_intron(a, (760, 1_100))));
    assert!(
        ri.iter().any(|a| read_base_at(a, 900).is_some()),
        "intron body is sequenced"
    );
}

#[test]
fn alt_5ss_on_minus_strand_shifts_the_donor() {
    let out = sim(
        "[[event]]\nid = \"A5\"\nkind = \"alt_ss\"\ngene = \"GENE5\"\nintron = 1\nsite = \"a5ss\"\nshift = 12\npsi = 0.5\n",
        4000,
    );
    let r = row(&out, "A5");
    assert_eq!((r.start_0b, r.end_0b), (6_510, 6_888));
    assert!(alns_of(&out, "GENE5.1.A5").any(|a| has_intron(a, (6_510, 6_888))));
    assert!(
        out.reference
            .transcripts
            .iter()
            .any(|t| t.event_kind == SpliceEventKind::Alt5SS)
    );
}

#[test]
fn pseudoexon_is_haplotype_specific_and_depletes_its_allele() {
    let out = sim(
        "[[event]]\nid = \"PE\"\nkind = \"pseudoexon\"\ngene = \"GENE6\"\nhaplotype = 1\npsi = 0.8\nnmd_escape = 0.3\n",
        8000,
    );
    let r = row(&out, "PE");
    let (ps, pe_end) = (r.start_0b, r.end_0b);
    assert!((30..=350).contains(&(pe_end - ps)), "pseudoexon length");
    let pe: Vec<_> = alns_of(&out, "GENE6.1.PE").collect();
    assert!(!pe.is_empty() && pe.iter().all(|a| a.hp == 1), "psi_h2 = 0");
    assert!(
        pe.iter().any(|a| extract_cigar_introns(a.pos_0b, &a.cigar)
            .iter()
            .any(|i| i.1 == ps)),
        "reads splice into the placed pseudoexon"
    );
    let v = out
        .variants
        .iter()
        .find(|v| v.event_id.as_deref() == Some("PE"))
        .expect("causal");
    let site = [ps - 2, ps - 1, pe_end, pe_end + 1];
    assert!(
        v.h1_alt && !v.h2_alt && site.contains(&v.pos_0b),
        "SNV in a splice dinucleotide"
    );
    // Carrier haplotype: canonical AG before and GT after the pseudoexon (GENE6 is + strand).
    let chrom = out.reference.chrom_seq(&r.chrom).expect("chrom");
    let mut h1 = chrom[ps - 2..pe_end + 2].to_vec();
    h1[v.pos_0b - (ps - 2)] = v.alt_bases[0];
    assert_eq!((&h1[..2], &h1[h1.len() - 2..]), (&b"AG"[..], &b"GT"[..]));
    // H1 survival 0.2 + 0.8 * 0.3 = 0.44 vs H2 1.0 -> expected H1 share 0.306.
    let h1 = frac(r.gene_mols.0, r.gene_mols.1);
    assert!((h1 - 0.44 / 1.44).abs() < 0.06, "gene H1 share {h1}");
}

#[test]
fn homozygous_pseudoexon_puts_the_causal_variant_on_both_haplotypes() {
    let out = sim(
        "[[event]]\nid = \"PE\"\nkind = \"pseudoexon\"\ngene = \"GENE6\"\nhaplotype = 1\npsi_h1 = 0.5\npsi_h2 = 0.5\n",
        4000,
    );
    let v = out
        .variants
        .iter()
        .find(|v| v.event_id.as_deref() == Some("PE"))
        .expect("causal");
    assert!(
        v.h1_alt && v.h2_alt,
        "psi on both haplotypes needs a homozygous variant"
    );
    let pe: Vec<_> = alns_of(&out, "GENE6.1.PE").collect();
    assert!(pe.iter().any(|a| a.hp == 1) && pe.iter().any(|a| a.hp == 2));
}

#[test]
fn sqtl_sets_haplotype_specific_isoform_usage() {
    let ev = "[[event]]\nid = \"SK6\"\nkind = \"exon_skip\"\ngene = \"GENE6\"\nexon = 3\npsi = 0.5\n\n\
              [[event]]\nid = \"Q\"\nkind = \"sqtl\"\ntx = \"GENE6.1\"\npsi_h1 = 0.9\npsi_h2 = 0.1\n";
    let out = sim(ev, 8000);
    let r = row(&out, "Q");
    let u1 = usize_to_f64(r.obs_mols.0) / usize_to_f64(r.gene_mols.0);
    let u2 = usize_to_f64(r.obs_mols.1) / usize_to_f64(r.gene_mols.1);
    assert!(
        (u1 - 0.9).abs() < 0.06 && (u2 - 0.1).abs() < 0.06,
        "usage {u1} {u2}"
    );
}

#[test]
fn ptc_nmd_alt_allele_fraction_matches_escape_ratio() {
    // Log-normal baseline TPM can leave GENE3 nearly silent; pin all expression to it.
    let cfg = cfg_with(
        "[[event]]\nid = \"PTC\"\nkind = \"ptc_nmd\"\ngene = \"GENE3\"\nhaplotype = 1\nnmd_escape = 0.25\n",
        6000,
    );
    let tpm = std::collections::HashMap::from([(String::from("GENE3"), 1e6)]);
    let plan = plan_run(&cfg, None, None, Some(&tpm)).expect("plan");
    let mut out = SimRunOutput::empty(&plan);
    let tally = stream_run(&cfg, &plan, |chunk| {
        out.extend_from_chunk(chunk);
        Ok(())
    })
    .expect("stream");
    out.set_truth(finalize_truth(&cfg, &plan, &tally));
    let r = row(&out, "PTC");
    let expected = 0.25 / 1.25;
    assert!((r.expected_aaf.expect("aaf") - expected).abs() < 1e-6);
    assert!(r.obs_mols.0 + r.obs_mols.1 >= 2000);
    assert!((frac(r.obs_mols.0, r.obs_mols.1) - expected).abs() < 0.03);
    let v = out
        .variants
        .iter()
        .find(|v| v.event_id.as_deref() == Some("PTC"))
        .expect("ptc");
    let bases: Vec<u8> = out
        .alignments
        .iter()
        .filter_map(|a| read_base_at(a, v.pos_0b))
        .collect();
    let alt = bases
        .iter()
        .map(|&b| usize::from(b == v.alt_bases[0]))
        .sum::<usize>();
    let read_aaf = usize_to_f64(alt) / usize_to_f64(bases.len());
    assert!(
        bases.len() > 500 && (read_aaf - expected).abs() < 0.05,
        "read AAF {read_aaf}"
    );
    // Lindeboom rule: a PTC in the last exon escapes NMD (r = 1 -> AAF 0.5).
    let cfg = cfg_with(
        "[[event]]\nid = \"LAST\"\nkind = \"ptc_nmd\"\ngene = \"GENE3\"\npos = 11300\n",
        100,
    );
    let plan = plan_run(&cfg, None, None, None).expect("plan");
    let last = &plan.events.truth[0];
    assert!(last.params.contains("nmd_targets=0/1"));
    assert!((last.expected_aaf.expect("aaf") - 0.5).abs() < 1e-6);
}

#[test]
fn allelic_imbalance_and_monoallelic_shift_gene_haplotype_shares() {
    let ev = "[[event]]\nid = \"AI\"\nkind = \"allelic_imbalance\"\ngene = \"GENE4\"\naaf = 0.2\n\n\
              [[event]]\nid = \"MONO\"\nkind = \"monoallelic\"\ngene = \"GENE5\"\nhaplotype = 2\n";
    let out = sim(ev, 6000);
    let ai = row(&out, "AI");
    assert!((frac(ai.gene_mols.0, ai.gene_mols.1) - 0.2).abs() < 0.05);
    let mono = row(&out, "MONO");
    let leak = mono.expected_aaf.expect("leak");
    assert!(leak < 0.1 && frac(mono.gene_mols.1, mono.gene_mols.0) < 0.1);
    let ase = out
        .ase_truth
        .iter()
        .find(|g| g.gene_id == "GENE5")
        .expect("ase");
    assert!((ase.pi_truth - (1.0 - leak)).abs() < 1e-9);
}

#[test]
fn dog_reads_lie_downstream_of_tes_on_gene_strand_with_decay() {
    let ev = "[[event]]\nid = \"DOG\"\nkind = \"readthrough_dog\"\ngene = \"GENE3\"\nfraction = 0.2\ndecay_len = 1500\n\n\
              [[event]]\nid = \"DOGM\"\nkind = \"readthrough_dog\"\ngene = \"GENE5\"\nfraction = 0.2\n";
    let out = sim(ev, 8000);
    let plus: Vec<_> = alns_of(&out, "GENE3.1.DOG").collect();
    assert!(plus.len() > 100);
    assert!(
        plus.iter()
            .all(|a| a.pos_0b >= 11_460 && a.xs_strand == Strand::Plus)
    );
    // dUTP R1 is antisense to a + strand DoG transcript, up to the default 1% leakage.
    let r1: Vec<_> = plus.iter().filter(|a| a.flag & 0x40 != 0).collect();
    let sense = r1.iter().filter(|a| a.flag & 0x10 == 0).count();
    assert!(sense * 20 <= r1.len(), "R1 sense {sense}/{}", r1.len());
    let ext = out.dog_truth[0].extension_len;
    let near = plus
        .iter()
        .filter(|a| a.pos_0b < 11_460 + ext.div_euclid(2))
        .count();
    assert!(
        near > 2 * (plus.len() - near),
        "coverage decays away from the TES"
    );
    let minus = &out.dog_truth[1];
    assert!(
        minus.decay_len >= 4_000.0
            && minus.tes_0b == 5_000
            && minus.molecules.0 + minus.molecules.1 > 0
    );
    for a in alns_of(&out, "GENE5.1.DOGM") {
        assert!(a.pos_0b + cigar_ref_span(&a.cigar) <= 5_000 && a.xs_strand == Strand::Minus);
    }
}

#[test]
fn readthrough_chimera_reads_carry_cross_gene_junction() {
    let out = sim(
        "[[event]]\nid = \"RT\"\nkind = \"readthrough_chimera\"\ngene = \"GENE4\"\nfraction = 0.05\n",
        6000,
    );
    let r = row(&out, "RT");
    assert!(r.params.contains("downstream_gene=GENE6"));
    let junction = (2_010, 10_200);
    let hits: Vec<_> = alns_of(&out, "GENE4.1.RT")
        .filter(|a| has_intron(a, junction))
        .collect();
    assert!(hits.len() > 3);
    let seq = out.reference.chrom_seq("chr2").expect("chr2");
    for a in hits {
        verify_read_invariant(a, seq).expect("invariant");
    }
    let j = out
        .junction_truth
        .iter()
        .find(|j| (j.intron_start_0b, j.intron_end_0b) == junction)
        .expect("junction row");
    assert!(j.event_kind == SpliceEventKind::ReadthroughChimera && j.read_count > 0);
}

#[test]
fn events_are_deterministic_roundtrip_and_validated() {
    let ev = "[[event]]\nid = \"SK\"\nkind = \"exon_skip\"\ngene = \"GENE3\"\nexon = 2\npsi = 0.3\n\n\
              [[event]]\nid = \"PTC\"\nkind = \"ptc_nmd\"\ngene = \"GENE4\"\n\n\
              [[event]]\nid = \"DOG\"\nkind = \"readthrough_dog\"\ngene = \"GENE6\"\n";
    let cfg = cfg_with(ev, 1500);
    let cfg8 = SimConfig {
        threads: 8,
        ..cfg.clone()
    };
    assert_eq!(
        simulate_run(&cfg, None, None).expect("t1"),
        simulate_run(&cfg8, None, None).expect("t8")
    );
    let toml_s = cfg.to_toml_string().expect("toml");
    assert_eq!(
        SimConfig::from_toml_str(&toml_s).expect("parse").event,
        cfg.event
    );
    assert!(
        parse_events_toml(
            "[[event]]\nid = \"X\"\nkind = \"exon_skip\"\n[[event]]\nid = \"X\"\nkind = \"sqtl\"\n"
        )
        .is_err()
    );
    let missing = cfg_with(
        "[[event]]\nid = \"M\"\nkind = \"exon_skip\"\ngene = \"NOPE\"\nexon = 2\n",
        10,
    );
    assert!(plan_run(&missing, None, None, None).is_err());
    assert_eq!(EventKind::ReadthroughDog.as_str(), "readthrough_dog");
}

#[test]
fn version_less_gene_ids_match_versioned_annotation() {
    let cfg = cfg_with(
        "[[event]]\nid = \"V\"\nkind = \"exon_skip\"\ngene = \"GENE3\"\nexon = 2\npsi = 0.4\n",
        200,
    );
    let mut reference = crate::genome::build_synthetic_reference(&cfg);
    for t in &mut reference.transcripts {
        t.gene_id.push_str(".7");
    }
    let out = simulate_run(&cfg, Some(reference), None).expect("versioned ids resolve");
    assert_eq!(row(&out, "V").gene_id, "GENE3.7");
}

#[test]
fn explicit_alt_equal_to_ref_is_rejected() {
    let reference = crate::genome::build_synthetic_reference(&SimConfig::default());
    let g1 = reference
        .transcripts
        .iter()
        .find(|t| t.tx_id == "GENE1.1")
        .expect("GENE1.1");
    let pos_0b = g1.exons[0].start_0b + 20;
    let ref_b = char::from(reference.chrom_seq(&g1.chrom).expect("chrom")[pos_0b]);
    let cfg = cfg_with(
        &format!(
            "[[event]]\nid = \"NOOP\"\nkind = \"ptc_nmd\"\ngene = \"GENE1\"\npos = {}\nalt = \"{ref_b}\"\n",
            pos_0b + 1
        ),
        10,
    );
    let err = plan_run(&cfg, Some(reference), None, None).unwrap_err();
    assert!(err.to_string().contains("equals reference"), "{err}");
}
