use super::*;
use crate::config::ReadMode;
use crate::engine::{finalize_truth, plan_run, stream_run};
use crate::events::{EventKind, apply_events};
use crate::expression::TpmTable;
use crate::genome::Chrom;
use crate::math::usize_to_f64;

const LEN: usize = 1_500;
/// Plus-strand gene: E1 `ATG AAA x20` (63 bp), E2 `AAA x30`, E3 `AAA x10 TAA C...` (normal stop).
const E: [(usize, usize); 3] = [(100, 163), (563, 653), (1_053, 1_353)];
/// Poison exon in intron 1 starting with an in-frame `TAA` (64 bp, PTC 63 nt into the copy).
const P: (usize, usize) = (300, 364);
/// In-frame 63 bp exon without a stop in intron 2: inclusion creates no PTC.
const Q: (usize, usize) = (800, 863);

fn plus_seq() -> Vec<u8> {
    let mut s = vec![b'C'; LEN];
    let mut put = |at: usize, bases: &[u8]| s[at..at + bases.len()].copy_from_slice(bases);
    put(E[0].0, &[b"ATG".as_slice(), &b"AAA".repeat(20)].concat());
    put(E[1].0, &b"AAA".repeat(30));
    put(E[2].0, &[b"AAA".repeat(10), b"TAA".to_vec()].concat());
    put(P.0, b"TAA");
    put(Q.0, &b"AAA".repeat(21));
    s
}

fn exon(iv: (usize, usize), minus: bool) -> Exon {
    if minus {
        Exon {
            start_0b: LEN - iv.1,
            end_0b: LEN - iv.0,
        }
    } else {
        Exon {
            start_0b: iv.0,
            end_0b: iv.1,
        }
    }
}

fn tx(id: &str, gene: &str, ivs: &[(usize, usize)], minus: bool) -> Transcript {
    let mut exons: Vec<Exon> = ivs.iter().map(|&iv| exon(iv, minus)).collect();
    exons.sort_by_key(|e| e.start_0b);
    Transcript {
        tx_id: String::from(id),
        gene_id: String::from(gene),
        chrom: String::from(if minus { "m" } else { "c" }),
        strand: if minus { Strand::Minus } else { Strand::Plus },
        exons,
        event_kind: SpliceEventKind::Annotated,
        baseline_psi: 1.0,
        psi_h1: 1.0,
        psi_h2: 1.0,
        nmd_survival: 1.0,
        hap_survival: (1.0, 1.0),
        is_annotated: true,
    }
}

/// Gene `A` on `c` (+) with an annotated poison isoform `A.2`, mirror gene `M` on `m` (-).
fn reference() -> ReferenceData {
    let plus = plus_seq();
    let minus: Vec<u8> = plus
        .iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'T' => b'A',
            b'C' => b'G',
            _ => b'C',
        })
        .collect();
    ReferenceData {
        cds: std::collections::BTreeMap::new(),
        chroms: vec![
            Chrom {
                name: String::from("c"),
                seq: plus,
            },
            Chrom {
                name: String::from("m"),
                seq: minus,
            },
        ],
        transcripts: vec![
            tx("A.1", "A", &E, false),
            tx("A.2", "A", &[E[0], P, E[1], E[2]], false),
            tx("M.1", "M", &E, true),
        ],
    }
}

fn spec(extra: &str) -> EventSpec {
    let raw = format!("[[event]]\nid = \"PX\"\nkind = \"poison_exon\"\n{extra}");
    crate::events::parse_events_toml(&raw)
        .expect("toml")
        .remove(0)
}

fn apply(cfg: &SimConfig, extra: &str) -> Result<(ReferenceData, EventOutcome), SimError> {
    let mut reference = reference();
    let cfg = SimConfig {
        event: vec![spec(extra)],
        ..cfg.clone()
    };
    apply_events(&cfg, &mut reference).map(|o| (reference, o))
}

fn param(params: &str, key: &str) -> f64 {
    params
        .split(';')
        .find_map(|kv| kv.strip_prefix(&format!("{key}=")))
        .and_then(|v| v.parse().ok())
        .expect("param")
}

#[test]
fn observed_psi_arithmetic() {
    assert!((observed_psi(0.5, 0.2) - 0.1 / 0.6).abs() < 1e-12);
    assert!(
        (observed_psi(0.3, 1.0) - 0.3).abs() < 1e-12,
        "no NMD: observed = psi"
    );
    assert!(observed_psi(1.0, 0.0).abs() < 1e-12 && observed_psi(0.0, 0.3).abs() < 1e-12);
}

#[test]
fn ptc_on_both_strands_and_none_for_an_in_frame_exon() {
    let r = reference();
    for (minus, chrom) in [(false, "c"), (true, "m")] {
        let seq = r.chrom_seq(chrom).expect("chrom");
        let t = tx("T", "G", &E, minus);
        assert_eq!(
            longest_orf(&spliced_seq(&t, seq).expect("seq")),
            Some((0, 183))
        );
        let incl = tx("I", "G", &[E[0], P, E[1], E[2]], minus);
        let ptc = nmd_ptc(&t, &incl, seq).expect("PTC");
        assert_eq!(genomic_to_spliced(&incl, ptc), Some(63), "minus={minus}");
        let in_frame = tx("I", "G", &[E[0], E[1], Q, E[2]], minus);
        assert_eq!(nmd_ptc(&t, &in_frame, seq), None, "minus={minus}");
    }
}

#[test]
fn event_moves_share_onto_an_nmd_copy_and_reports_the_model() {
    let base = SimConfig::default();
    let (reference, out) = apply(
        &base,
        "gene = \"A\"\nstart = 301\nend = 364\npsi = 0.5\nnmd_escape = 0.2\n",
    )
    .expect("apply");
    let copy = reference
        .transcripts
        .iter()
        .find(|t| t.tx_id == "A.1.PX")
        .expect("copy");
    assert_eq!(copy.event_kind, SpliceEventKind::PoisonExon);
    assert!(!copy.is_annotated && (copy.nmd_survival - 0.2).abs() < 1e-12);
    assert!(
        (copy.psi_h1 - 0.5).abs() < 1e-12 && (reference.transcripts[0].psi_h1 - 0.5).abs() < 1e-12
    );
    let row = &out.truth[0];
    assert_eq!(
        (row.kind, row.event_tx_ids.as_slice()),
        (EventKind::PoisonExon, [String::from("A.1.PX")].as_slice())
    );
    assert!((param(&row.params, "psi_obs_h1") - 0.1667).abs() < 1e-9);
    // sr fragments: effective length 453 - 320 + 1 = 134 (A.1), 198 (A.2 and the copy);
    // 1 + 0.5 * (0.2 * 198 - 134) / (134 + 198). The ONT run below checks the molecule form.
    let want = 1.0 + 0.5 * 0.2f64.mul_add(198.0, -134.0) / 332.0;
    assert!(
        (param(&row.params, "gene_scale_h2") - want).abs() < 1e-4,
        "{}",
        row.params
    );
    assert!(row.params.contains("annotated_exon=true") && row.params.contains("nmd_targets=1/1"));
    assert!(out.causal.is_empty() && row.haplotype == 0);
    // Annotated exon by number, with a causal variant; cycloheximide mode disables NMD.
    let chx = SimConfig {
        nmd_inhibition: true,
        ..base.clone()
    };
    let (reference, out) = apply(
        &chx,
        "tx = \"A.2\"\nexon = 2\npsi_h1 = 0.6\npsi_h2 = 0.1\npos = 320\nhaplotype = 2\n",
    )
    .expect("apply");
    let copy = reference
        .transcripts
        .iter()
        .find(|t| t.tx_id == "A.1.PX")
        .expect("copy");
    assert!((copy.nmd_survival - 1.0).abs() < 1e-12);
    assert!((param(&out.truth[0].params, "psi_obs_h1") - 0.6).abs() < 1e-9);
    assert_eq!((out.causal.len(), out.truth[0].haplotype), (1, 2));
    assert!(out.causal[0].h2_alt && !out.causal[0].h1_alt && out.causal[0].pos_0b == 319);
}

#[test]
fn rejects_exons_that_cannot_trigger_nmd_or_lack_psi() {
    let cfg = SimConfig::default();
    let err =
        apply(&cfg, "gene = \"A\"\nstart = 801\nend = 863\npsi = 0.5\n").expect_err("in frame");
    assert!(err.to_string().contains("no PTC"), "{err}");
    let err = apply(&cfg, "gene = \"A\"\nstart = 120\nend = 140\npsi = 0.5\n").expect_err("exonic");
    assert!(err.to_string().contains("no PTC"), "{err}");
    let err = apply(&cfg, "gene = \"A\"\nstart = 301\nend = 364\n").expect_err("no psi");
    assert!(err.to_string().contains("needs psi"), "{err}");
    let err = apply(
        &cfg,
        "gene = \"A\"\nexon = 2\nstart = 301\nend = 364\npsi = 0.5\n",
    )
    .expect_err("both");
    assert!(err.to_string().contains("not both"), "{err}");
}

/// Molecules of gene `A` relative to the control gene `M`, and the event truth row.
fn run(events: &str) -> (f64, Option<crate::events::EventTruth>) {
    let cfg = SimConfig {
        read_count: 20_000,
        threads: 2,
        chimera_rate: 0.0,
        splice_noise: 0.0,
        event: crate::events::parse_events_toml(events).expect("toml"),
        ..SimConfig::for_mode(ReadMode::OntDrna)
    };
    let tpm: TpmTable = [(String::from("A"), 500.0), (String::from("M"), 500.0)].into();
    let plan = plan_run(&cfg, Some(reference()), None, Some(&tpm)).expect("plan");
    let tally = stream_run(&cfg, &plan, |_| Ok(())).expect("stream");
    let ratio = usize_to_f64(tally.gene_molecules("A")) / usize_to_f64(tally.gene_molecules("M"));
    (
        ratio,
        finalize_truth(&cfg, &plan, &tally)
            .event_truth
            .into_iter()
            .next(),
    )
}

#[test]
fn reads_show_the_observed_psi_and_the_gene_count_reduction() {
    let ev = "[[event]]\nid = \"PX\"\nkind = \"poison_exon\"\ngene = \"A\"\nstart = 301\nend = 364\npsi = 0.5\nnmd_escape = 0.2\n";
    let (base, _) = run("");
    let (with, row) = run(ev);
    let row = row.expect("row");
    let (obs, gene) = (
        row.obs_mols.0 + row.obs_mols.1,
        row.gene_mols.0 + row.gene_mols.1,
    );
    let (p, n) = (row.expected_obs_share.expect("share"), usize_to_f64(gene));
    let se = (p * (1.0 - p) / n).sqrt();
    assert!(
        (usize_to_f64(obs) / n - p).abs() < 4.0 * se,
        "obs {obs}/{gene} vs {p}"
    );
    // Expected share among A's molecules: 0.1 / (0.5 + 0.1 + 1.0) of copy / A.1 / A.2 weight.
    assert!((p - 0.1 / 1.6).abs() < 1e-6, "{p}");
    let want = param(&row.params, "gene_scale_h1");
    // Molecules (ONT, effective length 1): 1 - psi (1 - r) m with m = 1/2 (A.2 already has the exon).
    assert!((want - 0.8).abs() < 1e-9, "{want}");
    let got = with / base;
    assert!((got - want).abs() < 0.06, "gene scale {got} vs {want}");
}
