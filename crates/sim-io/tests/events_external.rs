//! End-to-end: synthetic genome exported as `FASTA.gz` + GTF, reloaded as an external
//! annotation, then simulated with spec-driven events through the streaming writer.

use std::fs;
use std::io::Write as _;

use flate2::Compression;
use flate2::write::GzEncoder;
use sim_core::{SimConfig, build_synthetic_reference, parse_events_toml, plan_run};
use sim_io::{
    load_external_reference, parse_vcf_file, parse_vcf_str, simulate_to_dir, write_fasta_file,
    write_gtf_file,
};

const EVENTS: &str = r#"
[[event]]
id = "SK"
kind = "exon_skip"
tx = "GENE3.1"
exon = 2
psi = 0.4

[[event]]
id = "PTC"
kind = "ptc_nmd"
gene = "GENE4"
nmd_escape = 0.2

[[event]]
id = "RT"
kind = "readthrough_chimera"
gene = "GENE4"

[[event]]
id = "DOG"
kind = "readthrough_dog"
gene = "GENE6"
"#;

#[test]
fn external_annotation_events_smoke() {
    let dir = std::env::temp_dir().join("pulsar_sim_events_external");
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let base = SimConfig::default();
    let synth = build_synthetic_reference(&base);
    let annotated: Vec<_> = synth
        .transcripts
        .iter()
        .filter(|t| t.is_annotated && t.tx_id.ends_with(".1"))
        .cloned()
        .collect();
    write_fasta_file(dir.join("ref.fa"), &synth.chroms).unwrap();
    let mut gz = GzEncoder::new(Vec::new(), Compression::fast());
    gz.write_all(&fs::read(dir.join("ref.fa")).unwrap())
        .unwrap();
    fs::write(dir.join("ref.fa.gz"), gz.finish().unwrap()).unwrap();
    write_gtf_file(dir.join("ann.gtf"), &annotated).unwrap();

    let reference = load_external_reference(&dir.join("ref.fa.gz"), &dir.join("ann.gtf")).unwrap();
    assert_eq!(reference.chroms, synth.chroms, "gzip FASTA round-trips");
    let cfg = SimConfig {
        read_count: 3000,
        out_dir: dir.join("out"),
        event: parse_events_toml(EVENTS).unwrap(),
        ..base
    };
    let plan = plan_run(&cfg, Some(reference), None, None).unwrap();
    simulate_to_dir(&cfg, &plan).unwrap();

    let events = fs::read_to_string(cfg.out_dir.join("truth_events.tsv")).unwrap();
    assert_eq!(events.lines().count(), 5);
    assert!(
        events
            .lines()
            .nth(1)
            .unwrap()
            .starts_with("SK\texon_skip\tGENE3\tGENE3.1\tGENE3.1.SK")
    );
    let dog = fs::read_to_string(cfg.out_dir.join("truth_dog.tsv")).unwrap();
    assert!(
        dog.lines()
            .nth(1)
            .unwrap()
            .starts_with("DOG\tGENE6\tGENE6.1.DOG\tchr2\t+\t11860")
    );
    let junctions = fs::read_to_string(cfg.out_dir.join("truth_junctions.tsv")).unwrap();
    assert!(
        junctions
            .lines()
            .any(|l| l.contains("GENE4.1.RT") && l.contains("readthrough_chimera"))
    );
    let vars = parse_vcf_file(cfg.out_dir.join("truth_variants.vcf")).unwrap();
    assert!(vars.iter().any(|v| v.event_id.as_deref() == Some("PTC")));
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn vcf_genotypes_phased_unphased_and_multiallelic() {
    let vcf = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
               c\t10\t.\tA\tG\t.\tPASS\t.\tGT:DP:PS\t1|0:30:7\n\
               c\t20\t.\tC\tT,G\t.\tPASS\tEVENT=E1\tGT\t1|2\n\
               c\t30\t.\tG\tA\t.\tPASS\t.\tGT\t0/1\n\
               c\t40\t.\tT\t<DEL>\t.\tPASS\t.\tGT\t0|1\n\
               c\t50\t.\tT\tC\t.\tPASS\t.\tGT\t./.\n";
    let v = parse_vcf_str(vcf).unwrap();
    assert_eq!(v.len(), 4);
    assert!(
        v[0].h1_alt && !v[0].h2_alt && v[0].phase_set == 7,
        "phased GT and PS honoured"
    );
    assert!(v[1].h1_alt && !v[1].h2_alt && v[1].alt_bases == b"T");
    assert!(!v[2].h1_alt && v[2].h2_alt && v[2].alt_bases == b"G");
    assert_eq!(v[1].event_id.as_deref(), Some("E1"));
    assert!(
        v[3].h1_alt != v[3].h2_alt && v[3].phase_set == 30,
        "unphased het gets its own block"
    );
    assert_eq!(parse_vcf_str(vcf).unwrap(), v, "deterministic assignment");
}
