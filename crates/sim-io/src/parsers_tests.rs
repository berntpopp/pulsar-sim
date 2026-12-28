//! Unit tests for `parsers`.

use std::fmt::Write as _;

use sim_core::{FusionTruth, PhasedVariant};

use super::*;

#[test]
fn gencode_tags_set_isoform_weights() {
    let row = |tx: &str, extra: &str| {
        format!("c\tsrc\texon\t1\t10\t.\t+\t.\tgene_id \"G\"; transcript_id \"{tx}\"; {extra}\n")
    };
    let gtf = [
        row(
            "CANON",
            "gene_type \"protein_coding\"; tag \"Ensembl_canonical\";",
        ),
        row(
            "RI",
            "gene_type \"protein_coding\"; transcript_type \"retained_intron\";",
        ),
        row("PLAIN", ""),
        row("SNO", "gene_type \"snoRNA\"; tag \"Ensembl_canonical\";"),
    ]
    .concat();
    let w: Vec<f64> = parse_gtf_str(&gtf)
        .expect("parse")
        .iter()
        .map(|t| t.baseline_psi)
        .collect();
    assert_eq!(w, vec![10.0, 0.3, 1.0, 0.01]);
}

#[test]
fn gtf_id_extraction_ignores_prefixed_sibling_attributes() {
    let gtf = "c\tsrc\texon\t1\t50\t.\t+\t.\tgene_id \"G1\"; gene_id_version \"2\"; transcript_id \"T1\"; transcript_id_version \"3\";\n";
    let txs = parse_gtf_str(gtf).expect("parse");
    assert_eq!(
        (txs[0].gene_id.as_str(), txs[0].tx_id.as_str()),
        ("G1", "T1")
    );
}

#[test]
fn bgzf_input_parses_like_plain_text_across_block_and_batch_edges() {
    let mut vcf = String::from(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n",
    );
    let mut fa = String::new();
    for i in 1..12_000 {
        let _ = writeln!(
            vcf,
            "chr{}\t{i}\t.\tA\tG\t50\tPASS\tDP={i}\tGT:PS\t0|1:{i}",
            i % 3
        );
        if i % 2000 == 1 {
            let _ = writeln!(fa, ">c{i} desc");
        }
        fa.push_str(
            "acgtnACGTacgtacgtacgtacgtacgtacgtacgtacgtacgtacgtacgtacgtacgtacgtacgtacgtacgtacgt\n",
        );
    }
    let dir = std::env::temp_dir().join(format!("pulsar_sim_bgzf_{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("dir");
    let bgzf = |name: &str, text: &str| {
        let mut out = Vec::new();
        crate::bam::write_bgzf_blocks(&mut out, text.as_bytes()).expect("bgzf");
        out.extend_from_slice(&crate::bam::BGZF_EOF);
        let path = dir.join(name);
        std::fs::write(&path, out).expect("write");
        path
    };
    assert!(
        vcf.len() > 5 * (1 << 16),
        "spans several blocks and batches"
    );
    let vars = parse_vcf_file(bgzf("t.vcf.gz", &vcf)).expect("vcf");
    assert_eq!(vars, parse_vcf_str(&vcf).expect("vcf"));
    assert_eq!(vars.len(), 11_999);
    let chroms = parse_fasta_file(bgzf("t.fa.gz", &fa)).expect("fa");
    assert_eq!(chroms, parse_fasta_str(&fa).expect("fa"));
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn gtf_cds_spans_cover_all_cds_lines_of_a_transcript() {
    let gtf = "c\ts\tCDS\t200\t300\t.\t+\t0\tgene_id \"G\"; transcript_id \"T\";\n\
               c\ts\tCDS\t50\t90\t.\t+\t0\tgene_id \"G\"; transcript_id \"T\";\n\
               c\ts\texon\t1\t400\t.\t+\t.\tgene_id \"G\"; transcript_id \"U\";\n";
    assert_eq!(
        parse_gtf_cds(gtf),
        BTreeMap::from([(String::from("T"), (49, 300))])
    );
}

#[test]
fn bnd_records_are_placed_in_variant_order() {
    let var = |chrom: &str, pos_0b| PhasedVariant {
        chrom: String::from(chrom),
        pos_0b,
        ref_bases: b"A".to_vec(),
        alt_bases: b"G".to_vec(),
        h1_alt: true,
        h2_alt: false,
        phase_set: 1,
        event_id: None,
    };
    let end = |chrom: &str, strand, dna_0b| sim_core::Breakend {
        gene_id: String::from("G"),
        tx_id: String::from("T"),
        chrom: String::from(chrom),
        strand,
        junction_0b: dna_0b,
        dna_0b,
        dna_ref: b'C',
    };
    let fusion = FusionTruth {
        event_id: String::from("F"),
        tx_id: String::from("T.F"),
        class: sim_core::FusionClass::Translocation,
        frame: sim_core::FusionFrame::Unknown,
        haplotype: 2,
        fraction: 0.5,
        five: end("chr1", Strand::Plus, 1445),
        three: end("chr2", Strand::Plus, 6045),
        sequence: Vec::new(),
        expected_molecules: 0.0,
        molecules: (0, 0),
        split_reads: 0,
        spanning_pairs: 0,
    };
    let variants = [var("chr1", 100), var("chr1", 2000), var("chr2", 50)];
    let dir = std::env::temp_dir().join("pulsar_sim_bnd_vcf");
    std::fs::create_dir_all(&dir).expect("dir");
    let path = dir.join("v.vcf");
    write_vcf_file(&path, "S", &variants, std::slice::from_ref(&fusion)).expect("vcf");
    let text = std::fs::read_to_string(&path).expect("read");
    let body: Vec<(&str, &str)> = text
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| {
            let c: Vec<&str> = l.split('\t').collect();
            (c[1], c[4])
        })
        .collect();
    let want = [
        ("101", "G"),
        ("1446", "C[chr2:6046["),
        ("2001", "G"),
        ("51", "G"),
        ("6046", "]chr1:1446]C"),
    ];
    assert_eq!(body, want);
    assert!(text.contains("SVTYPE=BND;MATEID=F_3;EVENT=F\tGT:PS\t0|1:1446"));
}

#[test]
fn read_fastq_file_limited_stops_at_max_reads_on_gzip() {
    let dir = std::env::temp_dir().join("pulsar_sim_fq_limit");
    std::fs::create_dir_all(&dir).expect("dir");
    let path = dir.join("reads.fq.gz");
    let recs: Vec<FastqRecord> = (0..10)
        .map(|i| FastqRecord {
            name: format!("r{i} extra"),
            seq: b"ACGT".to_vec(),
            qual: b"IIII".to_vec(),
        })
        .collect();
    write_fastq_file(&path, &recs).expect("write");
    let got = read_fastq_file_limited(&path, 3).expect("read");
    assert_eq!(got.len(), 3);
    assert_eq!(got[0].name, "r0");
    assert_eq!(got[2].name, "r2");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn load_cohort_technical_reads_gzipped_gtf() {
    let dir = std::env::temp_dir().join("pulsar_sim_tech_gtf_gz");
    std::fs::create_dir_all(&dir).expect("dir");
    let gtf_gz = dir.join("ann.gtf.gz");
    let mut gz = GzEncoder::new(File::create(&gtf_gz).expect("create"), Compression::fast());
    gz.write_all(
        b"chr1\tsrc\texon\t1\t100\t.\t+\t.\tgene_id \"G_RRNA\"; transcript_id \"T1\"; gene_type \"rRNA\";\n",
    )
    .expect("write");
    gz.finish().expect("finish");
    let tech = dir.join("tech.tsv");
    std::fs::write(&tech, "sample_id\trrna_fraction\nS1\t0.1\n").expect("tech");
    let mut design = sim_core::CohortDesign {
        technical_tsv: Some(tech),
        ..sim_core::CohortDesign::default()
    };
    crate::load_cohort_technical(&mut design, Some(&gtf_gz)).expect("load");
    assert!(design.technical.rrna_genes.contains("G_RRNA"));
    let _ = std::fs::remove_dir_all(&dir);
}
