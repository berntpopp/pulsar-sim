//! Cohort genotype tests (synthetic genome, 4 panel samples): per-sample haplotypes, eQTL allelic
//! ratios realised in reads, sQTL haplotype usage, editing sites dropped at a sample's own variant.

use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};

use sim_core::{CohortDesign, ReferenceData, SimConfig, TpmTable, plan_cohort_with_qtl, plan_run};

use crate::{load_cohort_genotypes, parse_qtl_tsv, simulate_cohort_to_dir};

const PANEL: [&str; 4] = ["P1", "P2", "P3", "P4"];
const SAMPLES: [&str; 4] = ["CTRL_01", "CTRL_02", "CTRL_03", "CTRL_04"];

fn rows(path: &Path) -> Vec<Vec<String>> {
    fs::read_to_string(path)
        .expect("read")
        .lines()
        .filter(|l| !l.starts_with('#'))
        .skip(1)
        .map(|l| l.split('\t').map(String::from).collect())
        .collect()
}

const fn transition(b: u8) -> u8 {
    match b {
        b'A' => b'G',
        b'G' => b'A',
        b'C' => b'T',
        _ => b'C',
    }
}

/// `(chrom, pos_0b, ref, alt)` of an SNV `off` bases into the first exon of `tx_id`.
fn snv_in(reference: &ReferenceData, tx_id: &str, off: usize) -> (String, usize, char, char) {
    let tx = reference
        .transcripts
        .iter()
        .find(|t| t.tx_id == tx_id)
        .expect("tx");
    let pos = tx.exons[0].start_0b + off;
    let b = reference.chrom_seq(&tx.chrom).expect("chrom")[pos];
    (
        tx.chrom.clone(),
        pos,
        char::from(b),
        char::from(transition(b)),
    )
}

/// Gene with two expressed annotated isoforms (sQTL target = its first one).
fn sqtl_target(reference: &ReferenceData) -> (String, String) {
    let txs = &reference.transcripts;
    txs.iter()
        .filter(|t| t.baseline_psi > 0.0 && t.gene_id != "GENE3")
        .find(|t| {
            txs.iter()
                .any(|o| o.gene_id == t.gene_id && o.tx_id != t.tx_id && o.baseline_psi > 0.0)
        })
        .map(|t| (t.gene_id.clone(), t.tx_id.clone()))
        .expect("multi-isoform gene")
}

struct Setup {
    out: PathBuf,
    edit_pos: usize,
    sqtl_gene: String,
}

fn write_inputs(dir: &Path, reference: &ReferenceData, editing: &(String, usize)) -> String {
    let e3 = reference
        .transcripts
        .iter()
        .find(|t| t.gene_id == "GENE3")
        .expect("GENE3");
    let eq = snv_in(reference, &e3.tx_id, 30);
    let (sq_gene, sq_tx) = sqtl_target(reference);
    let sq = snv_in(reference, &sq_tx, 25);
    let seq = reference.chrom_seq(&editing.0).expect("chrom");
    let ed = (
        editing.0.clone(),
        editing.1,
        char::from(seq[editing.1]),
        char::from(transition(seq[editing.1])),
    );
    let mut sites = vec![
        (eq.clone(), "0|0\t0|1\t1|0\t1|1"),
        (sq.clone(), "0|0\t1|1\t0|1\t1|0"),
        (ed, "0|0\t0|1\t0|0\t0|0"),
    ];
    sites.sort_by(|a, b| (&a.0.0, a.0.1).cmp(&(&b.0.0, b.0.1)));
    let mut vcf = format!(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}\n",
        PANEL.join("\t")
    );
    for ((c, p, r, a), gt) in &sites {
        let _ = writeln!(vcf, "{c}\t{}\t.\t{r}\t{a}\t.\tPASS\t.\tGT\t{gt}", p + 1);
    }
    fs::write(dir.join("panel.vcf"), vcf).expect("vcf");
    let id = |v: &(String, usize, char, char)| format!("{}_{}_{}_{}", v.0, v.1 + 1, v.2, v.3);
    let qtl = format!(
        "kind\tgene_id\tvariant_id\teffect\ttx_id\neqtl\tGENE3\t{}\t2.0\t.\nsqtl\t{sq_gene}\t{}\t0.4\t{sq_tx}\neqtl\tGENE3\tchr1_1_A_C\t1.0\t.\n",
        id(&eq),
        id(&sq)
    );
    fs::write(dir.join("qtl.tsv"), qtl).expect("qtl");
    sq_gene
}

fn run(threads: usize, tag: &str) -> Setup {
    let out = std::env::temp_dir().join(format!("pulsar_sim_cohort_geno_{tag}"));
    let _ = fs::remove_dir_all(&out);
    fs::create_dir_all(&out).expect("dir");
    let cfg = SimConfig {
        threads,
        out_dir: out.clone(),
        write_sam: false,
        ..SimConfig::default()
    };
    let mut plan = plan_run(&cfg, None, None, None).expect("plan");
    let site = plan.editing_sites.first().expect("editing site");
    let editing = (site.chrom.clone(), site.pos_0b);
    let sqtl_gene = write_inputs(&out, &plan.reference, &editing);
    let design = format!(
        "samples = 4\ndepth = 40000.0\nlatent_factors = 1\nexpression_outlier_freq = 0.0\n\
         splicing_outlier_freq = 0.0\ndispersion_hv_frac = 0.0\ndispersion_scatter_sd = 0.1\n\
         genotype_vcf = \"{0}/panel.vcf\"\ngenotype_samples = [\"P1\", \"P2\", \"P3\", \"P4\"]\n\
         qtl_tsv = \"{0}/qtl.tsv\"\n",
        out.display()
    );
    let design = CohortDesign::from_toml_str(&design).expect("design");
    let tpm = TpmTable::from([(String::from("GENE3"), 5e5), (sqtl_gene.clone(), 5e5)]);
    let geno = load_cohort_genotypes(&design).expect("genotypes");
    let cohort =
        plan_cohort_with_qtl(&cfg, &design, &plan.reference, Some(&tpm), geno).expect("cohort");
    simulate_cohort_to_dir(&cfg, &mut plan, &cohort).expect("cohort run");
    Setup {
        out,
        edit_pos: editing.1,
        sqtl_gene,
    }
}

fn vcf_rows(path: &Path) -> Vec<String> {
    let raw = fs::read_to_string(path).expect("vcf");
    raw.lines()
        .filter(|l| !l.starts_with('#'))
        .map(String::from)
        .collect()
}

fn ase_row(dir: &Path, gene: &str) -> Vec<String> {
    rows(&dir.join("truth_ase.tsv"))
        .into_iter()
        .find(|r| r[0] == gene)
        .expect("ase row")
}

/// eQTL `log2 aFC = 2`: H1 ratio `e1 / (e1 + e2)` per genotype, realised in the reads.
fn assert_eqtl_ase(out: &Path) {
    for (s, want) in SAMPLES.iter().zip([0.5, 0.2, 0.8, 0.5]) {
        let r = ase_row(&out.join(s), "GENE3");
        assert_eq!(r[2], "genotype_eqtl", "{s}");
        let pi: f64 = r[3].parse().expect("pi");
        let (h1, h2): (f64, f64) = (r[4].parse().expect("h1"), r[5].parse().expect("h2"));
        let n = h1 + h2;
        let sd = (want * (1.0 - want) / n).sqrt();
        assert!(
            (pi - want).abs() < 1e-3 && n > 500.0 && (h1 / n - want).abs() < 4.0 * sd,
            "{s} {pi} {h1}/{n}"
        );
    }
}

#[test]
fn genotype_cohort_drives_haplotypes_ase_sqtl_and_editing() {
    let a = run(1, "t1");
    let b = run(4, "t4");
    for s in SAMPLES {
        for f in [
            "truth.bam",
            "truth_ase.tsv",
            "truth_variants.vcf",
            "truth_events.tsv",
        ] {
            let f = Path::new(s).join(f);
            assert_eq!(
                fs::read(a.out.join(&f)).ok(),
                fs::read(b.out.join(&f)).ok(),
                "{f:?}"
            );
        }
    }
    let qtl = rows(&a.out.join("cohort/truth_qtl.tsv"));
    assert_eq!(
        qtl.len(),
        2,
        "the QTL whose variant is not in the VCF is dropped"
    );
    assert_eq!(qtl[0][5..], ["0|0", "0|1", "1|0", "1|1"]);
    let samples = rows(&a.out.join("cohort/samples.tsv"));
    assert_eq!(
        samples
            .iter()
            .map(|r| r.last().expect("col").as_str())
            .collect::<Vec<_>>(),
        PANEL
    );
    assert_eqtl_ase(&a.out);
    // Hom-ref sample: no variants; P4 carries the eQTL allele on both haplotypes.
    assert_eq!(vcf_rows(&a.out.join("CTRL_01/truth_variants.vcf")).len(), 0);
    let p4 = vcf_rows(&a.out.join("CTRL_04/truth_variants.vcf"));
    assert!(
        p4.len() == 2 && p4.iter().any(|r| r.contains("\t1|1:")),
        "{p4:?}"
    );
    // The editing site is dropped only where the sample carries a variant on it.
    let has_site = |s: &str| {
        rows(&a.out.join(s).join("truth_editing.tsv"))
            .iter()
            .any(|r| r[1] == a.edit_pos.to_string())
    };
    assert!(has_site("CTRL_01") && !has_site("CTRL_02"));
    // sQTL: haplotype usage follows the alleles (het CTRL_03: H2 alt); not a private event.
    let ev = rows(&a.out.join("CTRL_03/truth_events.tsv"));
    let q = ev
        .iter()
        .find(|r| r[0].starts_with("sQTL:"))
        .expect("sqtl row");
    assert_eq!(q[2], a.sqtl_gene);
    let (o1, g1, o2, g2): (f64, f64, f64, f64) = (
        q[15].parse().expect("o1"),
        q[19].parse().expect("g1"),
        q[16].parse().expect("o2"),
        q[20].parse().expect("g2"),
    );
    assert!(o2 / g2 - o1 / g1 > 0.2, "usage H1 {o1}/{g1} H2 {o2}/{g2}");
    assert_eq!(rows(&a.out.join("cohort/truth_sample_events.tsv")).len(), 0);
    let _ = (fs::remove_dir_all(&a.out), fs::remove_dir_all(&b.out));
}

#[test]
fn qtl_table_and_genotype_design_are_validated() {
    assert!(parse_qtl_tsv("h\nbad\tG\tchr1_1_A_C\t1\t.\n", false).is_err());
    assert!(
        parse_qtl_tsv("h\nsqtl\tG\tchr1_1_A_C\t0.2\t.\n", false).is_err(),
        "sQTL needs tx_id"
    );
    assert!(parse_qtl_tsv("h\neqtl\tG\tchr1_x_A_C\t1\t.\n", false).is_err());
    assert!(parse_qtl_tsv("h\neqtl\tG\tchr1_1_A_C_b38\t-1.5\t.\n", false).is_ok());
    let shrunk = parse_qtl_tsv("h\neqtl\tG\tchr1_1_A_C\t-1.5\t.\t-5.2\t5.0\n", true).expect("wc");
    let f = sim_core::winners_curse_z(-5.2, 5.0) / -5.2;
    assert!((shrunk[0].effect + 1.5 * f).abs() < 1e-12 && f < 0.7);
    assert!(parse_qtl_tsv("h\neqtl\tG\tchr1_1_A_C\t-1.5\t.\n", true).is_err());
    assert!(parse_qtl_tsv("h\nsqtl\tG\tchr1_1_A_C\t0.2\tT1\n", true).is_ok());
    let bad = "samples = 2\ngenotype_vcf = \"x.vcf\"\ngenotype_samples = [\"P1\"]\n";
    assert!(CohortDesign::from_toml_str(bad).is_err());
    assert!(CohortDesign::from_toml_str("samples = 1\nqtl_tsv = \"q.tsv\"\n").is_err());
    let missing = "samples = 1\ngenotype_vcf = \"/nonexistent.vcf\"\ngenotype_samples = [\"P1\"]\n";
    let d = CohortDesign::from_toml_str(missing).expect("valid design");
    assert!(load_cohort_genotypes(&d).is_err());
    let head = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP1\n";
    assert!(
        crate::parse_vcf_column(head, Some("P2")).is_err(),
        "unknown panel sample"
    );
    for meta in ["", "POS", "FORMAT"] {
        assert!(
            crate::parse_vcf_column(head, Some(meta)).is_err(),
            "metadata column '{meta}' must not match a sample"
        );
    }
}

/// `technical_tsv` cohort at `threads`: every output file, keyed by relative path.
fn technical_cohort(threads: usize, tag: &str) -> (PathBuf, Vec<(String, Vec<u8>)>) {
    let out = std::env::temp_dir().join(format!("pulsar_sim_technical_{tag}"));
    let _ = fs::remove_dir_all(&out);
    fs::create_dir_all(&out).expect("dir");
    let table = std::env::temp_dir().join("pulsar_sim_technical.tsv");
    fs::write(
        &table,
        "fit_sample\tpre_mrna_fraction\tdegradation_per_kb\nA\t0.0\t3.0\nB\t0.3\t0.0\n",
    )
    .expect("table");
    let cfg = SimConfig {
        threads,
        out_dir: out.join("run"),
        write_sam: false,
        ..SimConfig::default()
    };
    let mut design = CohortDesign {
        samples: 4,
        depth: 3_000.0,
        latent_factors: 1,
        technical_tsv: Some(table),
        ..CohortDesign::default()
    };
    crate::load_cohort_technical(&mut design, None).expect("load");
    let mut plan = plan_run(&cfg, None, None, None).expect("plan");
    let cohort = sim_core::plan_cohort(&cfg, &design, &plan.reference, None).expect("cohort");
    simulate_cohort_to_dir(&cfg, &mut plan, &cohort).expect("run");
    let mut files: Vec<PathBuf> = walk(&out.join("run"));
    files.sort();
    let all = files
        .iter()
        .map(|f| {
            let rel = f.strip_prefix(&out).expect("rel").display().to_string();
            (rel, fs::read(f).expect("read"))
        })
        .collect();
    (out, all)
}

fn walk(dir: &Path) -> Vec<PathBuf> {
    fs::read_dir(dir)
        .expect("dir")
        .flat_map(|e| {
            let p = e.expect("entry").path();
            if p.is_dir() { walk(&p) } else { vec![p] }
        })
        .collect()
}

#[test]
fn technical_rows_drive_each_sample_and_are_thread_deterministic() {
    let (a, files1) = technical_cohort(1, "t1");
    let (b, files4) = technical_cohort(4, "t4");
    assert_eq!(files1.len(), files4.len());
    for ((f, x), (_, y)) in files1.iter().zip(&files4) {
        assert!(x == y, "{f} differs between threads 1 and 4");
    }
    let samples = rows(&a.join("run/cohort/samples.tsv"));
    let rows_used: Vec<&str> = samples.iter().map(|r| r[7].as_str()).collect();
    assert!(
        rows_used.contains(&"0") && rows_used.contains(&"1"),
        "{rows_used:?}"
    );
    for r in &samples {
        let cfg = fs::read_to_string(a.join("run").join(&r[0]).join("truth.config.toml"))
            .expect("config");
        let degraded = cfg.contains("degradation_per_kb = 3.0");
        assert_eq!(degraded, r[7] == "0", "{}", r[0]);
        assert_eq!(r[8], if r[7] == "0" { "0.000000" } else { "0.300000" });
    }
    let _ = (fs::remove_dir_all(&a), fs::remove_dir_all(&b));
}
