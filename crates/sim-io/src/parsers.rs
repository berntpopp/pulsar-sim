//! Parsers and writers for FASTA, GTF, VCF, and FASTQ/FASTQ.gz files.

use std::collections::{BTreeMap, HashMap};
use std::fmt::Write as _;
use std::fs::File;
use std::io::{BufWriter, Read, Write};
use std::path::Path;

use flate2::Compression;
use flate2::write::GzEncoder;
use sim_core::{
    Chrom, Exon, FastqRecord, FusionTruth, PhasedVariant, ReferenceData, SimError, SpliceEventKind,
    Strand, Transcript, derive_rng_seed,
};

use crate::io_err;

/// Read a text file, transparently decompressing gzip / BGZF (detected by magic bytes).
pub fn read_text_file(path: impl AsRef<Path>) -> Result<String, SimError> {
    let p = path.as_ref();
    let bytes = std::fs::read(p).map_err(|e| io_err(p, e))?;
    if bytes.starts_with(&[0x1f, 0x8b]) {
        let mut out = String::new();
        flate2::read::MultiGzDecoder::new(bytes.as_slice())
            .read_to_string(&mut out)
            .map_err(|e| io_err(p, e))?;
        return Ok(out);
    }
    String::from_utf8(bytes)
        .map_err(|e| SimError::InvalidInput(format!("{} is not UTF-8 text: {e}", p.display())))
}

/// Parse a FASTA (or `.fa.gz`) file from disk into `Vec<Chrom>`.
pub fn parse_fasta_file(path: impl AsRef<Path>) -> Result<Vec<Chrom>, SimError> {
    parse_fasta_str(&read_text_file(path)?)
}

/// Parse a FASTQ(.gz) file (4-line records) into `Vec<FastqRecord>`.
pub fn read_fastq_file(path: impl AsRef<Path>) -> Result<Vec<FastqRecord>, SimError> {
    let raw = read_text_file(path)?;
    let lines: Vec<&str> = raw.lines().collect();
    lines
        .chunks(4)
        .filter(|c| c.len() == 4)
        .map(|c| {
            let name = c[0].strip_prefix('@').ok_or_else(|| {
                SimError::InvalidInput(format!("FASTQ record without '@': {}", c[0]))
            })?;
            if c[1].len() != c[3].len() {
                return Err(SimError::InvalidInput(format!(
                    "FASTQ seq/qual length mismatch: {name}"
                )));
            }
            Ok(FastqRecord {
                name: String::from(name.split_whitespace().next().unwrap_or(name)),
                seq: c[1].as_bytes().to_vec(),
                qual: c[3].as_bytes().to_vec(),
            })
        })
        .collect()
}

/// Parse FASTA text into `Vec<Chrom>`.
pub fn parse_fasta_str(raw: &str) -> Result<Vec<Chrom>, SimError> {
    let mut chroms = Vec::new();
    let mut curr_name = String::new();
    let mut curr_seq = Vec::new();

    for line in raw.lines() {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if let Some(header) = trimmed.strip_prefix('>') {
            if !curr_name.is_empty() {
                chroms.push(Chrom {
                    name: std::mem::take(&mut curr_name),
                    seq: std::mem::take(&mut curr_seq),
                });
            }
            curr_name = String::from(header.split_whitespace().next().unwrap_or("chr1"));
        } else {
            curr_seq.extend(trimmed.bytes().map(|b| b.to_ascii_uppercase()));
        }
    }
    if !curr_name.is_empty() {
        chroms.push(Chrom {
            name: curr_name,
            seq: curr_seq,
        });
    }
    if chroms.is_empty() {
        return Err(SimError::InvalidInput(String::from("empty FASTA input")));
    }
    Ok(chroms)
}

/// Write `Chrom` records to a FASTA file.
pub fn write_fasta_file(path: impl AsRef<Path>, chroms: &[Chrom]) -> Result<(), SimError> {
    let mut out = String::new();
    for c in chroms {
        let _ = writeln!(out, ">{}", c.name);
        for chunk in c.seq.chunks(80) {
            out.push_str(&String::from_utf8_lossy(chunk));
            out.push('\n');
        }
    }
    std::fs::write(path.as_ref(), out).map_err(|e| io_err(path, e))
}

/// Parse a GTF (or `.gtf.gz`) file into `Vec<Transcript>`.
pub fn parse_gtf_file(path: impl AsRef<Path>) -> Result<Vec<Transcript>, SimError> {
    parse_gtf_str(&read_text_file(path)?)
}

/// Parse GTF exon lines into `Vec<Transcript>` (input transcript order, exons sorted ascending).
pub fn parse_gtf_str(raw: &str) -> Result<Vec<Transcript>, SimError> {
    let mut txs: Vec<Transcript> = Vec::new();
    let mut by_id: HashMap<String, usize> = HashMap::new();
    for line in raw.lines() {
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() < 9 || cols[2] != "exon" {
            continue;
        }
        let start_1b: usize = cols[3].parse().unwrap_or(1);
        let end_1b: usize = cols[4].parse().unwrap_or(start_1b);
        let strand = if cols[6] == "-" {
            Strand::Minus
        } else {
            Strand::Plus
        };
        let (gene_id, tx_id) = extract_gtf_ids(cols[8]);
        let exon = Exon {
            start_0b: start_1b.saturating_sub(1),
            end_0b: end_1b,
        };
        if let Some(&i) = by_id.get(&tx_id) {
            txs[i].exons.push(exon);
        } else {
            by_id.insert(tx_id.clone(), txs.len());
            let w = isoform_weight(cols[8]);
            txs.push(Transcript {
                tx_id,
                gene_id,
                chrom: String::from(cols[0]),
                strand,
                exons: vec![exon],
                event_kind: SpliceEventKind::Annotated,
                baseline_psi: w,
                psi_h1: w,
                psi_h2: w,
                nmd_survival: 1.0,
                hap_survival: (1.0, 1.0),
                is_annotated: true,
            });
        }
    }
    for tx in &mut txs {
        tx.exons.sort_by_key(|e| e.start_0b);
    }
    if txs.is_empty() {
        return Err(SimError::InvalidInput(String::from(
            "GTF contains no exon records",
        )));
    }
    Ok(txs)
}

/// Gene types that are not poly(A)+ and are depleted from poly(A)-selected libraries.
const NON_POLYA_GENE_TYPES: [&str; 10] = [
    "snRNA",
    "snoRNA",
    "miRNA",
    "misc_RNA",
    "scaRNA",
    "rRNA",
    "rRNA_pseudogene",
    "Mt_tRNA",
    "Mt_rRNA",
    "vault_RNA",
];

/// Relative isoform weight from GENCODE attributes (`1.0` when the GTF has no such tags).
///
/// `Ensembl_canonical` isoforms dominate long-read poly(A)+ data, retained-intron isoforms are
/// minor, and small non-poly(A) RNAs are near-absent; this sets realistic read-length and spliced
/// fractions under the default log-normal expression (H4).
fn isoform_weight(attrs: &str) -> f64 {
    let has = |key: &str, val: &str| attrs.contains(&format!("{key} \"{val}\""));
    if NON_POLYA_GENE_TYPES.iter().any(|t| has("gene_type", t)) {
        return 0.01;
    }
    let mut w = if has("tag", "Ensembl_canonical") {
        10.0
    } else {
        1.0
    };
    if has("transcript_type", "retained_intron") {
        w *= 0.3;
    }
    w
}

fn extract_gtf_ids(attrs: &str) -> (String, String) {
    let mut gene_id = String::from("GENE1");
    let mut tx_id = String::from("TX1");
    for part in attrs.split(';') {
        let p = part.trim();
        if let Some(rest) = p.strip_prefix("gene_id") {
            gene_id = rest.trim().trim_matches('"').to_string();
        } else if let Some(rest) = p.strip_prefix("transcript_id") {
            tx_id = rest.trim().trim_matches('"').to_string();
        }
    }
    (gene_id, tx_id)
}

/// Write transcripts to a GTF file.
pub fn write_gtf_file<'a>(
    path: impl AsRef<Path>,
    transcripts: impl IntoIterator<Item = &'a Transcript>,
) -> Result<(), SimError> {
    let mut out = String::from("#!gtf-version 2.2\n");
    for tx in transcripts {
        for (idx, exon) in tx.exons.iter().enumerate() {
            let _ = writeln!(
                out,
                "{}\tpulsar-sim\texon\t{}\t{}\t.\t{}\t.\tgene_id \"{}\"; transcript_id \"{}\"; exon_number \"{}\"; event_kind \"{}\";",
                tx.chrom,
                exon.start_0b + 1,
                exon.end_0b,
                tx.strand.as_char(),
                tx.gene_id,
                tx.tx_id,
                idx + 1,
                tx.event_kind.as_str()
            );
        }
    }
    std::fs::write(path.as_ref(), out).map_err(|e| io_err(path, e))
}

/// Parse a phased VCF (or `.vcf.gz`) file into `Vec<PhasedVariant>`.
pub fn parse_vcf_file(path: impl AsRef<Path>) -> Result<Vec<PhasedVariant>, SimError> {
    parse_vcf_str(&read_text_file(path)?)
}

/// Parse single-sample VCF lines into `Vec<PhasedVariant>`.
///
/// Phased `GT` (`a|b`) is honoured with its `PS`; unphased hets (`a/b`) are assigned to a
/// haplotype by a deterministic hash of `(CHROM, POS)` and get their own phase set (`POS`).
/// Multi-allelic records emit one variant per carried ALT; symbolic / missing alleles are skipped.
pub fn parse_vcf_str(raw: &str) -> Result<Vec<PhasedVariant>, SimError> {
    parse_vcf_column(raw, None)
}

/// Parse the `sample` column of a multi-sample VCF (`None`: the first sample) as [`parse_vcf_str`].
pub fn parse_vcf_column(raw: &str, sample: Option<&str>) -> Result<Vec<PhasedVariant>, SimError> {
    let mut col = 9;
    let mut out = Vec::new();
    for line in raw.lines() {
        let trimmed = line.trim();
        if let Some(head) = trimmed.strip_prefix("#CHROM") {
            if let Some(name) = sample {
                col = head
                    .split('\t')
                    .position(|c| c == name)
                    .ok_or_else(|| SimError::InvalidInput(format!("VCF has no sample '{name}'")))?;
            }
            continue;
        }
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() <= col {
            return Err(SimError::InvalidInput(format!(
                "invalid VCF line: {trimmed}"
            )));
        }
        if matches!(cols[6], "PASS" | ".") {
            out.extend(parse_vcf_record(&cols, col));
        }
    }
    Ok(out)
}

/// The variants sample column `col` carries in one VCF record.
pub(crate) fn parse_vcf_record(cols: &[&str], col: usize) -> Vec<PhasedVariant> {
    let pos_1b: usize = cols[1].parse().unwrap_or(1);
    let field = |key: &str| {
        let i = cols[8].split(':').position(|k| k == key)?;
        cols.get(col)?.split(':').nth(i)
    };
    let gt = field("GT").unwrap_or("0|1");
    let phased = !gt.contains('/');
    let alleles: Vec<Option<usize>> = gt.split(['|', '/']).map(|a| a.parse().ok()).collect();
    let (Some(&Some(mut a1)), Some(&Some(mut a2))) = (alleles.first(), alleles.last()) else {
        return Vec::new();
    };
    let mut phase_set: u32 = field("PS").and_then(|s| s.parse().ok()).unwrap_or(1);
    if !phased && a1 != a2 {
        if derive_rng_seed(0, "vcf_unphased", cols[0], pos_1b as u64)[0] & 1 == 1 {
            std::mem::swap(&mut a1, &mut a2);
        }
        phase_set = u32::try_from(pos_1b).unwrap_or(u32::MAX);
    }
    let event_id = cols[7]
        .split(';')
        .find_map(|kv| kv.strip_prefix("EVENT="))
        .map(String::from);
    let alts: Vec<&str> = cols[4].split(',').collect();
    let mut carried = vec![a1, a2];
    carried.dedup();
    carried
        .into_iter()
        .filter(|&k| k > 0)
        .filter_map(|k| {
            let alt = *alts.get(k - 1)?;
            if alt.is_empty() || alt.contains(['<', '*', '.']) {
                return None;
            }
            Some(PhasedVariant {
                chrom: String::from(cols[0]),
                pos_0b: pos_1b.saturating_sub(1),
                ref_bases: cols[3].as_bytes().to_vec(),
                alt_bases: alt.as_bytes().to_vec(),
                h1_alt: a1 == k,
                h2_alt: a2 == k,
                phase_set,
                event_id: event_id.clone(),
            })
        })
        .collect()
}

/// Write phased germline variants to a VCF v4.3 file (`truth_variants.vcf`).
///
/// Causal event variants carry the event id in both `ID` and `INFO/EVENT`.
pub fn write_vcf_file(
    path: impl AsRef<Path>,
    sample_id: &str,
    variants: &[PhasedVariant],
    fusions: &[FusionTruth],
) -> Result<(), SimError> {
    let mut out = String::from("##fileformat=VCFv4.3\n##source=pulsar-sim\n");
    out.push_str("##INFO=<ID=EVENT,Number=1,Type=String,Description=\"Simulated biological event implemented by this causal variant (truth_events.tsv)\">\n");
    if !fusions.is_empty() {
        out.push_str(
            "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type of structural variant\">\n",
        );
        out.push_str(
            "##INFO=<ID=MATEID,Number=.,Type=String,Description=\"ID of mate breakend\">\n",
        );
    }
    out.push_str("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Phased Genotype\">\n");
    out.push_str("##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase Set\">\n");
    let _ = writeln!(
        out,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_id}"
    );
    let mut bnds = bnd_lines(variants, fusions);
    bnds.reverse();
    for (i, v) in variants.iter().enumerate() {
        while let Some((_, line)) = bnds.pop_if(|b| b.0 <= i) {
            out.push_str(&line);
        }
        let gt = format!("{}|{}", u8::from(v.h1_alt), u8::from(v.h2_alt));
        let (id, info) = v.event_id.as_ref().map_or((".", String::from(".")), |e| {
            (e.as_str(), format!("EVENT={e}"))
        });
        let _ = writeln!(
            out,
            "{}\t{}\t{id}\t{}\t{}\t60\tPASS\t{info}\tGT:PS\t{}:{}",
            v.chrom,
            v.pos_0b + 1,
            String::from_utf8_lossy(&v.ref_bases),
            String::from_utf8_lossy(&v.alt_bases),
            gt,
            v.phase_set
        );
    }
    bnds.into_iter()
        .rev()
        .for_each(|(_, line)| out.push_str(&line));
    std::fs::write(path.as_ref(), out).map_err(|e| io_err(path, e))
}

/// VCF 4.3 `BND` lines of each fusion's causal SV with the index of the first variant they precede
/// (same chromosome, larger position; else after that chromosome's last variant), sorted.
fn bnd_lines(variants: &[PhasedVariant], fusions: &[FusionTruth]) -> Vec<(usize, String)> {
    let mut out = Vec::new();
    for f in fusions {
        let gt = if f.haplotype == 2 { "0|1" } else { "1|0" };
        let ids = [format!("{}_5", f.event_id), format!("{}_3", f.event_id)];
        for (k, (chrom, pos_0b, ref_b, alt)) in f.bnd_records().into_iter().enumerate() {
            let same = |v: &PhasedVariant| v.chrom == chrom;
            let at = variants
                .iter()
                .position(|v| same(v) && v.pos_0b > pos_0b)
                .or_else(|| variants.iter().rposition(same).map(|i| i + 1))
                .unwrap_or(variants.len());
            let line = format!(
                "{chrom}\t{}\t{}\t{}\t{alt}\t60\tPASS\tSVTYPE=BND;MATEID={};EVENT={}\tGT:PS\t{gt}:{}\n",
                pos_0b + 1,
                ids[k],
                char::from(ref_b),
                ids[1 - k],
                f.event_id,
                pos_0b + 1
            );
            out.push((at, line));
        }
    }
    out.sort();
    out
}

/// Write FASTQ records to `.fq` or `.fq.gz` (automatically detected from extension).
pub fn write_fastq_file(path: impl AsRef<Path>, records: &[FastqRecord]) -> Result<(), SimError> {
    let p = path.as_ref();
    let file = File::create(p).map_err(|e| io_err(p, e))?;
    if p.extension().is_some_and(|ext| ext == "gz") {
        let mut gz = GzEncoder::new(BufWriter::new(file), Compression::fast());
        write_fastq_stream(&mut gz, records).map_err(|e| io_err(p, e))?;
        gz.finish().map_err(|e| io_err(p, e))?;
    } else {
        let mut writer = BufWriter::new(file);
        write_fastq_stream(&mut writer, records).map_err(|e| io_err(p, e))?;
        writer.flush().map_err(|e| io_err(p, e))?;
    }
    Ok(())
}

fn write_fastq_stream<W: Write>(writer: &mut W, records: &[FastqRecord]) -> std::io::Result<()> {
    for rec in records {
        writer.write_all(b"@")?;
        writer.write_all(rec.name.as_bytes())?;
        writer.write_all(b"\n")?;
        writer.write_all(&rec.seq)?;
        writer.write_all(b"\n+\n")?;
        writer.write_all(&rec.qual)?;
        writer.write_all(b"\n")?;
    }
    Ok(())
}

/// Load external FASTA + GTF into `ReferenceData` if configured in `SimConfig`.
pub fn load_external_reference(
    fasta_path: &Path,
    gtf_path: &Path,
) -> Result<ReferenceData, SimError> {
    let chroms = parse_fasta_file(fasta_path)?;
    let gtf = read_text_file(gtf_path)?;
    Ok(ReferenceData {
        chroms,
        transcripts: parse_gtf_str(&gtf)?,
        cds: parse_gtf_cds(&gtf),
    })
}

/// Genomic CDS span `[start_0b, end_0b)` per `transcript_id` from GTF `CDS` lines.
#[must_use]
pub fn parse_gtf_cds(raw: &str) -> BTreeMap<String, (usize, usize)> {
    let mut cds: BTreeMap<String, (usize, usize)> = BTreeMap::new();
    for cols in raw.lines().map(|l| l.split('\t').collect::<Vec<_>>()) {
        if cols.len() < 9 || cols[2] != "CDS" {
            continue;
        }
        let (Ok(s), Ok(e)) = (cols[3].parse::<usize>(), cols[4].parse::<usize>()) else {
            continue;
        };
        let (_, tx) = extract_gtf_ids(cols[8]);
        let span = cds.entry(tx).or_insert((usize::MAX, 0));
        *span = (span.0.min(s.saturating_sub(1)), span.1.max(e));
    }
    cds
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gencode_tags_set_isoform_weights() {
        let row = |tx: &str, extra: &str| {
            format!(
                "c\tsrc\texon\t1\t10\t.\t+\t.\tgene_id \"G\"; transcript_id \"{tx}\"; {extra}\n"
            )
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
}
