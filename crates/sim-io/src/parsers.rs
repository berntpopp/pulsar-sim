//! Parsers and writers for FASTA, GTF, VCF, and FASTQ/FASTQ.gz files.

use std::fmt::Write as _;
use std::fs::File;
use std::io::{BufWriter, Read, Write};
use std::path::Path;

use flate2::Compression;
use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use sim_core::{
    Chrom, Exon, FastqRecord, PhasedVariant, ReferenceData, SimError, SpliceEventKind, Strand,
    Transcript,
};

use crate::io_err;

/// Read a text file, transparently decompressing `.gz` (gzip or BGZF).
fn read_text(path: &Path) -> Result<String, SimError> {
    let mut raw = String::new();
    let file = File::open(path).map_err(|e| io_err(path, e))?;
    let res = if path.extension().is_some_and(|ext| ext == "gz") {
        MultiGzDecoder::new(file).read_to_string(&mut raw)
    } else {
        std::io::BufReader::new(file).read_to_string(&mut raw)
    };
    res.map_err(|e| io_err(path, e))?;
    Ok(raw)
}

/// Parse a FASTA(.gz) file from disk into `Vec<Chrom>`.
pub fn parse_fasta_file(path: impl AsRef<Path>) -> Result<Vec<Chrom>, SimError> {
    parse_fasta_str(&read_text(path.as_ref())?)
}

/// Parse a FASTQ(.gz) file (4-line records) into `Vec<FastqRecord>`.
pub fn read_fastq_file(path: impl AsRef<Path>) -> Result<Vec<FastqRecord>, SimError> {
    let raw = read_text(path.as_ref())?;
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

/// Parse a GTF file into `Vec<Transcript>`.
pub fn parse_gtf_file(path: impl AsRef<Path>) -> Result<Vec<Transcript>, SimError> {
    let raw = std::fs::read_to_string(path.as_ref()).map_err(|e| io_err(path, e))?;
    parse_gtf_str(&raw)
}

/// Parse GTF exon lines into `Vec<Transcript>`.
pub fn parse_gtf_str(raw: &str) -> Result<Vec<Transcript>, SimError> {
    let mut txs: Vec<Transcript> = Vec::new();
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
        if let Some(existing) = txs.iter_mut().find(|t| t.tx_id == tx_id) {
            existing.exons.push(exon);
            existing.exons.sort_by_key(|e| e.start_0b);
        } else {
            txs.push(Transcript {
                tx_id,
                gene_id,
                chrom: String::from(cols[0]),
                strand,
                exons: vec![exon],
                event_kind: SpliceEventKind::Annotated,
                baseline_psi: 1.0,
                psi_h1: 1.0,
                psi_h2: 1.0,
                nmd_survival: 1.0,
                is_annotated: true,
            });
        }
    }
    if txs.is_empty() {
        return Err(SimError::InvalidInput(String::from(
            "GTF contains no exon records",
        )));
    }
    Ok(txs)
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
pub fn write_gtf_file(path: impl AsRef<Path>, transcripts: &[Transcript]) -> Result<(), SimError> {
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

/// Parse a phased VCF file into `Vec<PhasedVariant>`.
pub fn parse_vcf_file(path: impl AsRef<Path>) -> Result<Vec<PhasedVariant>, SimError> {
    let raw = std::fs::read_to_string(path.as_ref()).map_err(|e| io_err(path, e))?;
    parse_vcf_str(&raw)
}

/// Parse phased VCF lines (`GT:PS` or `0|1` / `1|0` / `1|1`) into `Vec<PhasedVariant>`.
pub fn parse_vcf_str(raw: &str) -> Result<Vec<PhasedVariant>, SimError> {
    let mut out = Vec::new();
    for line in raw.lines() {
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() < 10 {
            return Err(SimError::InvalidInput(format!(
                "invalid VCF line: {trimmed}"
            )));
        }
        if !matches!(cols[6], "PASS" | ".") {
            continue;
        }
        let pos_1b: usize = cols[1].parse().unwrap_or(1);
        let sample_col = cols[9];
        let mut parts = sample_col.split(':');
        let gt = parts.next().unwrap_or("0|1");
        let ps: u32 = parts.next().and_then(|s| s.parse().ok()).unwrap_or(1);
        let h1_alt = gt.starts_with('1');
        let h2_alt = gt.ends_with('1');
        out.push(PhasedVariant {
            chrom: String::from(cols[0]),
            pos_0b: pos_1b.saturating_sub(1),
            ref_bases: cols[3].as_bytes().to_vec(),
            alt_bases: cols[4].as_bytes().to_vec(),
            h1_alt,
            h2_alt,
            phase_set: ps,
        });
    }
    Ok(out)
}

/// Write phased germline variants to a VCF v4.3 file (`truth_variants.vcf`).
pub fn write_vcf_file(
    path: impl AsRef<Path>,
    sample_id: &str,
    variants: &[PhasedVariant],
) -> Result<(), SimError> {
    let mut out = String::from("##fileformat=VCFv4.3\n##source=pulsar-sim\n");
    out.push_str("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Phased Genotype\">\n");
    out.push_str("##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase Set\">\n");
    let _ = writeln!(
        out,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_id}"
    );
    for v in variants {
        let gt = format!("{}|{}", u8::from(v.h1_alt), u8::from(v.h2_alt));
        let _ = writeln!(
            out,
            "{}\t{}\t.\t{}\t{}\t60\tPASS\t.\tGT:PS\t{}:{}",
            v.chrom,
            v.pos_0b + 1,
            String::from_utf8_lossy(&v.ref_bases),
            String::from_utf8_lossy(&v.alt_bases),
            gt,
            v.phase_set
        );
    }
    std::fs::write(path.as_ref(), out).map_err(|e| io_err(path, e))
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
    let transcripts = parse_gtf_file(gtf_path)?;
    Ok(ReferenceData {
        chroms,
        transcripts,
    })
}
