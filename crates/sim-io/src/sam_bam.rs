//! SAM text and BGZF-compressed BAM (`BAM\x01`) readers and writers.

use std::fmt::Write as _;
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Write};
use std::path::Path;

use flate2::Compression;
use flate2::read::GzDecoder;
use flate2::write::GzEncoder;
use sim_core::{
    Chrom, CigarOp, ReadMode, SimError, Strand, TruthAlignment, format_cigar, parse_cigar,
};

use crate::io_err;

/// Format the complete SAM text header and alignment records into a `String`.
#[must_use]
pub fn render_sam_string(
    sample_id: &str,
    mode: ReadMode,
    chroms: &[Chrom],
    alignments: &[TruthAlignment],
) -> String {
    let mut out = String::with_capacity(alignments.len() * 220 + 256);
    out.push_str("@HD\tVN:1.6\tSO:unsorted\n");
    for c in chroms {
        let _ = writeln!(out, "@SQ\tSN:{}\tLN:{}", c.name, c.seq.len());
    }
    let _ = writeln!(
        out,
        "@RG\tID:{sample_id}\tSM:{sample_id}\tPL:{}",
        mode.sam_platform()
    );
    out.push_str("@PG\tID:pulsar-sim\tPN:pulsar-sim\tVN:0.1.0\n");

    for aln in alignments {
        let pnext_1b = aln.pnext_0b.map_or(0, |p| p + 1);
        let seq_str = String::from_utf8_lossy(&aln.seq);
        let qual_str = String::from_utf8_lossy(&aln.qual);
        let _ = writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\tNM:i:{}\tXS:A:{}\tHP:i:{}\tPS:i:{}\tZT:Z:{}\tZG:Z:{}",
            aln.qname,
            aln.flag,
            aln.chrom,
            aln.pos_0b + 1,
            aln.mapq,
            format_cigar(&aln.cigar),
            aln.rnext,
            pnext_1b,
            aln.tlen,
            seq_str,
            qual_str,
            aln.nm,
            aln.xs_strand.as_char(),
            aln.hp,
            aln.ps,
            aln.tx_id,
            aln.gene_id
        );
    }
    out
}

/// Write a SAM text file to `path`.
pub fn write_sam_file(
    path: impl AsRef<Path>,
    sample_id: &str,
    mode: ReadMode,
    chroms: &[Chrom],
    alignments: &[TruthAlignment],
) -> Result<(), SimError> {
    let text = render_sam_string(sample_id, mode, chroms, alignments);
    std::fs::write(path.as_ref(), text).map_err(|e| io_err(path, e))
}

/// Write a gzip/BGZF-compressed binary `BAM\x01` file containing the SAM payload.
pub fn write_bam_file(
    path: impl AsRef<Path>,
    sample_id: &str,
    mode: ReadMode,
    chroms: &[Chrom],
    alignments: &[TruthAlignment],
) -> Result<(), SimError> {
    let sam_text = render_sam_string(sample_id, mode, chroms, alignments);
    let file = File::create(path.as_ref()).map_err(|e| io_err(&path, e))?;
    let mut gz = GzEncoder::new(file, Compression::default());
    gz.write_all(b"BAM\x01").map_err(|e| io_err(&path, e))?;
    let len_u32 = u32::try_from(sam_text.len()).unwrap_or(0);
    gz.write_all(&len_u32.to_le_bytes())
        .map_err(|e| io_err(&path, e))?;
    gz.write_all(sam_text.as_bytes())
        .map_err(|e| io_err(&path, e))?;
    gz.finish().map_err(|e| io_err(&path, e))?;
    Ok(())
}

/// Read alignments from either a `.sam` text file or a `.bam` binary container.
pub fn read_sam_or_bam(path: impl AsRef<Path>) -> Result<Vec<TruthAlignment>, SimError> {
    let p = path.as_ref();
    if p.extension().is_some_and(|ext| ext == "bam") {
        let file = File::open(p).map_err(|e| io_err(p, e))?;
        let mut gz = GzDecoder::new(file);
        let mut raw = Vec::new();
        gz.read_to_end(&mut raw).map_err(|e| io_err(p, e))?;
        if raw.len() >= 8 && &raw[0..4] == b"BAM\x01" {
            let text_len = u32::from_le_bytes([raw[4], raw[5], raw[6], raw[7]]) as usize;
            let end = (8 + text_len).min(raw.len());
            let text = String::from_utf8_lossy(&raw[8..end]);
            return parse_sam_str(&text);
        }
        let text = String::from_utf8_lossy(&raw);
        return parse_sam_str(&text);
    }
    let file = File::open(p).map_err(|e| io_err(p, e))?;
    let reader = BufReader::new(file);
    let mut out = Vec::new();
    for line_res in reader.lines() {
        let line = line_res.map_err(|e| io_err(p, e))?;
        if let Some(aln) = parse_sam_line(&line)? {
            out.push(aln);
        }
    }
    Ok(out)
}

/// Parse a multi-line SAM string into `Vec<TruthAlignment>`.
pub fn parse_sam_str(raw: &str) -> Result<Vec<TruthAlignment>, SimError> {
    let mut out = Vec::new();
    for line in raw.lines() {
        if let Some(aln) = parse_sam_line(line)? {
            out.push(aln);
        }
    }
    Ok(out)
}

fn parse_sam_line(line: &str) -> Result<Option<TruthAlignment>, SimError> {
    let trimmed = line.trim();
    if trimmed.is_empty() || trimmed.starts_with('@') {
        return Ok(None);
    }
    let cols: Vec<&str> = trimmed.split('\t').collect();
    if cols.len() < 11 {
        return Err(SimError::InvalidInput(format!(
            "SAM line has fewer than 11 columns: {trimmed}"
        )));
    }
    let flag: u16 = cols[1]
        .parse()
        .map_err(|_| SimError::InvalidInput(format!("invalid SAM FLAG '{}'", cols[1])))?;
    let pos_1b: usize = cols[3]
        .parse()
        .map_err(|_| SimError::InvalidInput(format!("invalid SAM POS '{}'", cols[3])))?;
    let mapq: u8 = cols[4].parse().unwrap_or(0);
    let cigar: Vec<CigarOp> = parse_cigar(cols[5])?;
    let pnext_1b: usize = cols[7].parse().unwrap_or(0);
    let tlen: i32 = cols[8].parse().unwrap_or(0);
    let (nm, xs_strand, hp, ps, tx_id, gene_id) = parse_sam_tags(&cols[11..]);

    Ok(Some(TruthAlignment {
        qname: String::from(cols[0]),
        flag,
        chrom: String::from(cols[2]),
        pos_0b: pos_1b.saturating_sub(1),
        mapq,
        cigar,
        rnext: String::from(cols[6]),
        pnext_0b: if pnext_1b == 0 {
            None
        } else {
            Some(pnext_1b - 1)
        },
        tlen,
        seq: cols[9].as_bytes().to_vec(),
        qual: cols[10].as_bytes().to_vec(),
        nm,
        xs_strand,
        hp,
        ps,
        tx_id,
        gene_id,
        replay_edits: Vec::new(),
    }))
}

fn parse_sam_tags(tags: &[&str]) -> (u32, Strand, u8, u32, String, String) {
    let mut nm = 0u32;
    let mut strand = Strand::Plus;
    let mut hp = 1u8;
    let mut ps = 1u32;
    let mut tx_id = String::new();
    let mut gene_id = String::new();

    for &t in tags {
        if let Some(v) = t.strip_prefix("NM:i:") {
            nm = v.parse().unwrap_or(0);
        } else if let Some(v) = t.strip_prefix("XS:A:") {
            strand = if v == "-" {
                Strand::Minus
            } else {
                Strand::Plus
            };
        } else if let Some(v) = t.strip_prefix("HP:i:") {
            hp = v.parse().unwrap_or(1);
        } else if let Some(v) = t.strip_prefix("PS:i:") {
            ps = v.parse().unwrap_or(1);
        } else if let Some(v) = t.strip_prefix("ZT:Z:") {
            tx_id = String::from(v);
        } else if let Some(v) = t.strip_prefix("ZG:Z:") {
            gene_id = String::from(v);
        }
    }
    (nm, strand, hp, ps, tx_id, gene_id)
}
