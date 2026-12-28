//! Parsers and writers for FASTA, GTF, VCF, and FASTQ/FASTQ.gz files.

use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;

use flate2::Compression;
use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use rayon::prelude::*;
use sim_core::{
    Chrom, Exon, FastqRecord, ReferenceData, SimError, SpliceEventKind, Strand, Transcript,
};

use crate::bam::{is_bgzf_header, read_bgzf_batch};
use crate::io_err;
pub(crate) use crate::vcf::parse_vcf_record;
pub use crate::vcf::{parse_vcf_column, parse_vcf_file, parse_vcf_str, write_vcf_file};

/// Read a text file, transparently decompressing gzip / BGZF (detected by magic bytes).
pub fn read_text_file(path: impl AsRef<Path>) -> Result<String, SimError> {
    let p = path.as_ref();
    let bytes = std::fs::read(p).map_err(|e| io_err(p, e))?;
    if bytes.starts_with(&[0x1f, 0x8b]) {
        let mut out = String::new();
        MultiGzDecoder::new(bytes.as_slice())
            .read_to_string(&mut out)
            .map_err(|e| io_err(p, e))?;
        return Ok(out);
    }
    String::from_utf8(bytes)
        .map_err(|e| SimError::InvalidInput(format!("{} is not UTF-8 text: {e}", p.display())))
}

/// Bytes of whole lines handed to the callback of [`for_each_chunk`] at a time (small in tests,
/// so blocks without a FASTA header and block edges are exercised).
const CHUNK_BYTES: usize = if cfg!(test) { 4096 } else { 8 << 20 };

/// Call `f` on consecutive ~8 MiB blocks of whole lines of a text file (gzip / BGZF detected by
/// magic bytes), so the whole file is never held in memory; `block.lines()` over all blocks yields
/// the same lines as `str::lines` over the whole file.
pub(crate) fn for_each_chunk(
    p: &Path,
    mut f: impl FnMut(&str) -> Result<(), SimError>,
) -> Result<(), SimError> {
    let mut file = BufReader::with_capacity(1 << 20, File::open(p).map_err(|e| io_err(p, e))?);
    let head = file.fill_buf().map_err(|e| io_err(p, e))?;
    if is_bgzf_header(head) {
        return bgzf_chunks(p, file, f);
    }
    let gz = head.starts_with(&[0x1f, 0x8b]);
    let mut rd: Box<dyn BufRead> = if gz {
        Box::new(BufReader::with_capacity(1 << 20, MultiGzDecoder::new(file)))
    } else {
        Box::new(file)
    };
    let mut block = String::with_capacity(CHUNK_BYTES + (1 << 16));
    loop {
        block.clear();
        while block.len() < CHUNK_BYTES && rd.read_line(&mut block).map_err(|e| io_err(p, e))? > 0 {
        }
        if block.is_empty() {
            return Ok(());
        }
        f(&block)?;
    }
}

/// [`for_each_chunk`] for BGZF input: batches of blocks are inflated in parallel, then handed
/// on in whole lines. `ponytail:` a block whose extra field holds more than `BC` is rejected.
fn bgzf_chunks(
    p: &Path,
    mut file: impl Read,
    mut f: impl FnMut(&str) -> Result<(), SimError>,
) -> Result<(), SimError> {
    let mut text: Vec<u8> = Vec::new();
    loop {
        let batch = read_bgzf_batch(&mut file).map_err(|e| io_err(p, e))?;
        let done = batch.is_empty();
        text.extend_from_slice(&batch);
        let cut = if done {
            text.len()
        } else {
            text.iter().rposition(|&b| b == b'\n').map_or(0, |i| i + 1)
        };
        let block = std::str::from_utf8(&text[..cut]).map_err(|e| {
            SimError::InvalidInput(format!("{} is not UTF-8 text: {e}", p.display()))
        })?;
        if !block.is_empty() {
            f(block)?;
        }
        text.drain(..cut);
        if done {
            return Ok(());
        }
    }
}

/// Parse a FASTA (or `.fa.gz`) file from disk into `Vec<Chrom>`.
pub fn parse_fasta_file(path: impl AsRef<Path>) -> Result<Vec<Chrom>, SimError> {
    let mut fa = FastaBuilder::default();
    for_each_chunk(path.as_ref(), |block| {
        fa.block(block);
        Ok(())
    })?;
    fa.finish()
}

/// Parse a FASTQ(.gz) file (4-line records) into `Vec<FastqRecord>`.
pub fn read_fastq_file(path: impl AsRef<Path>) -> Result<Vec<FastqRecord>, SimError> {
    read_fastq_file_limited(path, usize::MAX)
}

/// Stream up to `max_reads` 4-line records from a FASTQ(.gz) file without buffering the whole file.
pub fn read_fastq_file_limited(
    path: impl AsRef<Path>,
    max_reads: usize,
) -> Result<Vec<FastqRecord>, SimError> {
    let p = path.as_ref();
    let mut file = BufReader::with_capacity(1 << 18, File::open(p).map_err(|e| io_err(p, e))?);
    let gz = file
        .fill_buf()
        .map_err(|e| io_err(p, e))?
        .starts_with(&[0x1f, 0x8b]);
    let mut rd: Box<dyn BufRead> = if gz {
        Box::new(BufReader::with_capacity(1 << 18, MultiGzDecoder::new(file)))
    } else {
        Box::new(file)
    };
    let (mut out, mut h, mut s, mut plus, mut q) = (
        Vec::with_capacity(max_reads.min(4096)),
        String::new(),
        String::new(),
        String::new(),
        String::new(),
    );
    while out.len() < max_reads {
        h.clear();
        s.clear();
        plus.clear();
        q.clear();
        if rd.read_line(&mut h).map_err(|e| io_err(p, e))? == 0
            || rd.read_line(&mut s).map_err(|e| io_err(p, e))? == 0
            || rd.read_line(&mut plus).map_err(|e| io_err(p, e))? == 0
            || rd.read_line(&mut q).map_err(|e| io_err(p, e))? == 0
        {
            break;
        }
        let head = h.trim_end_matches(['\r', '\n']);
        let name = head
            .strip_prefix('@')
            .ok_or_else(|| SimError::InvalidInput(format!("FASTQ record without '@': {head}")))?;
        let seq = s.trim_end_matches(['\r', '\n']);
        let qual = q.trim_end_matches(['\r', '\n']);
        if seq.len() != qual.len() {
            return Err(SimError::InvalidInput(format!(
                "FASTQ seq/qual length mismatch: {name}"
            )));
        }
        out.push(FastqRecord {
            name: String::from(name.split_whitespace().next().unwrap_or(name)),
            seq: seq.as_bytes().to_vec(),
            qual: qual.as_bytes().to_vec(),
        });
    }
    Ok(out)
}

/// Parse FASTA text into `Vec<Chrom>`.
pub fn parse_fasta_str(raw: &str) -> Result<Vec<Chrom>, SimError> {
    let mut fa = FastaBuilder::default();
    raw.lines().for_each(|l| fa.line(l));
    fa.finish()
}

#[derive(Default)]
struct FastaBuilder {
    chroms: Vec<Chrom>,
    name: String,
    seq: Vec<u8>,
}

impl FastaBuilder {
    fn line(&mut self, line: &str) {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            return;
        }
        if let Some(header) = trimmed.strip_prefix('>') {
            self.flush();
            self.name = String::from(header.split_whitespace().next().unwrap_or("chr1"));
        } else {
            self.seq
                .extend(trimmed.bytes().map(|b| b.to_ascii_uppercase()));
        }
    }

    /// Same as `line` on every line; header-free blocks are uppercased in parallel pieces.
    fn block(&mut self, block: &str) {
        if block.contains('>') {
            block.lines().for_each(|l| self.line(l));
            return;
        }
        let pieces: Vec<Vec<u8>> = block
            .par_lines()
            .fold(Vec::new, |mut seq, l| {
                seq.extend(l.trim().bytes().map(|b| b.to_ascii_uppercase()));
                seq
            })
            .collect();
        for piece in pieces {
            self.seq.extend_from_slice(&piece);
        }
    }

    fn flush(&mut self) {
        if !self.name.is_empty() {
            self.seq.shrink_to_fit();
            self.chroms.push(Chrom {
                name: std::mem::take(&mut self.name),
                seq: std::mem::take(&mut self.seq),
            });
        }
    }

    fn finish(mut self) -> Result<Vec<Chrom>, SimError> {
        self.flush();
        if self.chroms.is_empty() {
            return Err(SimError::InvalidInput(String::from("empty FASTA input")));
        }
        Ok(self.chroms)
    }
}

/// Write `Chrom` records to a FASTA file.
pub fn write_fasta_file(path: impl AsRef<Path>, chroms: &[Chrom]) -> Result<(), SimError> {
    let p = path.as_ref();
    let write = || -> std::io::Result<()> {
        let mut out = BufWriter::with_capacity(1 << 20, File::create(p)?);
        for c in chroms {
            writeln!(out, ">{}", c.name)?;
            for chunk in c.seq.chunks(80) {
                out.write_all(chunk)?;
                out.write_all(b"\n")?;
            }
        }
        out.flush()
    };
    write().map_err(|e| io_err(p, e))
}

/// Parse a GTF (or `.gtf.gz`) file into `Vec<Transcript>`.
pub fn parse_gtf_file(path: impl AsRef<Path>) -> Result<Vec<Transcript>, SimError> {
    let mut gtf = GtfBuilder::default();
    for_each_chunk(path.as_ref(), |block| {
        gtf.block(block, None);
        Ok(())
    })?;
    gtf.finish()
}

/// Parse GTF exon lines into `Vec<Transcript>` (input transcript order, exons sorted ascending).
pub fn parse_gtf_str(raw: &str) -> Result<Vec<Transcript>, SimError> {
    let mut gtf = GtfBuilder::default();
    raw.lines().for_each(|l| gtf.line(l));
    gtf.finish()
}

#[derive(Default)]
struct GtfBuilder {
    txs: Vec<Transcript>,
    by_id: HashMap<String, usize>,
}

/// One GTF exon line, parsed without touching the builder state.
#[derive(Clone, Copy)]
struct GtfExon<'a> {
    chrom: &'a str,
    strand: Strand,
    exon: Exon,
    gene_id: &'a str,
    tx_id: &'a str,
    attrs: &'a str,
}

/// One parsed GTF `exon` or `CDS` row, borrowing directly from the chunk buffer.
enum GtfRow<'a> {
    Exon(GtfExon<'a>),
    Cds {
        tx_id: &'a str,
        start_0b: usize,
        end_0b: usize,
    },
}

fn parse_gtf_row(line: &str) -> Option<GtfRow<'_>> {
    let trimmed = line.trim();
    if trimmed.is_empty() || trimmed.starts_with('#') {
        return None;
    }
    let mut cols = trimmed.split('\t');
    let chrom = cols.next()?;
    let _source = cols.next()?;
    let feat = cols.next()?;
    if feat != "exon" && feat != "CDS" {
        return None;
    }
    let s_str = cols.next()?;
    let e_str = cols.next()?;
    let _score = cols.next()?;
    let strand_str = cols.next()?;
    let _frame = cols.next()?;
    let attrs = cols.next()?;
    if feat == "CDS" {
        let (Ok(s), Ok(e)) = (s_str.parse::<usize>(), e_str.parse::<usize>()) else {
            return None;
        };
        let (_, tx_id) = extract_gtf_ids(attrs);
        return Some(GtfRow::Cds {
            tx_id,
            start_0b: s.saturating_sub(1),
            end_0b: e,
        });
    }
    let start_1b: usize = s_str.parse().unwrap_or(1);
    let end_1b: usize = e_str.parse().unwrap_or(start_1b);
    let strand = if strand_str == "-" {
        Strand::Minus
    } else {
        Strand::Plus
    };
    let (gene_id, tx_id) = extract_gtf_ids(attrs);
    Some(GtfRow::Exon(GtfExon {
        chrom,
        strand,
        exon: Exon {
            start_0b: start_1b.saturating_sub(1),
            end_0b: end_1b,
        },
        gene_id,
        tx_id,
        attrs,
    }))
}

fn push_cds(
    cds: &mut BTreeMap<String, (usize, usize)>,
    tx_id: &str,
    start_0b: usize,
    end_0b: usize,
) {
    if let Some(span) = cds.get_mut(tx_id) {
        *span = (span.0.min(start_0b), span.1.max(end_0b));
    } else {
        cds.insert(String::from(tx_id), (start_0b, end_0b));
    }
}

impl GtfBuilder {
    fn line(&mut self, line: &str) {
        if let Some(GtfRow::Exon(row)) = parse_gtf_row(line) {
            self.push(row);
        }
    }

    /// Parse a block of lines in parallel, then add them in file order.
    fn block(&mut self, block: &str, mut cds: Option<&mut BTreeMap<String, (usize, usize)>>) {
        let rows: Vec<Option<GtfRow<'_>>> = block.par_lines().map(parse_gtf_row).collect();
        for row in rows.into_iter().flatten() {
            match row {
                GtfRow::Exon(e) => self.push(e),
                GtfRow::Cds {
                    tx_id,
                    start_0b,
                    end_0b,
                } => {
                    if let Some(map) = cds.as_deref_mut() {
                        push_cds(map, tx_id, start_0b, end_0b);
                    }
                }
            }
        }
    }

    fn push(&mut self, row: GtfExon<'_>) {
        if let Some(&i) = self.by_id.get(row.tx_id) {
            self.txs[i].exons.push(row.exon);
            return;
        }
        let tx_id = String::from(row.tx_id);
        self.by_id.insert(tx_id.clone(), self.txs.len());
        let w = isoform_weight(row.attrs);
        self.txs.push(Transcript {
            tx_id,
            gene_id: String::from(row.gene_id),
            chrom: String::from(row.chrom),
            strand: row.strand,
            exons: vec![row.exon],
            event_kind: SpliceEventKind::Annotated,
            baseline_psi: w,
            psi_h1: w,
            psi_h2: w,
            nmd_survival: 1.0,
            hap_survival: (1.0, 1.0),
            is_annotated: true,
        });
    }

    fn finish(mut self) -> Result<Vec<Transcript>, SimError> {
        for tx in &mut self.txs {
            tx.exons.sort_by_key(|e| e.start_0b);
        }
        if self.txs.is_empty() {
            return Err(SimError::InvalidInput(String::from(
                "GTF contains no exon records",
            )));
        }
        Ok(self.txs)
    }
}

/// Gene types that are not poly(A)+ and are depleted from poly(A)-selected libraries.
const NON_POLYA_ATTRS: [&str; 10] = [
    "gene_type \"snRNA\"",
    "gene_type \"snoRNA\"",
    "gene_type \"miRNA\"",
    "gene_type \"misc_RNA\"",
    "gene_type \"scaRNA\"",
    "gene_type \"rRNA\"",
    "gene_type \"rRNA_pseudogene\"",
    "gene_type \"Mt_tRNA\"",
    "gene_type \"Mt_rRNA\"",
    "gene_type \"vault_RNA\"",
];

/// Relative isoform weight from GENCODE attributes (`1.0` when the GTF has no such tags).
fn isoform_weight(attrs: &str) -> f64 {
    if NON_POLYA_ATTRS.iter().any(|t| attrs.contains(t)) {
        return 0.01;
    }
    let mut w = if attrs.contains("tag \"Ensembl_canonical\"") {
        10.0
    } else {
        1.0
    };
    if attrs.contains("transcript_type \"retained_intron\"") {
        w *= 0.3;
    }
    w
}

fn extract_gtf_ids(attrs: &str) -> (&str, &str) {
    let (mut gene_id, mut tx_id) = ("GENE1", "TX1");
    for part in attrs.split(';') {
        let p = part.trim();
        if let Some(rest) = p
            .strip_prefix("gene_id")
            .filter(|r| r.starts_with([' ', '\t', '=']))
        {
            gene_id = rest.trim().trim_start_matches('=').trim().trim_matches('"');
        } else if let Some(rest) = p
            .strip_prefix("transcript_id")
            .filter(|r| r.starts_with([' ', '\t', '=']))
        {
            tx_id = rest.trim().trim_start_matches('=').trim().trim_matches('"');
        }
    }
    (gene_id, tx_id)
}

/// Write transcripts to a GTF file.
pub fn write_gtf_file<'a>(
    path: impl AsRef<Path>,
    transcripts: impl IntoIterator<Item = &'a Transcript>,
) -> Result<(), SimError> {
    let p = path.as_ref();
    let write = || -> std::io::Result<()> {
        let mut out = BufWriter::with_capacity(1 << 20, File::create(p)?);
        out.write_all(b"#!gtf-version 2.2\n")?;
        for tx in transcripts {
            for (idx, exon) in tx.exons.iter().enumerate() {
                writeln!(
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
                )?;
            }
        }
        out.flush()
    };
    write().map_err(|e| io_err(p, e))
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
    let (mut gtf, mut cds) = (GtfBuilder::default(), BTreeMap::new());
    for_each_chunk(gtf_path, |block| {
        gtf.block(block, Some(&mut cds));
        Ok(())
    })?;
    Ok(ReferenceData {
        chroms,
        transcripts: gtf.finish()?,
        cds,
    })
}

/// Genomic CDS span `[start_0b, end_0b)` per `transcript_id` from GTF `CDS` lines.
#[must_use]
pub fn parse_gtf_cds(raw: &str) -> BTreeMap<String, (usize, usize)> {
    let mut cds = BTreeMap::new();
    for line in raw.lines() {
        if let Some(GtfRow::Cds {
            tx_id,
            start_0b,
            end_0b,
        }) = parse_gtf_row(line)
        {
            push_cds(&mut cds, tx_id, start_0b, end_0b);
        }
    }
    cds
}

#[cfg(test)]
#[path = "parsers_tests.rs"]
mod tests;
