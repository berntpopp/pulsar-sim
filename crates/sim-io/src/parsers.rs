//! Parsers and writers for FASTA, GTF, VCF, and FASTQ/FASTQ.gz files.

use std::collections::{BTreeMap, HashMap};
use std::fmt::Write as _;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;

use flate2::Compression;
use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use rayon::prelude::*;
use sim_core::{
    Chrom, Exon, FastqRecord, FusionTruth, PhasedVariant, ReferenceData, SimError, SpliceEventKind,
    Strand, Transcript, derive_rng_seed,
};

use crate::bam::{is_bgzf_header, read_bgzf_batch};
use crate::io_err;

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
fn for_each_chunk(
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
                out.write_all(String::from_utf8_lossy(chunk).as_bytes())?;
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
        gtf.block(block);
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
struct GtfExon<'a> {
    chrom: &'a str,
    strand: Strand,
    exon: Exon,
    gene_id: String,
    tx_id: String,
    attrs: &'a str,
}

fn parse_gtf_exon(line: &str) -> Option<GtfExon<'_>> {
    let trimmed = line.trim();
    if trimmed.is_empty() || trimmed.starts_with('#') {
        return None;
    }
    let cols: Vec<&str> = trimmed.split('\t').collect();
    if cols.len() < 9 || cols[2] != "exon" {
        return None;
    }
    let start_1b: usize = cols[3].parse().unwrap_or(1);
    let end_1b: usize = cols[4].parse().unwrap_or(start_1b);
    let strand = if cols[6] == "-" {
        Strand::Minus
    } else {
        Strand::Plus
    };
    let (gene_id, tx_id) = extract_gtf_ids(cols[8]);
    Some(GtfExon {
        chrom: cols[0],
        strand,
        exon: Exon {
            start_0b: start_1b.saturating_sub(1),
            end_0b: end_1b,
        },
        gene_id,
        tx_id,
        attrs: cols[8],
    })
}

impl GtfBuilder {
    fn line(&mut self, line: &str) {
        if let Some(row) = parse_gtf_exon(line) {
            self.push(row);
        }
    }

    /// Parse a block of lines in parallel, then add them in file order.
    fn block(&mut self, block: &str) {
        let rows: Vec<Option<GtfExon<'_>>> = block.par_lines().map(parse_gtf_exon).collect();
        for row in rows.into_iter().flatten() {
            self.push(row);
        }
    }

    fn push(&mut self, row: GtfExon<'_>) {
        if let Some(&i) = self.by_id.get(&row.tx_id) {
            self.txs[i].exons.push(row.exon);
            return;
        }
        self.by_id.insert(row.tx_id.clone(), self.txs.len());
        let w = isoform_weight(row.attrs);
        self.txs.push(Transcript {
            tx_id: row.tx_id,
            gene_id: row.gene_id,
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

/// Parse a phased VCF (or `.vcf.gz`) file into `Vec<PhasedVariant>`.
pub fn parse_vcf_file(path: impl AsRef<Path>) -> Result<Vec<PhasedVariant>, SimError> {
    let mut out = Vec::new();
    for_each_chunk(path.as_ref(), |block| {
        // Parse lines in parallel; report the first bad line in file order.
        let rows: Vec<Result<Vec<PhasedVariant>, SimError>> = block
            .par_lines()
            .map(|l| {
                let mut v = Vec::new();
                vcf_line(l, 9, &mut v).map(|()| v)
            })
            .collect();
        for row in rows {
            out.extend(row?);
        }
        Ok(())
    })?;
    Ok(out)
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
        if let Some(head) = line.trim().strip_prefix("#CHROM") {
            if let Some(name) = sample {
                col = head
                    .split('\t')
                    .position(|c| c == name)
                    .ok_or_else(|| SimError::InvalidInput(format!("VCF has no sample '{name}'")))?;
            }
            continue;
        }
        vcf_line(line, col, &mut out)?;
    }
    Ok(out)
}

fn vcf_line(line: &str, col: usize, out: &mut Vec<PhasedVariant>) -> Result<(), SimError> {
    let trimmed = line.trim();
    if trimmed.is_empty() || trimmed.starts_with('#') {
        return Ok(());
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
    Ok(())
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
#[path = "parsers_tests.rs"]
mod tests;
