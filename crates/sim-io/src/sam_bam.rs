//! SAM text and BGZF-compressed BAM (`BAM\x01`) readers and writers.

use std::collections::HashMap;
use std::fmt::Write as _;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;

use sim_core::{
    Chrom, CigarOp, ReadMode, SimError, Strand, TruthAlignment, parse_cigar, write_cigar,
};

use crate::bam::{BGZF_EOF, decode_bam, encode_bam_header, encode_bam_record, write_bgzf_blocks};
use crate::bgzf::{BamView, BgzfReader, visit_bam_records};
use crate::io_err;

/// Format the SAM text header (`@HD`, `@SQ`, `@RG`, `@PG`).
#[must_use]
pub fn render_sam_header(sample_id: &str, mode: ReadMode, chroms: &[Chrom]) -> String {
    let mut out = String::with_capacity(64 * chroms.len() + 256);
    out.push_str("@HD\tVN:1.6\tSO:unsorted\n");
    for c in chroms {
        let _ = writeln!(out, "@SQ\tSN:{}\tLN:{}", c.name, c.seq.len());
    }
    let _ = writeln!(
        out,
        "@RG\tID:{sample_id}\tSM:{sample_id}\tPL:{}",
        mode.sam_platform()
    );
    out.push_str(concat!(
        "@PG\tID:pulsar-sim\tPN:pulsar-sim\tVN:",
        env!("CARGO_PKG_VERSION"),
        "\n"
    ));
    out
}

/// Append one SAM text alignment line (with truth tags) to `out`.
pub fn render_sam_record(aln: &TruthAlignment, out: &mut String) {
    let pnext_1b = aln.pnext_0b.map_or(0, |p| p + 1);
    let _ = write!(
        out,
        "{}\t{}\t{}\t{}\t{}\t",
        aln.qname,
        aln.flag,
        aln.chrom,
        aln.pos_0b + 1,
        aln.mapq,
    );
    write_cigar(&aln.cigar, out);
    let _ = write!(out, "\t{}\t{pnext_1b}\t{}\t", aln.rnext, aln.tlen);
    out.push_str(&String::from_utf8_lossy(&aln.seq));
    out.push('\t');
    out.push_str(&String::from_utf8_lossy(&aln.qual));
    let _ = write!(
        out,
        "\tNM:i:{}\tXS:A:{}\tHP:i:{}\tPS:i:{}\tZT:Z:{}\tZG:Z:{}",
        aln.nm,
        aln.xs_strand.as_char(),
        aln.hp,
        aln.ps,
        aln.tx_id,
        aln.gene_id,
    );
    if !aln.sa.is_empty() {
        let _ = write!(out, "\tSA:Z:{}", aln.sa);
    }
    out.push('\n');
}

/// Format the complete SAM text header and alignment records into a `String`.
#[must_use]
pub fn render_sam_string(
    sample_id: &str,
    mode: ReadMode,
    chroms: &[Chrom],
    alignments: &[TruthAlignment],
) -> String {
    let mut out = render_sam_header(sample_id, mode, chroms);
    out.reserve(alignments.len() * 220);
    for aln in alignments {
        render_sam_record(aln, &mut out);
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

/// Write a spec-conformant BGZF-compressed BAM file.
pub fn write_bam_file(
    path: impl AsRef<Path>,
    sample_id: &str,
    mode: ReadMode,
    chroms: &[Chrom],
    alignments: &[TruthAlignment],
) -> Result<(), SimError> {
    let p = path.as_ref();
    let ref_ids: HashMap<&str, i32> = chroms
        .iter()
        .enumerate()
        .map(|(i, c)| (c.name.as_str(), i32::try_from(i).unwrap_or(i32::MAX)))
        .collect();
    let mut data = encode_bam_header(&render_sam_header(sample_id, mode, chroms), chroms);
    for aln in alignments {
        encode_bam_record(aln, &ref_ids, &mut data)?;
    }
    let mut file = BufWriter::new(File::create(p).map_err(|e| io_err(p, e))?);
    write_bgzf_blocks(&mut file, &data).map_err(|e| io_err(p, e))?;
    file.write_all(&BGZF_EOF).map_err(|e| io_err(p, e))?;
    file.flush().map_err(|e| io_err(p, e))
}

/// Stream the first `max_records` primary mapped records (`flag & 0x904 == 0`) of a SAM/BAM.
pub fn read_primary_alignments(
    path: impl AsRef<Path>,
    max_records: usize,
) -> Result<Vec<TruthAlignment>, SimError> {
    let p = path.as_ref();
    let primary = |a: &TruthAlignment| a.flag & 0x904 == 0;
    if p.extension().is_some_and(|ext| ext == "bam") {
        let file = File::open(p).map_err(|e| io_err(p, e))?;
        let reader = BgzfReader::new(BufReader::with_capacity(1 << 20, file));
        return crate::bam::decode_bam_filtered(reader, max_records, primary);
    }
    let reader = BufReader::new(File::open(p).map_err(|e| io_err(p, e))?);
    let mut out = Vec::new();
    for line_res in reader.lines() {
        if out.len() >= max_records {
            break;
        }
        let line = line_res.map_err(|e| io_err(p, e))?;
        if let Some(aln) = parse_sam_line(&line)?.filter(primary) {
            out.push(aln);
        }
    }
    Ok(out)
}

/// Read alignments from either a `.sam` text file or a `.bam` binary container.
pub fn read_sam_or_bam(path: impl AsRef<Path>) -> Result<Vec<TruthAlignment>, SimError> {
    let p = path.as_ref();
    if p.extension().is_some_and(|ext| ext == "bam") {
        let file = File::open(p).map_err(|e| io_err(p, e))?;
        return decode_bam(BgzfReader::new(BufReader::with_capacity(1 << 20, file)));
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

/// Stream every record of a `.sam` or `.bam` file through `on_record` without retaining records.
pub fn visit_sam_or_bam(
    path: impl AsRef<Path>,
    need_seq: impl Fn(u16, &str) -> bool,
    mut on_record: impl FnMut(&BamView<'_>),
) -> Result<(), SimError> {
    let p = path.as_ref();
    if p.extension().is_some_and(|ext| ext == "bam") {
        let file = File::open(p).map_err(|e| io_err(p, e))?;
        let reader = BgzfReader::new(BufReader::with_capacity(1 << 20, file));
        return visit_bam_records(reader, need_seq, on_record);
    }
    let reader = BufReader::with_capacity(1 << 20, File::open(p).map_err(|e| io_err(p, e))?);
    let mut cigar_buf = Vec::new();
    for line_res in reader.lines() {
        let line = line_res.map_err(|e| io_err(p, e))?;
        let Some(aln) = parse_sam_line(&line)? else {
            continue;
        };
        cigar_buf.clear();
        cigar_buf.extend(aln.cigar.iter().map(|op| {
            let len = u32::try_from(op.len()).unwrap_or(u32::MAX >> 4);
            (len << 4) | op.bam_op_code()
        }));
        let seq = if need_seq(aln.flag, &aln.chrom) {
            aln.seq.as_slice()
        } else {
            &[]
        };
        on_record(&BamView {
            qname: aln.qname.as_bytes(),
            ref_id: -1,
            chrom: &aln.chrom,
            pos_0b: aln.pos_0b,
            flag: aln.flag,
            nm: aln.nm,
            hp: aln.hp,
            ps: aln.ps,
            gene_id: &aln.gene_id,
            cigar_u32: &cigar_buf,
            seq,
        });
    }
    Ok(())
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
        sa: String::new(),
    }))
}

fn parse_sam_tags(tags: &[&str]) -> (u32, Strand, u8, u32, String, String) {
    let mut nm = 0u32;
    let mut strand = Strand::Plus;
    let mut hp = 0u8;
    let mut ps = 0u32;
    let mut tx_id = String::new();
    let mut gene_id = String::new();

    for &t in tags {
        if let Some(v) = t.strip_prefix("NM:i:") {
            nm = v.parse().unwrap_or(0);
        } else if let Some(v) = t.strip_prefix("XS:A:").or_else(|| t.strip_prefix("ts:A:")) {
            strand = if v == "-" {
                Strand::Minus
            } else {
                Strand::Plus
            };
        } else if let Some(v) = t.strip_prefix("HP:i:") {
            hp = v.parse().unwrap_or(0);
        } else if let Some(v) = t.strip_prefix("PS:i:") {
            ps = v.parse().unwrap_or(0);
        } else if let Some(v) = t.strip_prefix("ZT:Z:") {
            tx_id = String::from(v);
        } else if let Some(v) = t.strip_prefix("ZG:Z:") {
            gene_id = String::from(v);
        }
    }
    (nm, strand, hp, ps, tx_id, gene_id)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sam_and_bam_agree_on_missing_hp_ps_and_ts_strand() {
        let sam = "@SQ\tSN:chr1\tLN:1000\n\
                   r1\t0\tchr1\t10\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tNM:i:0\tts:A:-\n\
                   r2\t0\tchr1\t20\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tNM:i:0\tHP:i:2\tPS:i:99\n";
        let alns = parse_sam_str(sam).expect("sam");
        assert_eq!(
            (alns[0].hp, alns[0].ps, alns[0].xs_strand),
            (0, 0, Strand::Minus)
        );
        assert_eq!((alns[1].hp, alns[1].ps), (2, 99));
        let dir = std::env::temp_dir().join("pulsar_sim_sam_bam_parity");
        std::fs::create_dir_all(&dir).expect("dir");
        let bam_path = dir.join("t.bam");
        let chroms = vec![Chrom {
            name: String::from("chr1"),
            seq: vec![b'A'; 1000],
        }];
        write_bam_file(&bam_path, "S", ReadMode::Sr, &chroms, &alns).expect("write bam");
        let back = read_sam_or_bam(&bam_path).expect("read bam");
        assert_eq!(
            (back[0].hp, back[0].ps, back[0].xs_strand),
            (0, 0, Strand::Minus)
        );
        assert_eq!((back[1].hp, back[1].ps), (2, 99));
        let _ = std::fs::remove_dir_all(&dir);
    }
}
