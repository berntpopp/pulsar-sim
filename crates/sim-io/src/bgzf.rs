//! Parallel BGZF reader with transparent fallback for non-standard `XLEN != 6` or plain gzip,
//! plus zero-allocation streaming BAM record visitation for `sim-score`.

use std::io::{self, Cursor, Read};

use flate2::read::{GzDecoder, MultiGzDecoder};
use rayon::prelude::*;
use sim_core::SimError;

use crate::bam::{decode_tags_view, is_bgzf_header, le_i32, le_u16, read_len, skip};

/// BGZF blocks inflated per batch in parallel (~64 KiB each; tiny in tests to cross boundaries).
const BGZF_BATCH_BLOCKS: usize = if cfg!(test) { 2 } else { 512 };

enum Source<R> {
    Bgzf(R),
    Gz(Box<MultiGzDecoder<io::Chain<Cursor<Vec<u8>>, R>>>),
    Done,
}

/// Streaming gzip / BGZF reader: inflates canonical BGZF blocks in parallel via Rayon and
/// transparently falls back to `MultiGzDecoder` on `XLEN != 6`, extra subfields, or plain gzip.
pub struct BgzfReader<R> {
    src: Source<R>,
    buf: Vec<u8>,
    pos: usize,
}

impl<R> std::fmt::Debug for BgzfReader<R> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("BgzfReader")
            .field("buffered", &(self.buf.len() - self.pos))
            .finish_non_exhaustive()
    }
}

impl<R: Read> BgzfReader<R> {
    /// Wrap a gzip or BGZF byte stream.
    #[must_use]
    pub const fn new(inner: R) -> Self {
        Self {
            src: Source::Bgzf(inner),
            buf: Vec::new(),
            pos: 0,
        }
    }

    fn refill(&mut self) -> io::Result<()> {
        self.buf.clear();
        self.pos = 0;
        loop {
            match std::mem::replace(&mut self.src, Source::Done) {
                Source::Done => return Ok(()),
                Source::Gz(mut gz) => {
                    self.buf.resize(1 << 16, 0);
                    let n = gz.read(&mut self.buf)?;
                    self.buf.truncate(n);
                    if n > 0 {
                        self.src = Source::Gz(gz);
                    }
                    return Ok(());
                }
                Source::Bgzf(mut r) => {
                    let (blocks, fallback) = read_bgzf_blocks(&mut r)?;
                    self.src = match fallback {
                        Some(prefix) => {
                            Source::Gz(Box::new(MultiGzDecoder::new(Cursor::new(prefix).chain(r))))
                        }
                        None if blocks.is_empty() => Source::Done,
                        None => Source::Bgzf(r),
                    };
                    if !blocks.is_empty() {
                        inflate_blocks(&blocks, &mut self.buf)?;
                        if !self.buf.is_empty() {
                            return Ok(());
                        }
                    }
                }
            }
        }
    }
}

impl<R: Read> Read for BgzfReader<R> {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if out.is_empty() {
            return Ok(0);
        }
        if self.pos >= self.buf.len() {
            self.refill()?;
            if self.buf.is_empty() {
                return Ok(0);
            }
        }
        let n = out.len().min(self.buf.len() - self.pos);
        out[..n].copy_from_slice(&self.buf[self.pos..self.pos + n]);
        self.pos += n;
        Ok(n)
    }
}

type BgzfBatch = (Vec<Vec<u8>>, Option<Vec<u8>>);

/// Read up to `BGZF_BATCH_BLOCKS` canonical BGZF blocks; returns any non-canonical header bytes
/// so the caller can seamlessly hand the remaining stream to `MultiGzDecoder`.
fn read_bgzf_blocks(r: &mut impl Read) -> io::Result<BgzfBatch> {
    let mut blocks = Vec::new();
    while blocks.len() < BGZF_BATCH_BLOCKS {
        let mut head = [0u8; 18];
        let n = read_up_to(r, &mut head)?;
        if n == 0 {
            return Ok((blocks, None));
        }
        let bsize = if n == 18 {
            usize::from(u16::from_le_bytes([head[16], head[17]])) + 1
        } else {
            0
        };
        if n < 18 || !is_bgzf_header(&head) || bsize < 26 {
            return Ok((blocks, Some(head[..n].to_vec())));
        }
        let mut block = Vec::with_capacity(bsize);
        block.extend_from_slice(&head);
        block.resize(bsize, 0);
        r.read_exact(&mut block[18..])?;
        blocks.push(block);
    }
    Ok((blocks, None))
}

fn read_up_to(r: &mut impl Read, buf: &mut [u8]) -> io::Result<usize> {
    let mut filled = 0;
    while filled < buf.len() {
        match r.read(&mut buf[filled..]) {
            Ok(0) => break,
            Ok(n) => filled += n,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    Ok(filled)
}

fn inflate_blocks(blocks: &[Vec<u8>], out: &mut Vec<u8>) -> io::Result<()> {
    let parts: Vec<Vec<u8>> = blocks
        .par_iter()
        .map(|b| {
            let mut v = Vec::with_capacity(1 << 16);
            GzDecoder::new(b.as_slice()).read_to_end(&mut v).map(|_| v)
        })
        .collect::<io::Result<_>>()?;
    out.reserve(parts.iter().map(Vec::len).sum());
    for p in parts {
        out.extend_from_slice(&p);
    }
    Ok(())
}

/// Borrowed view of one BAM/SAM alignment record (zero per-record heap allocations on BAM).
#[derive(Debug)]
pub struct BamView<'a> {
    /// Read name bytes.
    pub qname: &'a [u8],
    /// BAM reference index (`-1` if unmapped/unknown).
    pub ref_id: i32,
    /// Reference chromosome name (`"*"` if unmapped).
    pub chrom: &'a str,
    /// 0-based leftmost mapping position.
    pub pos_0b: usize,
    /// SAM/BAM bitwise flag.
    pub flag: u16,
    /// `NM:i` edit distance.
    pub nm: u32,
    /// `HP:i` haplotype tag (`0` if absent).
    pub hp: u8,
    /// `PS:i` phase set tag (`0` if absent).
    pub ps: u32,
    /// `ZG:Z` gene id tag (empty if absent).
    pub gene_id: &'a str,
    /// Raw BAM-packed 32-bit CIGAR operations `(len << 4) | op_code`.
    pub cigar_u32: &'a [u32],
    /// Uppercase ASCII read sequence (populated only when `need_seq` returns `true`).
    pub seq: &'a [u8],
}

const SEQ_NT16: &[u8; 16] = b"=ACMGRSVTWYHKDBN";

/// Stream every record of a decompressed BAM stream through `on_record` with reused scratch buffers.
pub fn visit_bam_records(
    mut r: impl Read,
    need_seq: impl Fn(u16, &str) -> bool,
    mut on_record: impl FnMut(&BamView<'_>),
) -> Result<(), SimError> {
    let bad = |m: &str| SimError::InvalidInput(format!("malformed BAM: {m}"));
    let mut magic = [0u8; 4];
    r.read_exact(&mut magic).map_err(|_| bad("missing magic"))?;
    if &magic != b"BAM\x01" {
        return Err(bad("bad magic"));
    }
    let l_text = read_len(&mut r)?;
    skip(&mut r, l_text)?;
    let n_ref = read_len(&mut r)?;
    let mut names = Vec::with_capacity(n_ref);
    for _ in 0..n_ref {
        let l_name = read_len(&mut r)?;
        let mut name = vec![0u8; l_name];
        r.read_exact(&mut name)
            .map_err(|_| bad("truncated ref name"))?;
        name.pop();
        names.push(String::from_utf8_lossy(&name).into_owned());
        read_len(&mut r)?;
    }
    let (mut rec, mut cigar_buf, mut seq_buf) = (Vec::new(), Vec::new(), Vec::new());
    loop {
        let mut len4 = [0u8; 4];
        match r.read_exact(&mut len4) {
            Ok(()) => {}
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof => break,
            Err(_) => return Err(bad("read error")),
        }
        let block_len = usize::try_from(i32::from_le_bytes(len4)).map_err(|_| bad("block"))?;
        rec.resize(block_len, 0);
        r.read_exact(&mut rec)
            .map_err(|_| bad("truncated record"))?;
        decode_bam_view(
            &rec,
            &names,
            &need_seq,
            (&mut cigar_buf, &mut seq_buf),
            &mut on_record,
        )
        .ok_or_else(|| bad("record fields"))?;
    }
    Ok(())
}

fn decode_bam_view(
    rec: &[u8],
    names: &[String],
    need_seq: &impl Fn(u16, &str) -> bool,
    (cigar_buf, seq_buf): (&mut Vec<u32>, &mut Vec<u8>),
    on_record: &mut impl FnMut(&BamView<'_>),
) -> Option<()> {
    let ref_id = le_i32(rec, 0)?;
    let pos = le_i32(rec, 4)?;
    let l_name = usize::from(*rec.get(8)?);
    let n_cigar = usize::from(le_u16(rec, 12)?);
    let flag = le_u16(rec, 14)?;
    let l_seq = usize::try_from(le_i32(rec, 16)?).ok()?;
    let mut at = 32;
    let qname = rec.get(at..at + l_name.checked_sub(1)?)?;
    at += l_name;
    let raw_cigar = rec.get(at..at + 4 * n_cigar)?;
    at += 4 * n_cigar;
    let seq_bytes = rec.get(at..at + l_seq.div_ceil(2))?;
    at += l_seq.div_ceil(2) + l_seq;
    let tags = decode_tags_view(rec.get(at..)?)?;
    let chrom = usize::try_from(ref_id)
        .ok()
        .and_then(|i| names.get(i))
        .map_or("*", String::as_str);
    cigar_buf.clear();
    let cigar_bytes = tags.cg_bytes.unwrap_or(raw_cigar);
    cigar_buf.extend(
        cigar_bytes
            .as_chunks::<4>()
            .0
            .iter()
            .map(|c| u32::from_le_bytes(*c)),
    );
    seq_buf.clear();
    if need_seq(flag, chrom) {
        seq_buf.reserve(l_seq);
        for i in 0..l_seq {
            let nib = (seq_bytes[i >> 1] >> (4 * (1 - (i & 1)))) & 0xf;
            seq_buf.push(SEQ_NT16[usize::from(nib)]);
        }
    }
    let gene_id = std::str::from_utf8(tags.zg).unwrap_or("");
    let view = BamView {
        qname,
        ref_id,
        chrom,
        pos_0b: usize::try_from(pos).unwrap_or(0),
        flag,
        nm: tags.nm,
        hp: tags.hp,
        ps: tags.ps,
        gene_id,
        cigar_u32: cigar_buf,
        seq: seq_buf,
    };
    on_record(&view);
    Some(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::write::GzEncoder;
    use flate2::{Compression, Crc};
    use std::io::Write;

    #[test]
    fn bgzf_reader_handles_canonical_xlen_extra_and_plain_gzip() {
        let payload = b"ACGTACGT_line_one\nTTTTGGGG_line_two\n".repeat(4_000);
        // 1. Canonical BGZF blocks + EOF block.
        let mut bgzf = Vec::new();
        crate::bam::write_bgzf_blocks(&mut bgzf, &payload).expect("bgzf");
        bgzf.extend_from_slice(&crate::bam::BGZF_EOF);
        let mut out = Vec::new();
        BgzfReader::new(bgzf.as_slice())
            .read_to_end(&mut out)
            .expect("read bgzf");
        assert_eq!(out, payload);

        // 2. Plain gzip (no FEXTRA / no BC subfield).
        let mut gz = GzEncoder::new(Vec::new(), Compression::fast());
        gz.write_all(&payload).expect("gz write");
        let plain_gz = gz.finish().expect("gz finish");
        out.clear();
        BgzfReader::new(plain_gz.as_slice())
            .read_to_end(&mut out)
            .expect("read plain gz");
        assert_eq!(out, payload);

        // 3. BGZF block with XLEN = 10 (extra subfield XY before BC) followed by plain gzip.
        let part = b"hello_xlen_10_world";
        let mut enc = flate2::write::DeflateEncoder::new(Vec::new(), Compression::fast());
        enc.write_all(part).expect("deflate");
        let cdata = enc.finish().expect("finish");
        let mut crc = Crc::new();
        crc.update(part);
        let xlen: u16 = 10; // XY(4) + BC(6)
        let bsize = u16::try_from(12 + usize::from(xlen) + cdata.len() + 8 - 1).expect("bsize");
        let mut xlen10 = vec![0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff];
        xlen10.extend_from_slice(&xlen.to_le_bytes());
        xlen10.extend_from_slice(&[b'X', b'Y', 0, 0, b'B', b'C', 2, 0]);
        xlen10.extend_from_slice(&bsize.to_le_bytes());
        xlen10.extend_from_slice(&cdata);
        xlen10.extend_from_slice(&crc.sum().to_le_bytes());
        xlen10.extend_from_slice(&u32::try_from(part.len()).expect("len").to_le_bytes());
        let mut mixed = Vec::new();
        crate::bam::write_bgzf_blocks(&mut mixed, b"prefix_bgzf_").expect("prefix");
        mixed.extend_from_slice(&xlen10);
        mixed.extend_from_slice(&plain_gz);
        out.clear();
        BgzfReader::new(mixed.as_slice())
            .read_to_end(&mut out)
            .expect("read mixed");
        let mut want = b"prefix_bgzf_".to_vec();
        want.extend_from_slice(part);
        want.extend_from_slice(&payload);
        assert_eq!(out, want);
    }
}
