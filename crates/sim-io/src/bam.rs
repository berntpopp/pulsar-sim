//! Spec-conformant `BGZF` (`SAMv1` 4.1) block compression and binary BAM encode/decode (`SAMv1` 4.2).

use std::borrow::Borrow;
use std::cell::RefCell;
use std::collections::HashMap;
use std::hash::Hash;
use std::io::{self, Read, Write};

use flate2::read::GzDecoder;
use flate2::{Compress, Compression, Crc, FlushCompress, Status};
use rayon::prelude::*;
use sim_core::{Chrom, CigarOp, SimError, Strand, TruthAlignment, cigar_ref_span};

/// Maximum uncompressed payload per BGZF block (leaves headroom for incompressible data).
pub(crate) const BGZF_BLOCK_DATA: usize = 0xff00;

/// Canonical 28-byte BGZF end-of-file marker block.
pub const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43, 0x02, 0, 0x1b, 0, 0x03, 0, 0,
    0, 0, 0, 0, 0, 0, 0,
];

thread_local! {
    static BGZF_COMPRESS: RefCell<Compress> = RefCell::new(Compress::new(Compression::new(4), false));
}

fn compress_block(data: &[u8]) -> io::Result<Vec<u8>> {
    let mut out = Vec::with_capacity((data.len() >> 1).max(64) + 26);
    out.extend_from_slice(&[
        0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43, 2, 0, 0, 0,
    ]);
    BGZF_COMPRESS.with(|cell| -> io::Result<()> {
        let mut comp = cell.borrow_mut();
        comp.reset();
        loop {
            let in_pos = usize::try_from(comp.total_in()).unwrap_or(data.len());
            if out.capacity() - out.len() < 1024 {
                out.reserve(16_384);
            }
            let status = comp
                .compress_vec(&data[in_pos..], &mut out, FlushCompress::Finish)
                .map_err(io::Error::other)?;
            if status == Status::StreamEnd {
                return Ok(());
            }
        }
    })?;
    let cdata_len = out.len() - 18;
    let bsize =
        u16::try_from(cdata_len + 25).map_err(|_| io::Error::other("BGZF block exceeds 64 KiB"))?;
    out[16..18].copy_from_slice(&bsize.to_le_bytes());
    let mut crc = Crc::new();
    crc.update(data);
    out.extend_from_slice(&crc.sum().to_le_bytes());
    let isize = u32::try_from(data.len()).map_err(|_| io::Error::other("BGZF isize"))?;
    out.extend_from_slice(&isize.to_le_bytes());
    Ok(out)
}

/// Compress `data` into consecutive BGZF blocks in parallel and write them in order.
pub fn write_bgzf_blocks<W: Write>(out: &mut W, data: &[u8]) -> io::Result<()> {
    let blocks: io::Result<Vec<Vec<u8>>> = data
        .par_chunks(BGZF_BLOCK_DATA)
        .map(compress_block)
        .collect();
    for b in blocks? {
        out.write_all(&b)?;
    }
    Ok(())
}

/// A BGZF block header: gzip + `FEXTRA` with exactly the `BC` (block size) subfield (`SAMv1` 4.1).
pub(crate) fn is_bgzf_header(h: &[u8]) -> bool {
    h.len() >= 18 && h[..4] == [0x1f, 0x8b, 8, 4] && h[10..16] == [6, 0, b'B', b'C', 2, 0]
}

/// BGZF blocks inflated per batch in parallel (~64 KiB of text each; tiny in tests to cross
/// batch boundaries).
const BGZF_BATCH_BLOCKS: usize = if cfg!(test) { 2 } else { 512 };

/// Read up to [`BGZF_BATCH_BLOCKS`] blocks and inflate them in parallel (CRC and size checked);
/// empty at end of file.
pub(crate) fn read_bgzf_batch(r: &mut impl Read) -> io::Result<Vec<u8>> {
    let mut blocks = Vec::new();
    while blocks.len() < BGZF_BATCH_BLOCKS {
        let mut head = [0u8; 18];
        let n = loop {
            match r.read(&mut head) {
                Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
                other => break other?,
            }
        };
        if n == 0 {
            break;
        }
        r.read_exact(&mut head[n..])?;
        let bsize = usize::from(u16::from_le_bytes([head[16], head[17]])) + 1;
        if !is_bgzf_header(&head) || bsize < 26 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "not a BGZF block",
            ));
        }
        let mut block = head.to_vec();
        block.resize(bsize, 0);
        r.read_exact(&mut block[18..])?;
        blocks.push(block);
    }
    let parts: Vec<Vec<u8>> = blocks
        .par_iter()
        .map(|b| {
            let mut out = Vec::with_capacity(1 << 16);
            GzDecoder::new(b.as_slice())
                .read_to_end(&mut out)
                .map(|_| out)
        })
        .collect::<io::Result<_>>()?;
    Ok(parts.concat())
}

/// Encode the binary BAM header (`BAM\1`, SAM text, reference dictionary).
#[must_use]
pub fn encode_bam_header(sam_header_text: &str, chroms: &[Chrom]) -> Vec<u8> {
    let mut out = Vec::with_capacity(sam_header_text.len() + 64 * chroms.len() + 16);
    out.extend_from_slice(b"BAM\x01");
    push_i32(&mut out, sam_header_text.len());
    out.extend_from_slice(sam_header_text.as_bytes());
    push_i32(&mut out, chroms.len());
    for c in chroms {
        push_i32(&mut out, c.name.len() + 1);
        out.extend_from_slice(c.name.as_bytes());
        out.push(0);
        push_i32(&mut out, c.seq.len());
    }
    out
}

fn push_i32(out: &mut Vec<u8>, v: usize) {
    out.extend_from_slice(&i32::try_from(v).unwrap_or(i32::MAX).to_le_bytes());
}

fn push_i32s(out: &mut Vec<u8>, v: i32) {
    out.extend_from_slice(&v.to_le_bytes());
}

/// `SAMv1` 5.3 `reg2bin` for a 0-based half-open interval `[beg, end)`.
#[must_use]
pub fn reg2bin(beg: usize, end: usize) -> u16 {
    let e = end.saturating_sub(1);
    let bin = if beg >> 14 == e >> 14 {
        4681 + (beg >> 14)
    } else if beg >> 17 == e >> 17 {
        585 + (beg >> 17)
    } else if beg >> 20 == e >> 20 {
        73 + (beg >> 20)
    } else if beg >> 23 == e >> 23 {
        9 + (beg >> 23)
    } else if beg >> 26 == e >> 26 {
        1 + (beg >> 26)
    } else {
        0
    };
    u16::try_from(bin).unwrap_or_default()
}

const SEQ_NT16: &[u8; 16] = b"=ACMGRSVTWYHKDBN";

const NT16_LUT: [u8; 256] = {
    let mut t = [15u8; 256];
    t[b'A' as usize] = 1;
    t[b'a' as usize] = 1;
    t[b'C' as usize] = 2;
    t[b'c' as usize] = 2;
    t[b'G' as usize] = 4;
    t[b'g' as usize] = 4;
    t[b'T' as usize] = 8;
    t[b't' as usize] = 8;
    t[b'U' as usize] = 8;
    t[b'u' as usize] = 8;
    t[b'=' as usize] = 0;
    t
};

/// Encode one alignment as a binary BAM record (`block_size` prefix included).
pub fn encode_bam_record<K, S>(
    aln: &TruthAlignment,
    ref_ids: &HashMap<K, i32, S>,
    out: &mut Vec<u8>,
) -> Result<(), SimError>
where
    K: Borrow<str> + Eq + Hash,
    S: std::hash::BuildHasher,
{
    let ref_id = *ref_ids.get(aln.chrom.as_str()).unwrap_or(&-1);
    let next_ref = match aln.rnext.as_str() {
        "=" => ref_id,
        "*" => -1,
        other => *ref_ids.get(other).unwrap_or(&-1),
    };
    // SAMv1 4.2.2: more than 65535 ops go to a `CG:B,I` tag behind a `<qlen>S<rlen>N` placeholder.
    let raw_span = cigar_ref_span(&aln.cigar);
    let span = raw_span.max(1);
    let long = aln.cigar.len() > usize::from(u16::MAX);
    let placeholder = [CigarOp::S(aln.seq.len()), CigarOp::N(raw_span)];
    let cigar: &[CigarOp] = if long { &placeholder } else { &aln.cigar };
    let n_cigar = u16::try_from(cigar.len()).unwrap_or(2);
    let l_name = u8::try_from(aln.qname.len() + 1)
        .map_err(|_| SimError::InvalidInput(format!("read name too long: {}", aln.qname)))?;
    let start = out.len();
    out.extend_from_slice(&[0; 4]);
    push_i32s(out, ref_id);
    push_i32(out, aln.pos_0b);
    out.push(l_name);
    out.push(aln.mapq);
    out.extend_from_slice(&reg2bin(aln.pos_0b, aln.pos_0b + span).to_le_bytes());
    out.extend_from_slice(&n_cigar.to_le_bytes());
    out.extend_from_slice(&aln.flag.to_le_bytes());
    push_i32(out, aln.seq.len());
    push_i32s(out, next_ref);
    push_i32s(
        out,
        aln.pnext_0b.map_or(-1, |p| i32::try_from(p).unwrap_or(-1)),
    );
    push_i32s(out, aln.tlen);
    out.extend_from_slice(aln.qname.as_bytes());
    out.push(0);
    push_cigar(out, cigar);
    for pair in aln.seq.chunks(2) {
        let hi = NT16_LUT[usize::from(pair[0])] << 4;
        out.push(hi | pair.get(1).map_or(0, |&b| NT16_LUT[usize::from(b)]));
    }
    out.extend(aln.qual.iter().map(|&q| q.saturating_sub(33)));
    push_truth_tags(aln, out);
    if long {
        out.extend_from_slice(b"CGBI");
        out.extend_from_slice(
            &u32::try_from(aln.cigar.len())
                .unwrap_or(u32::MAX)
                .to_le_bytes(),
        );
        push_cigar(out, &aln.cigar);
    }
    let block = i32::try_from(out.len() - start - 4).unwrap_or(i32::MAX);
    out[start..start + 4].copy_from_slice(&block.to_le_bytes());
    Ok(())
}

fn push_cigar(out: &mut Vec<u8>, ops: &[CigarOp]) {
    for op in ops {
        let len = u32::try_from(op.len()).unwrap_or(u32::MAX >> 4);
        out.extend_from_slice(&((len << 4) | op.bam_op_code()).to_le_bytes());
    }
}

fn push_truth_tags(aln: &TruthAlignment, out: &mut Vec<u8>) {
    let int_tag = |out: &mut Vec<u8>, tag: &[u8; 2], v: u32| {
        out.extend_from_slice(tag);
        out.push(b'i');
        out.extend_from_slice(&i32::try_from(v).unwrap_or(i32::MAX).to_le_bytes());
    };
    int_tag(out, b"NM", aln.nm);
    out.extend_from_slice(b"XSA");
    out.push(u8::try_from(aln.xs_strand.as_char()).unwrap_or(b'+'));
    int_tag(out, b"HP", u32::from(aln.hp));
    int_tag(out, b"PS", aln.ps);
    let sa = (!aln.sa.is_empty()).then_some((b"SAZ", &aln.sa));
    for (tag, val) in [(b"ZTZ", &aln.tx_id), (b"ZGZ", &aln.gene_id)]
        .into_iter()
        .chain(sa)
    {
        out.extend_from_slice(tag);
        out.extend_from_slice(val.as_bytes());
        out.push(0);
    }
}

/// Decode a complete (BGZF-decompressed) BAM byte stream into alignments.
pub fn decode_bam(r: impl Read) -> Result<Vec<TruthAlignment>, SimError> {
    decode_bam_filtered(r, usize::MAX, |_| true)
}

/// Stream-decode a BAM, keeping at most `max_keep` records accepted by `keep` (bounded memory).
pub fn decode_bam_filtered(
    mut r: impl Read,
    max_keep: usize,
    keep: impl Fn(&TruthAlignment) -> bool,
) -> Result<Vec<TruthAlignment>, SimError> {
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
    let mut out = Vec::new();
    let mut rec = Vec::new();
    while out.len() < max_keep {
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
        let aln = decode_record(&rec, &names).ok_or_else(|| bad("record fields"))?;
        if keep(&aln) {
            out.push(aln);
        }
    }
    Ok(out)
}

fn read_len(r: &mut impl Read) -> Result<usize, SimError> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b)
        .map_err(|_| SimError::InvalidInput(String::from("malformed BAM: truncated int")))?;
    usize::try_from(i32::from_le_bytes(b))
        .map_err(|_| SimError::InvalidInput(String::from("malformed BAM: negative length")))
}

fn skip(r: &mut impl Read, n: usize) -> Result<(), SimError> {
    io::copy(&mut r.take(n as u64), &mut io::sink())
        .map(|_| ())
        .map_err(|_| SimError::InvalidInput(String::from("malformed BAM: truncated header")))
}

fn le_i32(b: &[u8], at: usize) -> Option<i32> {
    Some(i32::from_le_bytes(b.get(at..at + 4)?.try_into().ok()?))
}

fn le_u16(b: &[u8], at: usize) -> Option<u16> {
    Some(u16::from_le_bytes(b.get(at..at + 2)?.try_into().ok()?))
}

fn decode_record(rec: &[u8], names: &[String]) -> Option<TruthAlignment> {
    let ref_id = le_i32(rec, 0)?;
    let pos = le_i32(rec, 4)?;
    let l_name = usize::from(*rec.get(8)?);
    let mapq = *rec.get(9)?;
    let n_cigar = usize::from(le_u16(rec, 12)?);
    let flag = le_u16(rec, 14)?;
    let l_seq = usize::try_from(le_i32(rec, 16)?).ok()?;
    let next_ref = le_i32(rec, 20)?;
    let next_pos = le_i32(rec, 24)?;
    let tlen = le_i32(rec, 28)?;
    let mut at = 32;
    let name_len = l_name.checked_sub(1)?;
    let qname = String::from_utf8_lossy(rec.get(at..at + name_len)?).into_owned();
    at += l_name;
    let cigar = decode_cigar(rec.get(at..at + 4 * n_cigar)?)?;
    at += 4 * n_cigar;
    let seq_bytes = rec.get(at..at + l_seq.div_ceil(2))?;
    let seq = (0..l_seq)
        .map(|i| SEQ_NT16[usize::from((seq_bytes[i >> 1] >> (4 * (1 - (i & 1)))) & 0xf)])
        .collect();
    at += l_seq.div_ceil(2);
    let qual = rec
        .get(at..at + l_seq)?
        .iter()
        .map(|&q| q.min(93) + 33)
        .collect();
    at += l_seq;
    let mut tags = decode_tags(rec.get(at..)?)?;
    let cigar = tags.cg.take().unwrap_or(cigar);
    let name_of = |id: i32| usize::try_from(id).ok().and_then(|i| names.get(i)).cloned();
    let chrom = name_of(ref_id).unwrap_or_else(|| String::from("*"));
    let rnext = match (next_ref, name_of(next_ref)) {
        (n, _) if n == ref_id && n >= 0 => String::from("="),
        (_, Some(name)) => name,
        _ => String::from("*"),
    };
    Some(TruthAlignment {
        qname,
        flag,
        chrom,
        pos_0b: usize::try_from(pos).unwrap_or(0),
        mapq,
        cigar,
        rnext,
        pnext_0b: usize::try_from(next_pos).ok(),
        tlen,
        seq,
        qual,
        nm: tags.nm,
        xs_strand: tags.xs,
        hp: tags.hp,
        ps: tags.ps,
        tx_id: tags.zt,
        gene_id: tags.zg,
        replay_edits: Vec::new(),
        sa: String::new(),
    })
}

fn decode_cigar(b: &[u8]) -> Option<Vec<CigarOp>> {
    b.as_chunks::<4>()
        .0
        .iter()
        .map(|c| {
            let v = u32::from_le_bytes(*c);
            let n = usize::try_from(v >> 4).ok()?;
            match v & 0xf {
                0 | 7 | 8 => Some(CigarOp::M(n)),
                1 => Some(CigarOp::I(n)),
                2 => Some(CigarOp::D(n)),
                3 => Some(CigarOp::N(n)),
                4 => Some(CigarOp::S(n)),
                // 5=H, 6=P consume neither SEQ nor reference.
                5 | 6 => Some(CigarOp::S(0)),
                _ => None,
            }
        })
        .filter(|op| !matches!(op, Some(CigarOp::S(0))))
        .collect()
}

struct Tags {
    nm: u32,
    hp: u8,
    ps: u32,
    xs: Strand,
    zt: String,
    zg: String,
    /// Full CIGAR from a `CG:B,I` tag (records with more than 65535 ops).
    cg: Option<Vec<CigarOp>>,
}

/// Width in bytes and integer value of a scalar tag value of type `ty` at the head of `b`.
fn scalar(ty: u8, b: &[u8]) -> Option<(usize, i64)> {
    let arr = |n: usize| b.get(..n);
    Some(match ty {
        b'A' | b'C' => (1, i64::from(*b.first()?)),
        b'c' => (1, i64::from(i8::from_le_bytes(arr(1)?.try_into().ok()?))),
        b's' => (2, i64::from(i16::from_le_bytes(arr(2)?.try_into().ok()?))),
        b'S' => (2, i64::from(u16::from_le_bytes(arr(2)?.try_into().ok()?))),
        b'i' => (4, i64::from(i32::from_le_bytes(arr(4)?.try_into().ok()?))),
        b'I' => (4, i64::from(u32::from_le_bytes(arr(4)?.try_into().ok()?))),
        b'f' => (4, 0),
        b'Z' | b'H' => (b.iter().position(|&c| c == 0)? + 1, 0),
        b'B' => (5 + array_bytes(b)?, 0),
        _ => return None,
    })
}

fn decode_tags(mut b: &[u8]) -> Option<Tags> {
    let mut t = Tags {
        nm: 0,
        hp: 0,
        ps: 0,
        xs: Strand::Plus,
        zt: String::new(),
        zg: String::new(),
        cg: None,
    };
    while b.len() >= 3 {
        let (tag, ty) = ([b[0], b[1]], b[2]);
        b = &b[3..];
        let (used, v) = scalar(ty, b)?;
        let text = || String::from_utf8_lossy(&b[..used - 1]).into_owned();
        match (&tag, ty) {
            (b"NM", _) => t.nm = u32::try_from(v).unwrap_or(0),
            (b"HP", _) => t.hp = u8::try_from(v).unwrap_or(0),
            (b"PS", _) => t.ps = u32::try_from(v).unwrap_or(0),
            (b"XS" | b"ts", b'A') => {
                t.xs = if b[0] == b'-' {
                    Strand::Minus
                } else {
                    Strand::Plus
                }
            }
            (b"ZT", b'Z') => t.zt = text(),
            (b"ZG", b'Z') => t.zg = text(),
            (b"CG", b'B') if b[0] == b'I' => t.cg = decode_cigar(b.get(5..used)?),
            _ => {}
        }
        b = b.get(used..)?;
    }
    Some(t)
}

fn array_bytes(b: &[u8]) -> Option<usize> {
    let elem = match *b.first()? {
        b'c' | b'C' => 1,
        b's' | b'S' => 2,
        b'i' | b'I' | b'f' => 4,
        _ => return None,
    };
    let n = usize::try_from(u32::from_le_bytes(b.get(1..5)?.try_into().ok()?)).ok()?;
    Some(n * elem)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cigar_over_65535_ops_round_trips_through_cg_tag() {
        let cigar: Vec<CigarOp> = (0..40_000)
            .flat_map(|_| [CigarOp::M(3), CigarOp::D(1)])
            .chain([CigarOp::M(3)])
            .collect();
        let aln = TruthAlignment {
            qname: String::from("long"),
            flag: 0,
            chrom: String::from("c1"),
            pos_0b: 10,
            mapq: 60,
            cigar: cigar.clone(),
            rnext: String::from("*"),
            pnext_0b: None,
            tlen: 0,
            seq: vec![b'A'; 120_003],
            qual: vec![b'I'; 120_003],
            nm: 40_000,
            xs_strand: Strand::Plus,
            hp: 1,
            ps: 0,
            tx_id: String::from("T"),
            gene_id: String::from("G"),
            replay_edits: Vec::new(),
            sa: String::new(),
        };
        let ids = HashMap::from([("c1", 0)]);
        let mut rec = Vec::new();
        encode_bam_record(&aln, &ids, &mut rec).expect("encode");
        assert_eq!(le_u16(&rec, 16), Some(2), "placeholder CIGAR in the record");
        let back = decode_record(&rec[4..], &[String::from("c1")]).expect("decode");
        assert_eq!(back.cigar, cigar);
        assert_eq!((back.tx_id.as_str(), back.hp), ("T", 1));
    }

    #[test]
    fn decode_cigar_ignores_hard_clips_and_rejects_zero_l_name() {
        // 10H (op 5), 50M (op 0), 3S (op 4), 8H (op 5)
        let raw: Vec<u8> = [
            (10u32 << 4) | 5,
            50u32 << 4,
            (3u32 << 4) | 4,
            (8u32 << 4) | 5,
        ]
        .into_iter()
        .flat_map(u32::to_le_bytes)
        .collect();
        assert_eq!(
            decode_cigar(&raw),
            Some(vec![CigarOp::M(50), CigarOp::S(3)])
        );
        // l_name == 0 at byte 8 must return None rather than panicking on underflow.
        let mut corrupt = vec![0u8; 40];
        corrupt[8] = 0;
        assert!(decode_record(&corrupt, &[String::from("c1")]).is_none());
    }
}
