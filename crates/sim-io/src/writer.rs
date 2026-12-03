//! Streaming per-sample output writer: FASTQ(.gz), truth BAM (+ optional SAM), `truth_reads.tsv`.
//!
//! Every file is SHA-256 hashed while written so provenance never re-reads large outputs.

use std::collections::{BTreeMap, HashMap};
use std::fmt::Write as _;
use std::fs::File;
use std::io::{self, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::mpsc::{SyncSender, sync_channel};
use std::sync::{Arc, Mutex, OnceLock};
use std::thread::JoinHandle;
use std::time::SystemTime;

use rayon::prelude::*;
use sha2::{Digest, Sha256};
use sim_core::{
    FastqRecord, MoleculeResult, ReferenceData, SimConfig, SimError, TruthAlignment, TruthReadRow,
    hex_encode,
};

use crate::bam::{
    BGZF_BLOCK_DATA, BGZF_EOF, encode_bam_header, encode_bam_record, write_bgzf_blocks,
};
use crate::io_err;
use crate::sam_bam::{render_sam_header, render_sam_record};

struct HashedFile {
    path: PathBuf,
    out: BufWriter<File>,
    sha: Sha256,
    bgzf: bool,
    bgzf_tail: Vec<u8>,
}

impl HashedFile {
    fn create(path: PathBuf, bgzf: bool) -> Result<Self, SimError> {
        let file = File::create(&path).map_err(|e| io_err(&path, e))?;
        Ok(Self {
            out: BufWriter::with_capacity(1 << 20, file),
            sha: Sha256::new(),
            path,
            bgzf,
            bgzf_tail: Vec::new(),
        })
    }

    fn put(&mut self, data: &[u8]) -> Result<(), SimError> {
        if !self.bgzf {
            self.sha.update(data);
            return self.out.write_all(data).map_err(|e| io_err(&self.path, e));
        }
        self.put_bgzf(data).map_err(|e| io_err(&self.path, e))
    }

    fn put_bgzf(&mut self, mut data: &[u8]) -> io::Result<()> {
        let mut tee = Tee(&mut self.out, &mut self.sha);
        if !self.bgzf_tail.is_empty() {
            let need = BGZF_BLOCK_DATA - self.bgzf_tail.len();
            if data.len() < need {
                self.bgzf_tail.extend_from_slice(data);
                return Ok(());
            }
            self.bgzf_tail.extend_from_slice(&data[..need]);
            write_bgzf_blocks(&mut tee, &self.bgzf_tail)?;
            self.bgzf_tail.clear();
            data = &data[need..];
        }
        let full = data.len() - (data.len() % BGZF_BLOCK_DATA);
        if full > 0 {
            write_bgzf_blocks(&mut tee, &data[..full])?;
        }
        self.bgzf_tail.extend_from_slice(&data[full..]);
        Ok(())
    }

    fn finish(mut self) -> Result<(String, String), SimError> {
        if self.bgzf {
            if !self.bgzf_tail.is_empty() {
                let mut tee = Tee(&mut self.out, &mut self.sha);
                write_bgzf_blocks(&mut tee, &self.bgzf_tail).map_err(|e| io_err(&self.path, e))?;
                self.bgzf_tail.clear();
            }
            self.sha.update(BGZF_EOF);
            self.out
                .write_all(&BGZF_EOF)
                .map_err(|e| io_err(&self.path, e))?;
        }
        self.out.flush().map_err(|e| io_err(&self.path, e))?;
        let name = self
            .path
            .file_name()
            .map_or_else(String::new, |n| n.to_string_lossy().into_owned());
        Ok((name, hex_encode(&self.sha.finalize())))
    }
}

struct Tee<'a>(&'a mut BufWriter<File>, &'a mut Sha256);

impl Write for Tee<'_> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.1.update(buf);
        self.0.write_all(buf).map(|()| buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        self.0.flush()
    }
}

type Digests = BTreeMap<String, String>;

/// Streaming writer for one simulated sample directory.
///
/// Records are encoded on the caller's thread; compression, hashing and writing run on a writer
/// thread (one chunk in flight), so the next chunk is encoded while the previous one is written.
pub struct RunWriter {
    send: Option<SyncSender<Vec<Vec<u8>>>>,
    worker: Option<JoinHandle<Result<Digests, SimError>>>,
    paired: bool,
    sam: bool,
    ref_ids: HashMap<String, i32>,
}

impl std::fmt::Debug for RunWriter {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("RunWriter").finish_non_exhaustive()
    }
}

const TRUTH_READS_HEADER: &str = "qname\tsample_id\tgene_id\ttx_id\tchrom\tstrand\thaplotype\tphase_set\tr1_pos_0b\tr1_cigar\tr1_nm\tr2_pos_0b\tr2_cigar\tr2_nm\tevent_kind\tedited_loci_count\ttrunc_permille\tartifact\n";

impl RunWriter {
    /// Create `R1.fq[.gz]`, `R2.fq[.gz]` (paired short reads), `truth.bam`, optional `truth.sam`.
    pub fn create(cfg: &SimConfig, reference: &ReferenceData) -> Result<Self, SimError> {
        let dir = &cfg.out_dir;
        std::fs::create_dir_all(dir).map_err(|e| io_err(dir, e))?;
        let ext = if cfg.fastq_gz { "fq.gz" } else { "fq" };
        let paired = cfg.paired && cfg.read_mode == sim_core::ReadMode::Sr;
        let header = render_sam_header(&cfg.sample_id, cfg.read_mode, &reference.chroms);
        // File order = payload order of `write_parts`: R1, [R2], BAM, [SAM], reads TSV.
        let mut files = vec![HashedFile::create(
            dir.join(format!("R1.{ext}")),
            cfg.fastq_gz,
        )?];
        if paired {
            files.push(HashedFile::create(
                dir.join(format!("R2.{ext}")),
                cfg.fastq_gz,
            )?);
        }
        let mut bam = HashedFile::create(dir.join("truth.bam"), true)?;
        bam.put(&encode_bam_header(&header, &reference.chroms))?;
        files.push(bam);
        if cfg.write_sam {
            let mut sam = HashedFile::create(dir.join("truth.sam"), false)?;
            sam.put(header.as_bytes())?;
            files.push(sam);
        }
        let mut tsv = HashedFile::create(dir.join("truth_reads.tsv"), false)?;
        tsv.put(TRUTH_READS_HEADER.as_bytes())?;
        files.push(tsv);
        let (send, recv) = sync_channel::<Vec<Vec<u8>>>(1);
        let worker = std::thread::spawn(move || {
            for payload in recv {
                files
                    .par_iter_mut()
                    .zip(payload.par_iter())
                    .try_for_each(|(f, data)| f.put(data))?;
            }
            files.into_iter().map(HashedFile::finish).collect()
        });
        Ok(Self {
            send: Some(send),
            worker: Some(worker),
            paired,
            sam: cfg.write_sam,
            ref_ids: reference
                .chroms
                .iter()
                .enumerate()
                .map(|(i, c)| (c.name.clone(), i32::try_from(i).unwrap_or(i32::MAX)))
                .collect(),
        })
    }

    /// Append one ordered chunk of streamed molecules.
    pub fn write_chunk(&mut self, chunk: &[MoleculeResult]) -> Result<(), SimError> {
        let r1: Vec<&FastqRecord> = chunk.iter().map(|m| &m.r1_fq).collect();
        let r2: Vec<&FastqRecord> = chunk.iter().filter_map(|m| m.r2_fq.as_ref()).collect();
        let alns: Vec<&TruthAlignment> = chunk.iter().flat_map(|m| &m.alns).collect();
        let rows: Vec<&TruthReadRow> = chunk.iter().map(|m| &m.row).collect();
        self.write_parts(&r1, &r2, &alns, &rows)
    }

    /// Append records given as parallel slices (in-memory runs share the streaming encoders).
    pub fn write_parts(
        &mut self,
        r1: &[&FastqRecord],
        r2: &[&FastqRecord],
        alns: &[&TruthAlignment],
        rows: &[&TruthReadRow],
    ) -> Result<(), SimError> {
        let bam_parts: Vec<Vec<u8>> = alns
            .par_chunks(256)
            .map(|batch| {
                let cap: usize = batch.iter().map(|a| a.seq.len() * 2 + 128).sum();
                let mut buf = Vec::with_capacity(cap);
                for aln in batch {
                    encode_bam_record(aln, &self.ref_ids, &mut buf)?;
                }
                Ok(buf)
            })
            .collect::<Result<_, SimError>>()?;
        let mut payload = vec![encode_fastq(r1)];
        if self.paired {
            payload.push(encode_fastq(r2));
        }
        payload.push(bam_parts.concat());
        if self.sam {
            payload.push(par_render(alns, render_sam_record).into_bytes());
        }
        payload.push(par_render(rows, render_truth_read_row).into_bytes());
        if self.send.as_ref().is_some_and(|s| s.send(payload).is_ok()) {
            return Ok(());
        }
        // The writer thread stopped early: report its error.
        self.join()?;
        Err(SimError::InvalidInput(String::from(
            "output writer stopped",
        )))
    }

    /// Flush and close all files; returns `file_name -> sha256` for the provenance sidecar.
    pub fn finish(mut self) -> Result<Digests, SimError> {
        self.join()
    }

    fn join(&mut self) -> Result<Digests, SimError> {
        drop(self.send.take());
        let worker = self.worker.take().ok_or_else(|| {
            SimError::InvalidInput(String::from("output writer already finished"))
        })?;
        worker.join().unwrap_or_else(|_| {
            Err(SimError::InvalidInput(String::from(
                "output writer thread panicked",
            )))
        })
    }
}

/// Render records in parallel batches and concatenate them in input order.
fn par_render<T: Sync>(items: &[&T], render: fn(&T, &mut String)) -> String {
    let parts: Vec<String> = items
        .par_chunks(256)
        .map(|batch| {
            let mut s = String::with_capacity(batch.len() * 256);
            for item in batch {
                render(item, &mut s);
            }
            s
        })
        .collect();
    parts.concat()
}

fn encode_fastq(records: &[&FastqRecord]) -> Vec<u8> {
    let total: usize = records
        .iter()
        .map(|r| r.name.len() + r.seq.len() + r.qual.len() + 6)
        .sum();
    let mut out = Vec::with_capacity(total);
    for rec in records {
        out.push(b'@');
        out.extend_from_slice(rec.name.as_bytes());
        out.push(b'\n');
        out.extend_from_slice(&rec.seq);
        out.extend_from_slice(b"\n+\n");
        out.extend_from_slice(&rec.qual);
        out.push(b'\n');
    }
    out
}

fn render_truth_read_row(r: &TruthReadRow, out: &mut String) {
    let _ = write!(
        out,
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t",
        r.qname,
        r.sample_id,
        r.gene_id,
        r.tx_id,
        r.chrom,
        r.strand.as_char(),
        r.haplotype,
        r.phase_set,
        r.r1_pos_0b,
        r.r1_cigar,
        r.r1_nm,
    );
    match r.r2_pos_0b {
        Some(p) => {
            let _ = write!(out, "{p}");
        }
        None => out.push('*'),
    }
    let _ = writeln!(
        out,
        "\t{}\t{}\t{}\t{}\t{}\t{}",
        r.r2_cigar,
        r.r2_nm,
        r.event_kind.as_str(),
        r.edited_loci_count,
        r.trunc_permille,
        r.artifact.as_str(),
    );
}

fn input_paths(cfg: &SimConfig) -> [(&'static str, Option<&PathBuf>); 4] {
    [
        ("fasta_path", cfg.fasta_path.as_ref()),
        ("gtf_path", cfg.gtf_path.as_ref()),
        ("vcf_path", cfg.vcf_path.as_ref()),
        ("expression_tsv", cfg.expression_tsv.as_ref()),
    ]
}

pub(crate) fn input_sha256(cfg: &SimConfig) -> Result<BTreeMap<String, String>, SimError> {
    let mut out = BTreeMap::new();
    for (key, path) in input_paths(cfg) {
        if let Some(path) = path {
            out.insert(String::from(key), file_sha256(path)?);
        }
    }
    Ok(out)
}

/// Start hashing the input files in background threads, so provenance does not wait for them
/// later (hashing the `GRCh38` FASTA and GENCODE GTF takes ~20 s); provenance then reuses the digests.
pub fn prehash_inputs(cfg: &SimConfig) {
    for path in input_paths(cfg).into_iter().filter_map(|(_, p)| p.cloned()) {
        std::thread::spawn(move || file_sha256(&path));
    }
}

type DigestCell = Arc<OnceLock<Result<String, String>>>;
type DigestKey = (PathBuf, u64, Option<SystemTime>);

/// SHA-256 of a file, computed once per process for each `(path, size, mtime)`.
fn file_sha256(path: &Path) -> Result<String, SimError> {
    static DIGESTS: Mutex<BTreeMap<DigestKey, DigestCell>> = Mutex::new(BTreeMap::new());
    let meta = std::fs::metadata(path).map_err(|e| io_err(path, e))?;
    let key = (path.to_path_buf(), meta.len(), meta.modified().ok());
    let cell = DIGESTS.lock().map_or_else(
        |_| DigestCell::default(),
        |mut m| m.entry(key).or_default().clone(),
    );
    let hash = || -> io::Result<String> {
        let mut sha = Sha256::new();
        io::copy(
            &mut BufReader::with_capacity(256 << 10, File::open(path)?),
            &mut sha,
        )?;
        Ok(hex_encode(&sha.finalize()))
    };
    cell.get_or_init(|| hash().map_err(|e| e.to_string()))
        .clone()
        .map_err(|e| io_err(path, io::Error::other(e)))
}

#[cfg(test)]
mod input_hash_tests {
    use std::io::Read as _;

    use flate2::read::MultiGzDecoder;

    use super::{HashedFile, input_sha256};

    #[test]
    fn bgzf_tail_buffering_is_chunk_boundary_invariant() {
        let dir = std::env::temp_dir().join("pulsar_sim_bgzf_tail_test");
        std::fs::create_dir_all(&dir).expect("dir");
        // Lengths: 1 + 65_279 (exact BGZF block), + 70_000 (crosses block), + 3 (trailing tail).
        let splits = [1usize, 65_279, 70_000, 3];
        let total: usize = splits.iter().sum();
        let data: Vec<u8> = (0..total)
            .map(|i| u8::try_from((i * 31 + 17) % 251).unwrap_or(0))
            .collect();

        let p_one = dir.join("one.bgzf");
        let mut f_one = HashedFile::create(p_one.clone(), true).expect("create one");
        f_one.put(&data).expect("put one");
        let (_, sha_one) = f_one.finish().expect("finish one");

        let p_split = dir.join("split.bgzf");
        let mut f_split = HashedFile::create(p_split.clone(), true).expect("create split");
        let mut off = 0usize;
        for len in splits {
            f_split.put(&data[off..off + len]).expect("put split");
            off += len;
        }
        let (_, sha_split) = f_split.finish().expect("finish split");

        assert_eq!(sha_one, sha_split);
        let raw_one = std::fs::read(&p_one).expect("read one");
        let raw_split = std::fs::read(&p_split).expect("read split");
        assert_eq!(raw_one, raw_split);

        let mut decoded = Vec::new();
        MultiGzDecoder::new(raw_split.as_slice())
            .read_to_end(&mut decoded)
            .expect("decode");
        assert_eq!(decoded, data);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn input_hash_tracks_file_content_not_path() {
        let path = std::env::temp_dir().join("pulsar_sim_io_input_hash.tsv");
        let cfg = sim_core::SimConfig {
            expression_tsv: Some(path.clone()),
            ..sim_core::SimConfig::default()
        };
        std::fs::write(&path, "GENE1\t10\n").expect("write");
        let a = input_sha256(&cfg).expect("hash");
        std::fs::write(&path, "GENE1\t20\n").expect("write");
        let b = input_sha256(&cfg).expect("hash");
        assert_eq!(a.keys().collect::<Vec<_>>(), ["expression_tsv"]);
        assert_ne!(a, b);
        assert_eq!(cfg.config_sha256().ok(), cfg.config_sha256().ok());
        let _ = std::fs::remove_file(&path);
    }
}
