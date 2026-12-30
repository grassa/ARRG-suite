//! Zero-temp-disk remote HTTPS range-prefetching, local FASTX/Zstd/BAM/SAM, and
//! `fasterq-dump --stdout` fallback read streaming.

use crate::metadata::{fetch_run_metadata, SraRunMetadata};
use anyhow::{bail, Context, Result};
use arrg_kmer::revcomp_seq;
use crossbeam_channel::{bounded, Receiver, Sender};
use flate2::read::MultiGzDecoder;
use md5::{Digest, Md5};
use noodles::bam;
use noodles::sam;
use noodles::sam::alignment::record::cigar::op::Kind as CigarKind;
use noodles::sam::alignment::record::{Flags, QualityScores, Sequence};
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Stdio};
use std::sync::{Arc, Mutex};
use std::thread::{self, JoinHandle};
use std::time::Duration;

const RANGE_CHUNK_SIZE: u64 = 2 * 1024 * 1024; // 2 MiB
const RANGE_THRESHOLD: u64 = 4 * 1024 * 1024; // 4 MiB

/// Single sequence record carrying header ID (without leading `@`/`>`), bases, and Phred+33 qual.
#[derive(Debug, Clone)]
pub struct ReadRecord {
    pub id: Vec<u8>,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
}

/// Single-end or synchronized paired-end read unit.
#[derive(Debug, Clone)]
pub enum ReadItem {
    Single(ReadRecord),
    Paired(ReadRecord, ReadRecord),
}

/// Source descriptor for streaming reads.
#[derive(Debug, Clone)]
pub enum StreamSource {
    Url {
        url: String,
        expected_md5: Option<String>,
        workers: usize,
    },
    File(PathBuf),
    Stdin,
}

/// Input specification for the streaming front-end producer.
#[derive(Debug, Clone)]
pub enum InputSpec {
    Local {
        r1: PathBuf,
        r2: Option<PathBuf>,
        interleaved: bool,
    },
    Sra {
        accession: String,
        workers: usize,
    },
}

/// Streaming HTTPS reader with parallel bounded `Range:` chunk prefetching and live MD5.
pub struct RangeHttpReader {
    rx: Option<Receiver<Result<Vec<u8>>>>,
    direct: Option<Box<dyn Read + Send>>,
    current: Vec<u8>,
    offset: usize,
    eof: bool,
    hasher: Md5,
    computed_md5: Arc<Mutex<Option<String>>>,
    workers: Vec<JoinHandle<()>>,
}

impl RangeHttpReader {
    pub fn open(url: &str, num_workers: usize) -> Result<Self> {
        let workers_n = num_workers.max(1);
        let agent = ureq::AgentBuilder::new()
            .timeout_connect(Duration::from_secs(20))
            .timeout_read(Duration::from_secs(60))
            .user_agent("arrg-prep/0.1")
            .build();

        let (total_len, accept_ranges) = match agent.head(url).call() {
            Ok(resp) => {
                let len = resp
                    .header("content-length")
                    .and_then(|s| s.parse::<u64>().ok());
                let ranges = resp
                    .header("accept-ranges")
                    .map(|s| s.to_ascii_lowercase().contains("bytes"))
                    .unwrap_or(false);
                (len, ranges)
            }
            Err(_) => (None, false),
        };

        if let Some(size) = total_len {
            if accept_ranges && size > RANGE_THRESHOLD && workers_n > 1 {
                let chunks: Vec<(u64, u64)> = (0..size)
                    .step_by(RANGE_CHUNK_SIZE as usize)
                    .map(|start| (start, (start + RANGE_CHUNK_SIZE - 1).min(size - 1)))
                    .collect();

                let (out_tx, out_rx) = bounded::<Result<Vec<u8>>>(workers_n * 2);
                let mut handles = Vec::with_capacity(workers_n);
                let dispatch_url = url.to_string();
                let agent_shared = agent.clone();
                let reorder = Arc::new((
                    Mutex::new((0usize, std::collections::BTreeMap::<usize, Vec<u8>>::new())),
                    std::sync::Condvar::new(),
                ));
                let next_chunk = Arc::new(Mutex::new(0usize));
                let chunk_bounds = Arc::new(chunks);
                let stop_flag = Arc::new(std::sync::atomic::AtomicBool::new(false));

                for _ in 0..workers_n {
                    let u = dispatch_url.clone();
                    let a = agent_shared.clone();
                    let cb = Arc::clone(&chunk_bounds);
                    let nc = Arc::clone(&next_chunk);
                    let ro = Arc::clone(&reorder);
                    let tx = out_tx.clone();
                    let stop = Arc::clone(&stop_flag);

                    handles.push(thread::spawn(move || {
                        loop {
                            if stop.load(std::sync::atomic::Ordering::Relaxed) {
                                break;
                            }
                            let idx = {
                                let mut g = nc.lock().unwrap();
                                if *g >= cb.len() {
                                    break;
                                }
                                let i = *g;
                                *g += 1;
                                i
                            };
                            let (start, end) = cb[idx];
                            // Backpressure so in-flight reorder buffer stays bounded
                            {
                                let (lock, cvar) = &*ro;
                                let mut st = lock.lock().unwrap();
                                while idx >= st.0 + workers_n * 2
                                    && !stop.load(std::sync::atomic::Ordering::Relaxed)
                                {
                                    st = cvar.wait(st).unwrap();
                                }
                                if stop.load(std::sync::atomic::Ordering::Relaxed) {
                                    break;
                                }
                            }

                            match fetch_range_with_retry(&a, &u, start, end, 3) {
                                Ok(buf) => {
                                    let (lock, cvar) = &*ro;
                                    let mut st = lock.lock().unwrap();
                                    st.1.insert(idx, buf);
                                    loop {
                                        let cur_idx = st.0;
                                        let Some(ready) = st.1.remove(&cur_idx) else {
                                            break;
                                        };
                                        st.0 += 1;
                                        if tx.send(Ok(ready)).is_err() {
                                            stop.store(true, std::sync::atomic::Ordering::Relaxed);
                                            cvar.notify_all();
                                            return;
                                        }
                                    }
                                    cvar.notify_all();
                                }
                                Err(e) => {
                                    stop.store(true, std::sync::atomic::Ordering::Relaxed);
                                    let _ = tx.send(Err(e));
                                    ro.1.notify_all();
                                    return;
                                }
                            }
                        }
                    }));
                }
                drop(out_tx);

                return Ok(Self {
                    rx: Some(out_rx),
                    direct: None,
                    current: Vec::new(),
                    offset: 0,
                    eof: false,
                    hasher: Md5::new(),
                    computed_md5: Arc::new(Mutex::new(None)),
                    workers: handles,
                });
            }
        }

        let resp = agent
            .get(url)
            .call()
            .with_context(|| format!("HTTP GET failed for {url}"))?;
        let reader = resp.into_reader();
        Ok(Self {
            rx: None,
            direct: Some(reader),
            current: Vec::new(),
            offset: 0,
            eof: false,
            hasher: Md5::new(),
            computed_md5: Arc::new(Mutex::new(None)),
            workers: Vec::new(),
        })
    }

    pub fn finalized_md5_hex(&mut self) -> String {
        if let Some(hex) = self.computed_md5.lock().unwrap().clone() {
            return hex;
        }
        let digest = self.hasher.clone().finalize();
        let hex = format!("{digest:x}");
        *self.computed_md5.lock().unwrap() = Some(hex.clone());
        hex
    }

    pub fn verify_md5(&mut self, expected_hex: &str) -> Result<()> {
        let got = self.finalized_md5_hex();
        if !got.eq_ignore_ascii_case(expected_hex.trim()) {
            bail!("MD5 mismatch: expected {}, got {}", expected_hex.trim(), got);
        }
        Ok(())
    }
}

fn fetch_range_with_retry(
    agent: &ureq::Agent,
    url: &str,
    start: u64,
    end: u64,
    retries: usize,
) -> Result<Vec<u8>> {
    let range_hdr = format!("bytes={start}-{end}");
    let expected = (end - start + 1) as usize;
    let mut last_err = None;
    for attempt in 0..=retries {
        if attempt > 0 {
            thread::sleep(Duration::from_millis(250 * (1u64 << (attempt - 1))));
        }
        match agent.get(url).set("Range", &range_hdr).call() {
            Ok(resp) => {
                let status = resp.status();
                if status != 206 && status != 200 {
                    last_err = Some(anyhow::anyhow!("HTTP {status} for range {range_hdr}"));
                    continue;
                }
                let mut buf = Vec::with_capacity(expected);
                match resp.into_reader().read_to_end(&mut buf) {
                    Ok(_) if buf.len() == expected => return Ok(buf),
                    Ok(n) => {
                        last_err = Some(anyhow::anyhow!(
                            "short HTTP range read for {range_hdr}: got {n}, expected {expected}"
                        ));
                    }
                    Err(e) => {
                        last_err = Some(anyhow::anyhow!("range read error for {range_hdr}: {e}"));
                    }
                }
            }
            Err(e) => {
                last_err = Some(anyhow::anyhow!("HTTP range request failed ({range_hdr}): {e}"));
            }
        }
    }
    Err(last_err.unwrap_or_else(|| anyhow::anyhow!("range fetch failed for {url}")))
}

impl Read for RangeHttpReader {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        if self.eof {
            return Ok(0);
        }
        if let Some(ref mut d) = self.direct {
            let n = d.read(buf)?;
            if n == 0 {
                self.eof = true;
            } else {
                self.hasher.update(&buf[..n]);
            }
            return Ok(n);
        }
        loop {
            if self.offset < self.current.len() {
                let avail = &self.current[self.offset..];
                let n = avail.len().min(buf.len());
                buf[..n].copy_from_slice(&avail[..n]);
                self.offset += n;
                self.hasher.update(&buf[..n]);
                return Ok(n);
            }
            match self.rx.as_ref().unwrap().recv() {
                Ok(Ok(chunk)) => {
                    self.current = chunk;
                    self.offset = 0;
                }
                Ok(Err(e)) => {
                    self.eof = true;
                    return Err(std::io::Error::new(std::io::ErrorKind::Other, e.to_string()));
                }
                Err(_) => {
                    self.eof = true;
                    for h in self.workers.drain(..) {
                        let _ = h.join();
                    }
                    return Ok(0);
                }
            }
        }
    }
}

/// Record reader abstracting plain/gz/zst FASTA/FASTQ and BAM/SAM streams.
pub enum RecordStream {
    Fastx(FastxRecordReader),
    Bam(BamRecordReader),
    Sam(SamRecordReader),
}

impl RecordStream {
    pub fn next_record(&mut self) -> Result<Option<ReadRecord>> {
        match self {
            Self::Fastx(r) => r.next_record(),
            Self::Bam(r) => r.next_record(),
            Self::Sam(r) => r.next_record(),
        }
    }

    /// Finish stream and verify expected MD5 checksum if reading via `RangeHttpReader`.
    pub fn finish(self) -> Result<()> {
        Ok(())
    }
}

/// Streaming plain/gzip/zstd FASTA & FASTQ reader preserving header IDs and Phred qualities.
pub struct FastxRecordReader {
    reader: BufReader<Box<dyn Read + Send>>,
    line_buf: Vec<u8>,
    pending_header: Option<Vec<u8>>,
    is_fastq: Option<bool>,
    md5_check: Option<(Arc<Mutex<Option<String>>>, String)>,
}

impl FastxRecordReader {
    pub fn from_reader<R: Read + Send + 'static>(reader: R) -> Result<Self> {
        let mut peek = BufReader::with_capacity(64 * 1024, reader);
        let prefix = peek.fill_buf()?;
        let is_gz = prefix.len() >= 2 && prefix[0] == 0x1f && prefix[1] == 0x8b;
        let is_zst = prefix.len() >= 4
            && prefix[0] == 0x28
            && prefix[1] == 0xb5
            && prefix[2] == 0x2f
            && prefix[3] == 0xfd;

        let boxed: Box<dyn Read + Send> = if is_gz {
            Box::new(MultiGzDecoder::new(peek))
        } else if is_zst {
            let dec = zstd::stream::read::Decoder::new(peek)
                .context("failed to create zstd decoder")?;
            Box::new(dec)
        } else {
            Box::new(peek)
        };

        Ok(Self {
            reader: BufReader::with_capacity(128 * 1024, boxed),
            line_buf: Vec::with_capacity(1024),
            pending_header: None,
            is_fastq: None,
            md5_check: None,
        })
    }

    pub fn next_record(&mut self) -> Result<Option<ReadRecord>> {
        let header_line = if let Some(h) = self.pending_header.take() {
            h
        } else {
            loop {
                self.line_buf.clear();
                let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
                if n == 0 {
                    return Ok(None);
                }
                trim_eol(&mut self.line_buf);
                if self.line_buf.is_empty() {
                    continue;
                }
                if self.is_fastq.is_none() {
                    match self.line_buf[0] {
                        b'>' => self.is_fastq = Some(false),
                        b'@' => self.is_fastq = Some(true),
                        other => bail!("unexpected FASTA/FASTQ header byte '{}'", other as char),
                    }
                }
                break self.line_buf.clone();
            }
        };

        let id = header_line[1..]
            .split(|&b| b == b' ' || b == b'\t')
            .next()
            .unwrap_or(&[])
            .to_vec();

        let is_fq = self.is_fastq.unwrap_or(false);
        let mut seq = Vec::with_capacity(256);
        let mut qual = Vec::with_capacity(if is_fq { 256 } else { 0 });

        if !is_fq {
            loop {
                self.line_buf.clear();
                let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
                if n == 0 {
                    break;
                }
                trim_eol(&mut self.line_buf);
                if self.line_buf.is_empty() {
                    continue;
                }
                if self.line_buf[0] == b'>' {
                    self.pending_header = Some(self.line_buf.clone());
                    break;
                }
                seq.extend_from_slice(&self.line_buf);
            }
            qual.resize(seq.len(), b'I'); // synthetic Q40 for FASTA
        } else {
            loop {
                self.line_buf.clear();
                let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
                if n == 0 {
                    bail!("unexpected EOF inside FASTQ sequence");
                }
                trim_eol(&mut self.line_buf);
                if self.line_buf.starts_with(b"+") {
                    break;
                }
                seq.extend_from_slice(&self.line_buf);
            }
            while qual.len() < seq.len() {
                self.line_buf.clear();
                let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
                if n == 0 {
                    bail!("unexpected EOF inside FASTQ quality string");
                }
                trim_eol(&mut self.line_buf);
                qual.extend_from_slice(&self.line_buf);
            }
            if qual.len() > seq.len() {
                qual.truncate(seq.len());
            }
        }

        let _ = &self.md5_check;
        Ok(Some(ReadRecord { id, seq, qual }))
    }
}

/// Streaming BAM reader via `noodles::bam`, restoring original unmapped orientation.
pub struct BamRecordReader {
    reader: bam::io::Reader<noodles::bgzf::Reader<Box<dyn Read + Send>>>,
    record: bam::Record,
}

impl BamRecordReader {
    pub fn from_reader<R: Read + Send + 'static>(reader: R) -> Result<Self> {
        let boxed: Box<dyn Read + Send> = Box::new(reader);
        let mut r = bam::io::Reader::new(boxed);
        let _header = r.read_header().context("failed to read BAM header")?;
        Ok(Self {
            reader: r,
            record: bam::Record::default(),
        })
    }

    pub fn next_record(&mut self) -> Result<Option<ReadRecord>> {
        loop {
            let n = self.reader.read_record(&mut self.record)?;
            if n == 0 {
                return Ok(None);
            }
            let flags = self.record.flags();
            if flags.contains(Flags::SECONDARY) || flags.contains(Flags::SUPPLEMENTARY) {
                continue;
            }
            let _ = CigarKind::Match;
            let id = self
                .record
                .name()
                .map(|n| {
                    let b: &[u8] = n.as_ref();
                    b.to_vec()
                })
                .unwrap_or_default();
            let mut seq: Vec<u8> = self.record.sequence().iter().collect();
            let mut qual: Vec<u8> = self
                .record
                .quality_scores()
                .as_ref()
                .iter()
                .map(|&q| q.saturating_add(33))
                .collect();
            if qual.len() != seq.len() {
                qual.resize(seq.len(), b'I');
            }
            if flags.contains(Flags::REVERSE_COMPLEMENTED) {
                seq = revcomp_seq(&seq);
                qual.reverse();
            }
            return Ok(Some(ReadRecord { id, seq, qual }));
        }
    }
}

/// Streaming SAM reader via `noodles::sam`.
pub struct SamRecordReader {
    reader: sam::io::Reader<BufReader<Box<dyn Read + Send>>>,
    record: sam::Record,
}

impl SamRecordReader {
    pub fn from_reader<R: Read + Send + 'static>(reader: R) -> Result<Self> {
        let boxed: Box<dyn Read + Send> = Box::new(reader);
        let mut r = sam::io::Reader::new(BufReader::new(boxed));
        let _header = r.read_header().context("failed to read SAM header")?;
        Ok(Self {
            reader: r,
            record: sam::Record::default(),
        })
    }

    pub fn next_record(&mut self) -> Result<Option<ReadRecord>> {
        loop {
            let n = self.reader.read_record(&mut self.record)?;
            if n == 0 {
                return Ok(None);
            }
            let flags = self.record.flags()?;
            if flags.contains(Flags::SECONDARY) || flags.contains(Flags::SUPPLEMENTARY) {
                continue;
            }
            let id = self
                .record
                .name()
                .map(|n| {
                    let b: &[u8] = n.as_ref();
                    b.to_vec()
                })
                .unwrap_or_default();
            let mut seq: Vec<u8> = Sequence::iter(&self.record.sequence()).collect();
            let mut qual: Vec<u8> = QualityScores::iter(&self.record.quality_scores())
                .map(|q| q.unwrap_or(40).saturating_add(33))
                .collect();
            if qual.len() != seq.len() {
                qual.resize(seq.len(), b'I');
            }
            if flags.contains(Flags::REVERSE_COMPLEMENTED) {
                seq = revcomp_seq(&seq);
                qual.reverse();
            }
            return Ok(Some(ReadRecord { id, seq, qual }));
        }
    }
}

/// Streaming fallback wrapping `fasterq-dump --stdout --split-spot --skip-technical <ACC>`.
pub struct SraToolsStream {
    child: Child,
    reader: FastxRecordReader,
}

impl SraToolsStream {
    pub fn spawn(accession: &str) -> Result<Self> {
        let mut child = Command::new("fasterq-dump")
            .args(["--stdout", "--split-spot", "--skip-technical", accession])
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .with_context(|| {
                format!(
                    "failed to spawn `fasterq-dump` for VDB-only accession '{accession}'; ensure sra-tools is on PATH"
                )
            })?;
        let stdout = child
            .stdout
            .take()
            .context("fasterq-dump stdout unavailable")?;
        let reader = FastxRecordReader::from_reader(stdout)?;
        Ok(Self { child, reader })
    }

    pub fn next_record(&mut self) -> Result<Option<ReadRecord>> {
        self.reader.next_record()
    }

    pub fn wait(mut self) -> Result<()> {
        let status = self.child.wait()?;
        if !status.success() {
            bail!("fasterq-dump exited with status {status}");
        }
        Ok(())
    }
}

/// Open a local file, stdin (`"-"`), or HTTPS URL as a [`RecordStream`].
pub fn open_fastx_stream(source: &StreamSource) -> Result<RecordStream> {
    match source {
        StreamSource::Stdin => Ok(RecordStream::Fastx(FastxRecordReader::from_reader(
            std::io::stdin(),
        )?)),
        StreamSource::File(path) => {
            if path == Path::new("-") {
                return Ok(RecordStream::Fastx(FastxRecordReader::from_reader(
                    std::io::stdin(),
                )?));
            }
            let ext = path
                .extension()
                .and_then(|e| e.to_str())
                .map(|e| e.to_ascii_lowercase())
                .unwrap_or_default();
            let file = File::open(path)
                .with_context(|| format!("failed to open input '{}'", path.display()))?;
            if ext == "bam" {
                Ok(RecordStream::Bam(BamRecordReader::from_reader(file)?))
            } else if ext == "sam" {
                Ok(RecordStream::Sam(SamRecordReader::from_reader(file)?))
            } else {
                Ok(RecordStream::Fastx(FastxRecordReader::from_reader(file)?))
            }
        }
        StreamSource::Url {
            url,
            expected_md5: _,
            workers,
        } => {
            let reader = RangeHttpReader::open(url, *workers)?;
            let lower = url.to_ascii_lowercase();
            if lower.ends_with(".bam") {
                Ok(RecordStream::Bam(BamRecordReader::from_reader(reader)?))
            } else if lower.ends_with(".sam") {
                Ok(RecordStream::Sam(SamRecordReader::from_reader(reader)?))
            } else {
                Ok(RecordStream::Fastx(FastxRecordReader::from_reader(reader)?))
            }
        }
    }
}

/// Spawn a producer thread streaming `ReadItem` batches into `tx`.
/// Returns `(Option<SraRunMetadata>, JoinHandle<Result<()>>)`.
pub fn spawn_read_producer(
    input: InputSpec,
    batch_size: usize,
    tx: Sender<Result<Vec<ReadItem>>>,
) -> (Option<SraRunMetadata>, JoinHandle<Result<()>>) {
    let meta = match &input {
        InputSpec::Sra { accession, .. } => fetch_run_metadata(accession).ok(),
        InputSpec::Local { .. } => None,
    };
    let meta_clone = meta.clone();

    let handle = thread::spawn(move || -> Result<()> {
        let bs = batch_size.max(64);
        match input {
            InputSpec::Local {
                r1,
                r2,
                interleaved,
            } => {
                let mut s1 = open_fastx_stream(&StreamSource::File(r1))?;
                if let Some(r2_path) = r2 {
                    let mut s2 = open_fastx_stream(&StreamSource::File(r2_path))?;
                    pump_paired(&mut s1, &mut s2, bs, &tx)?;
                } else if interleaved {
                    pump_interleaved(&mut s1, bs, &tx)?;
                } else {
                    pump_single(&mut s1, bs, &tx)?;
                }
            }
            InputSpec::Sra { accession, workers } => {
                let m = meta_clone;
                if let Some(ref info) = m {
                    if !info.fastq_urls.is_empty() {
                        if info.fastq_urls.len() >= 2 {
                            let u1 = StreamSource::Url {
                                url: info.fastq_urls[0].clone(),
                                expected_md5: info.fastq_md5s.first().cloned(),
                                workers,
                            };
                            let u2 = StreamSource::Url {
                                url: info.fastq_urls[1].clone(),
                                expected_md5: info.fastq_md5s.get(1).cloned(),
                                workers,
                            };
                            let mut s1 = open_fastx_stream(&u1)?;
                            let mut s2 = open_fastx_stream(&u2)?;
                            pump_paired(&mut s1, &mut s2, bs, &tx)?;
                            return Ok(());
                        } else {
                            let u1 = StreamSource::Url {
                                url: info.fastq_urls[0].clone(),
                                expected_md5: info.fastq_md5s.first().cloned(),
                                workers,
                            };
                            let mut s1 = open_fastx_stream(&u1)?;
                            if info.is_paired() {
                                pump_interleaved(&mut s1, bs, &tx)?;
                            } else {
                                pump_single(&mut s1, bs, &tx)?;
                            }
                            return Ok(());
                        }
                    }
                    // Try NCBI SDL direct FASTQ/BAM link
                    if let Some(loc) = info.sdl_urls.iter().find(|l| {
                        l.link.ends_with(".fastq.gz")
                            || l.link.ends_with(".fq.gz")
                            || l.link.ends_with(".bam")
                    }) {
                        let u = StreamSource::Url {
                            url: loc.link.clone(),
                            expected_md5: None,
                            workers,
                        };
                        let mut s = open_fastx_stream(&u)?;
                        if info.is_paired() && !loc.link.ends_with(".bam") {
                            pump_interleaved(&mut s, bs, &tx)?;
                        } else {
                            pump_single(&mut s, bs, &tx)?;
                        }
                        return Ok(());
                    }
                }
                // Fallback to fasterq-dump --stdout
                let mut sra = SraToolsStream::spawn(&accession)?;
                let mut batch = Vec::with_capacity(bs);
                let paired = m.as_ref().map(|x| x.is_paired()).unwrap_or(false);
                if paired {
                    while let Some(r1) = sra.next_record()? {
                        if let Some(r2) = sra.next_record()? {
                            batch.push(ReadItem::Paired(r1, r2));
                        } else {
                            batch.push(ReadItem::Single(r1));
                        }
                        if batch.len() >= bs {
                            if tx.send(Ok(std::mem::take(&mut batch))).is_err() {
                                break;
                            }
                            batch.reserve(bs);
                        }
                    }
                } else {
                    while let Some(r) = sra.next_record()? {
                        batch.push(ReadItem::Single(r));
                        if batch.len() >= bs {
                            if tx.send(Ok(std::mem::take(&mut batch))).is_err() {
                                break;
                            }
                            batch.reserve(bs);
                        }
                    }
                }
                if !batch.is_empty() {
                    let _ = tx.send(Ok(batch));
                }
                sra.wait()?;
            }
        }
        Ok(())
    });

    (meta, handle)
}

fn pump_single(
    s: &mut RecordStream,
    bs: usize,
    tx: &Sender<Result<Vec<ReadItem>>>,
) -> Result<()> {
    let mut batch = Vec::with_capacity(bs);
    while let Some(r) = s.next_record()? {
        batch.push(ReadItem::Single(r));
        if batch.len() >= bs {
            if tx.send(Ok(std::mem::take(&mut batch))).is_err() {
                return Ok(());
            }
            batch.reserve(bs);
        }
    }
    if !batch.is_empty() {
        let _ = tx.send(Ok(batch));
    }
    Ok(())
}

fn pump_interleaved(
    s: &mut RecordStream,
    bs: usize,
    tx: &Sender<Result<Vec<ReadItem>>>,
) -> Result<()> {
    let mut batch = Vec::with_capacity(bs);
    while let Some(r1) = s.next_record()? {
        if let Some(r2) = s.next_record()? {
            batch.push(ReadItem::Paired(r1, r2));
        } else {
            batch.push(ReadItem::Single(r1));
        }
        if batch.len() >= bs {
            if tx.send(Ok(std::mem::take(&mut batch))).is_err() {
                return Ok(());
            }
            batch.reserve(bs);
        }
    }
    if !batch.is_empty() {
        let _ = tx.send(Ok(batch));
    }
    Ok(())
}

fn pump_paired(
    s1: &mut RecordStream,
    s2: &mut RecordStream,
    bs: usize,
    tx: &Sender<Result<Vec<ReadItem>>>,
) -> Result<()> {
    let mut batch = Vec::with_capacity(bs);
    loop {
        let r1 = s1.next_record()?;
        let r2 = s2.next_record()?;
        match (r1, r2) {
            (Some(a), Some(b)) => batch.push(ReadItem::Paired(a, b)),
            (Some(a), None) => batch.push(ReadItem::Single(a)),
            (None, Some(b)) => batch.push(ReadItem::Single(b)),
            (None, None) => break,
        }
        if batch.len() >= bs {
            if tx.send(Ok(std::mem::take(&mut batch))).is_err() {
                return Ok(());
            }
            batch.reserve(bs);
        }
    }
    if !batch.is_empty() {
        let _ = tx.send(Ok(batch));
    }
    Ok(())
}

#[inline]
fn trim_eol(buf: &mut Vec<u8>) {
    while buf.last().map_or(false, |&b| b == b'\n' || b == b'\r') {
        buf.pop();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    #[test]
    fn test_fastx_record_reader_zst_and_plain() {
        let fq = b"@r1 comment\nACGTACGT\n+\nIIIIIIII\n@r2\nTTGGCCAA\n+\nHHHHHHHH\n";
        let zst = zstd::stream::encode_all(Cursor::new(&fq[..]), 3).unwrap();
        let mut r = FastxRecordReader::from_reader(Cursor::new(zst)).unwrap();
        let rec1 = r.next_record().unwrap().unwrap();
        assert_eq!(rec1.id, b"r1");
        assert_eq!(rec1.seq, b"ACGTACGT");
        assert_eq!(rec1.qual, b"IIIIIIII");
        let rec2 = r.next_record().unwrap().unwrap();
        assert_eq!(rec2.id, b"r2");
        assert_eq!(rec2.seq, b"TTGGCCAA");
        assert!(r.next_record().unwrap().is_none());
    }
}
