//! BAM file writer with optional BAI index co-production.
//!
//! [`BamWriter`] serializes [`OwnedBamRecord`] values
//! into BGZF-compressed BAM format and optionally co-produces a BAI index during writing.
//!
//! A record built, written and read back:
//!
//! ```
//! use seqair::bam::{BamHeader, BamWriterBuilder, OwnedBamRecord, RawBamRecord};
//! use seqair::bam::cigar::{CigarOp, CigarOpType};
//! use seqair::bam::header::PgRecord;
//! use seqair::bam::stream::BamStreamReader;
//! use seqair_types::{IupacBase, MappingQuality, Pos0};
//!
//! let mut header = BamHeader::from_sam_text("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n")?;
//! header.add_pg(PgRecord {
//!     id: "my-tool".into(),
//!     pn: Some("my-tool".into()),
//!     vn: Some("1.0".into()),
//!     cl: None,
//!     ds: None,
//!     pp: None,
//! })?;
//!
//! let mut record = OwnedBamRecord::builder(header.tid("chr1"), Pos0::new(99), b"read1".to_vec())
//!     .mapq(MappingQuality::from_byte(60))
//!     .cigar(vec![CigarOp::new(CigarOpType::Match, 4)])
//!     .seq(IupacBase::from_ascii_slice(b"ACGT"))
//!     .build()?;
//! record.aux.set_int(*b"NM", 0)?;
//!
//! let mut writer = BamWriterBuilder::to_writer(Vec::new(), &header).build()?;
//! writer.write(&record)?;
//! let (bam, _) = writer.finish()?;
//!
//! let mut reader = BamStreamReader::new(&bam[..])?;
//! let mut read = RawBamRecord::default();
//! assert!(reader.read_record(&mut read)?);
//! assert_eq!(read.qname(), b"read1");
//! assert_eq!(read.pos(), Pos0::new(99));
//! assert!(!reader.read_record(&mut read)?, "one record");
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! Rewriting a coordinate-sorted BAM record by record, untouched, with its
//! `.bai` built on the way and compression on four threads:
//!
//! ```
//! use seqair::bam::{BamHeader, BamWriterBuilder, RawBamRecord};
//! use seqair::bam::stream::BamStreamReader;
//! use std::fs::File;
//! # let input = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/test.bam");
//! # let dir = tempfile::tempdir()?;
//! # let output = dir.path().join("out.bam");
//!
//! let mut reader = BamStreamReader::new(File::open(&input)?)?;
//! let header = BamHeader::from_template(reader.header());
//! let mut writer = BamWriterBuilder::to_path(&output, &header)
//!     .write_index(true)
//!     .compression_threads(4)
//!     .build()?;
//! let mut record = RawBamRecord::default();
//! while reader.read_record(&mut record)? {
//!     writer.write_raw(&record)?;
//! }
//! let (_file, index) = writer.finish()?;
//! if let Some(index) = index {
//!     index.write_bai(File::create(output.with_extension("bam.bai"))?, header.target_count())?;
//! }
//! # assert!(output.with_extension("bam.bai").exists());
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

use super::bgzf_writer::{BgzfSink, Compressors};
use super::header::{BamHeader, BamHeaderError};
use super::long_cigar::WireCigar;
use super::owned_record::{OwnedBamRecord, OwnedRecordError};
use super::raw_record::RawBamRecord;
use super::record_idx::RecordIdx;
use super::record_store::RecordStore;
use crate::io::{BgzfError, CompressionLevel, IndexBuilder, IndexError};
use crate::reader::Tid;
use seqair_types::Pos0;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;
use thiserror::Error;

/// Maximum record size the writer will accept (matching reader's 2 MiB cap).
use super::record::MAX_RECORD_SIZE;

// Limits matching the reader (header.rs) — the writer should never produce
// data that the reader would reject.
const MAX_HEADER_TEXT: usize = 256 * 1024 * 1024; // 256 MiB (same as reader)
const MAX_REFERENCES: usize = 1_000_000; // same as reader
const MAX_REF_NAME: usize = 256 * 1024; // 256 KiB (same as reader)

// r[impl bam_writer.error_type]
/// Errors from BAM writing operations.
#[derive(Debug, Error)]
#[non_exhaustive]
pub enum BamWriteError {
    /// I/O error from the underlying stream.
    #[error("I/O error")]
    Io {
        #[from]
        source: io::Error,
    },

    /// BGZF compression error.
    #[error("BGZF error")]
    Bgzf {
        #[from]
        source: BgzfError,
    },

    /// Record serialization error.
    #[error("record error")]
    Record {
        #[from]
        source: OwnedRecordError,
    },

    /// Index building error (e.g. unsorted input).
    #[error("index error")]
    Index {
        #[from]
        source: IndexError,
    },

    /// Header serialization error.
    #[error("header error")]
    Header {
        #[from]
        source: BamHeaderError,
    },

    /// Writer was poisoned after a previous write failure.
    #[error("writer poisoned after previous error")]
    Poisoned,

    /// Record exceeds the 2 MiB size limit.
    #[error("record size {size} exceeds {MAX_RECORD_SIZE} byte limit")]
    RecordTooLarge { size: usize },

    /// Mapped record (flags & 0x4 == 0) with no reference sequence. Only
    /// checked when the writer is building an index, which cannot place such a
    /// record.
    #[error("mapped record has no reference (structurally invalid)")]
    MappedWithoutReference,

    // r[impl record_store.record_idx.resolution]
    /// [`BamWriter::write_store_record`] was given an index the store does not
    /// hold.
    #[error("no record {idx} in the store")]
    NoSuchRecord { idx: RecordIdx },

    // r[impl bam_writer.write_raw]
    /// A raw record names reference `tid`, which the writer's header (of
    /// `n_targets` targets) does not have.
    #[error("record references target {tid}, but the header has only {n_targets} targets")]
    TidOutOfRange { tid: u32, n_targets: usize },
}

// r[impl bam_writer.create_from_path]
// r[impl bam_writer.header_eager]
/// BAM file writer with optional BAI index co-production.
///
/// The header is written eagerly during construction. Records are written one
/// at a time via [`write`](Self::write). Call [`finish`](Self::finish) to flush
/// and retrieve the inner writer and optional index builder.
pub struct BamWriter<W: Write> {
    bgzf: BgzfSink<W>,
    index: Option<IndexBuilder>,
    buf: Vec<u8>,
    poisoned: bool,
    /// The header's target count, which every record's reference ids must be
    /// below.
    n_targets: usize,
}

impl<W: Write> BamWriter<W> {
    /// Construct from a BGZF sink and write the BAM header eagerly.
    fn from_bgzf(
        mut bgzf: BgzfSink<W>,
        header: &BamHeader,
        build_index: bool,
    ) -> Result<Self, BamWriteError> {
        write_bam_header(&mut bgzf, header)?;

        // r[impl bam_writer.index_coproduction]
        let index = if build_index {
            let voff = bgzf.index_offset();
            Some(IndexBuilder::bai(header.target_count(), voff))
        } else {
            None
        };

        Ok(Self {
            bgzf,
            index,
            buf: Vec::with_capacity(512),
            poisoned: false,
            n_targets: header.target_count(),
        })
    }

    // r[impl bam_writer.write_record]
    /// Write a single record to the BAM file.
    pub fn write(&mut self, record: &OwnedBamRecord) -> Result<(), BamWriteError> {
        // r[impl bam_writer.error_poisoning+2]
        if self.poisoned {
            return Err(BamWriteError::Poisoned);
        }

        match self.write_inner(record) {
            Ok(()) => Ok(()),
            Err(e) => {
                self.poisoned = true;
                Err(e)
            }
        }
    }

    fn write_inner(&mut self, record: &OwnedBamRecord) -> Result<(), BamWriteError> {
        // r[impl bam_writer.reuse_buffers]
        self.buf.clear();
        record.to_bam_bytes(&mut self.buf)?;

        let beg = record.pos.map(seqair_types::Pos0::as_u64).unwrap_or(0);
        // `end_pos` is the last covered base; the index wants the exclusive end.
        let end = record.end_pos().map_or(beg, |p| p.as_u64().saturating_add(1));
        self.finalize_record(record.tid, record.flags.is_unmapped(), beg, end)
    }

    // r[impl bam_writer.record_size_limit]
    // r[impl bam_writer.validate_before_write+2]
    // r[impl bam_writer.index_record_dispatch]
    // r[impl bam_writer.flush_before_record]
    // r[impl bam_writer.insertion_order]
    // r[impl bam_writer.index_sort_order]
    /// Common post-encode path shared by `write` and `write_store_record`:
    /// validate size, indexability and sort order, write the BGZF block,
    /// then push to the index. `self.buf` must already hold the record bytes (without
    /// the 4-byte `block_size` prefix). `beg`/`end_pos` are the BAI inputs;
    /// for unmapped records the helper collapses `end` to `beg`+1.
    fn finalize_record(
        &mut self,
        tid: Option<Tid>,
        is_unmapped: bool,
        beg: u64,
        end_pos: u64,
    ) -> Result<(), BamWriteError> {
        if self.buf.len() > MAX_RECORD_SIZE {
            return Err(BamWriteError::RecordTooLarge { size: self.buf.len() });
        }

        // Validate indexability BEFORE writing to BGZF — a failed validation
        // after writing would leave the record in the stream but poison the
        // writer.
        if self.index.is_some() && tid.is_none() && !is_unmapped {
            return Err(BamWriteError::MappedWithoutReference);
        }
        // Placed unmapped: beg = end = pos. Mapped: end = end_pos.
        let end = if is_unmapped { beg } else { end_pos };
        let end = end.max(beg.saturating_add(1));
        // What the index refuses (out of order, past its range) is refused
        // before the stream too.
        if let Some(index) = &self.index
            && let Some(tid) = tid.map(Tid::as_u32)
        {
            index.check(tid, beg, end)?;
        }

        // Safe: buf.len() <= MAX_RECORD_SIZE (2 MiB) < i32::MAX, checked above.
        debug_assert!(self.buf.len() <= MAX_RECORD_SIZE);
        #[expect(
            clippy::cast_possible_truncation,
            clippy::cast_possible_wrap,
            reason = "buf.len() ≤ MAX_RECORD_SIZE (2 MiB) < i32::MAX; debug_assert enforces invariant"
        )]
        let block_size = self.buf.len() as i32;
        let total = 4usize.saturating_add(self.buf.len());

        self.bgzf.flush_if_needed(total)?;
        if let Some(ref mut index) = self.index {
            index.amend_last(self.bgzf.index_offset());
        }
        self.bgzf.write_all(&block_size.to_le_bytes())?;
        self.bgzf.write_all(&self.buf)?;

        // Push to index after writing (offset convention: offset AFTER the
        // record). Fully unmapped records (no reference) are only counted.
        if let Some(ref mut index) = self.index
            && tid.is_none()
        {
            index.push_no_coor(self.bgzf.index_offset());
        }
        if let Some(ref mut index) = self.index
            && let Some(tid) = tid.map(Tid::as_u32)
        {
            let voff = self.bgzf.index_offset();
            if is_unmapped {
                index.push_unmapped(tid, beg, end, voff)?;
            } else {
                index.push(tid, beg, end, voff)?;
            }
        }

        Ok(())
    }

    // r[impl bam_writer.write_raw]
    /// Write a [`RawBamRecord`] — as read by a streaming reader — byte for
    /// byte, without decoding or re-encoding it.
    ///
    /// The record was validated against the header it was read with; its
    /// reference ids must also name targets of this writer's header, which is
    /// checked. That the two headers list the *same* targets in the same order
    /// is the caller's to ensure (writing with the input's own header does).
    ///
    /// # Errors
    /// [`BamWriteError::TidOutOfRange`] for a reference id this writer's header
    /// lacks, and the errors of [`Self::write`]. Any error poisons the writer.
    pub fn write_raw(&mut self, record: &RawBamRecord) -> Result<(), BamWriteError> {
        if self.poisoned {
            return Err(BamWriteError::Poisoned);
        }
        match self.write_raw_inner(record) {
            Ok(()) => Ok(()),
            Err(e) => {
                self.poisoned = true;
                Err(e)
            }
        }
    }

    fn write_raw_inner(&mut self, record: &RawBamRecord) -> Result<(), BamWriteError> {
        for tid in [record.tid(), record.mate_fields().tid].into_iter().flatten() {
            if tid.as_usize() >= self.n_targets {
                return Err(BamWriteError::TidOutOfRange {
                    tid: tid.as_u32(),
                    n_targets: self.n_targets,
                });
            }
        }
        self.buf.clear();
        self.buf.extend_from_slice(record.as_payload());
        let beg = record.pos().map_or(0, Pos0::as_u64);
        // `end_pos` is the last covered base; the index wants the exclusive end.
        let end = record.end_pos().map_or(beg, |p| p.as_u64().saturating_add(1));
        // As htslib's `hts_idx_push`, a record without a reference is counted as
        // unplaced whatever its FLAG says, rather than refused.
        let unmapped = record.flags().is_unmapped() || record.tid().is_none();
        self.finalize_record(record.tid(), unmapped, beg, end)
    }

    // r[impl bam_writer.write_store_record+1]
    /// Write a record directly from a [`RecordStore`] without constructing an
    /// intermediate [`OwnedBamRecord`].
    ///
    /// Serializes the record's BAM binary representation into the writer's
    /// reusable buffer, packing the stored 4-bit codes back into SEQ, so the
    /// sequence is the one that was read, `=` and ambiguity codes included.
    /// CIGAR, quality, and aux data are already in BAM wire format in the
    /// store's slabs and are copied directly.
    ///
    /// Like [`OwnedBamRecord::to_bam_bytes`], this writes a CIGAR of more
    /// than 65535 operations as BAM's placeholder with the real CIGAR in a
    /// trailing `CG:B:I` tag (`r[bam_writer.store_long_cigar]`).
    pub fn write_store_record(
        &mut self,
        store: &RecordStore,
        idx: RecordIdx,
    ) -> Result<(), BamWriteError> {
        if self.poisoned {
            return Err(BamWriteError::Poisoned);
        }
        match self.write_store_record_inner(store, idx) {
            Ok(()) => Ok(()),
            Err(e) => {
                self.poisoned = true;
                Err(e)
            }
        }
    }

    #[allow(
        clippy::cast_possible_truncation,
        clippy::cast_possible_wrap,
        clippy::arithmetic_side_effects,
        reason = "all casts validated by bounds checks or BAM field limits"
    )]
    fn write_store_record_inner(
        &mut self,
        store: &RecordStore,
        idx: RecordIdx,
    ) -> Result<(), BamWriteError> {
        let rec = store.record(idx).ok_or(BamWriteError::NoSuchRecord { idx })?;
        let qname = rec.qname();
        let cigar = rec.cigar();
        let seq = rec.seq();
        let qual = rec.qual();
        let aux = rec.aux();

        // Validate field limits (matching OwnedBamRecord::to_bam_bytes).
        // r[impl bam_writer.store_long_cigar]
        let cigar = WireCigar::new(cigar, rec.seq_len as usize, rec.tid.is_some())
            .map_err(OwnedRecordError::from)?;
        if qname.len() > 254 {
            return Err(OwnedRecordError::QnameTooLong { len: qname.len() }.into());
        }
        if rec.seq_len > i32::MAX as u32 {
            return Err(OwnedRecordError::SeqLengthOverflow { len: rec.seq_len as usize }.into());
        }

        // qname.len() + 1 fits in u8 since qname.len() ≤ 254 (validated above).
        let l_read_name = (qname.len() as u8).saturating_add(1);

        // r[impl bam_writer.store_record_bin]
        // `end_pos` is the last covered base (`r[bam.record.end_pos]`); BAI
        // wants the exclusive end, and htslib bins an unmapped record as one
        // base wide.
        let beg = rec.pos.as_u64();
        let end = if rec.flags.is_unmapped() {
            beg.saturating_add(1)
        } else {
            rec.end_pos.as_u64().saturating_add(1)
        };
        let bin = crate::io::reg2bin(beg, end, 14, 5) as u16;

        self.buf.clear();
        super::record::encode_fixed_header(
            &mut self.buf,
            &super::record::FixedHeaderFields {
                tid: rec.tid,
                pos: Some(rec.pos),
                bin,
                mapq: rec.mapq,
                l_read_name,
                flags: rec.flags.raw(),
                n_cigar_op: cigar.n_cigar_op(),
                l_seq: rec.seq_len as i32,
                mate_fields: rec.mate_fields,
            },
        );

        // qname + NUL
        self.buf.extend_from_slice(qname);
        self.buf.push(0);

        // CIGAR — typed slab is already in BAM-on-disk byte layout on LE hosts.
        cigar.write_cigar(&mut self.buf);

        super::seq::encode_iupac_bases_into(seq, &mut self.buf);

        // Quality scores
        if qual.is_empty() {
            self.buf.resize(self.buf.len() + rec.seq_len as usize, 0xFF);
        } else {
            self.buf.extend_from_slice(seqair_types::BaseQuality::slice_to_bytes(qual));
        }

        // Aux tags (raw BAM bytes), and a long CIGAR's `CG` tag.
        cigar.write_aux(aux, &mut self.buf);

        self.finalize_record(rec.tid, rec.flags.is_unmapped(), beg, end)
    }

    // r[impl bam_writer.finish]
    // r[impl bam_writer.index_finish]
    /// Flush all data, finalize the index, write the BGZF EOF block, and return
    /// the inner writer and optional finished `IndexBuilder`.
    pub fn finish(mut self) -> Result<(W, Option<IndexBuilder>), BamWriteError> {
        if let Some(ref mut index) = self.index {
            // End the last block first, so the index ends at the next block's
            // start, `(block, 0)`, as htslib's does (`r[index_builder.amend_last]`).
            self.bgzf.flush_if_needed(usize::MAX)?;
            index.finish(self.bgzf.index_offset())?;
        }
        let inner = self.bgzf.finish(self.index.as_mut())?;
        Ok((inner, self.index))
    }
}

/// Target marker: writer targets a filesystem path. The file is created on
/// [`BamWriterBuilder::build`].
#[derive(Debug)]
pub struct ToPath<'a> {
    pub(crate) path: &'a Path,
}

/// Target marker: writer targets a caller-supplied [`Write`] sink.
#[derive(Debug)]
pub struct ToWriter<W> {
    pub(crate) writer: W,
}

/// Configuration builder for [`BamWriter`].
///
/// Construct with [`BamWriterBuilder::to_path`] (filesystem path) or
/// [`BamWriterBuilder::to_writer`] (arbitrary [`Write`] sink). The header is
/// required at construction; everything else has a default. Call
/// [`Self::build`] to produce the writer.
#[derive(Debug)]
pub struct BamWriterBuilder<'a, T> {
    target: T,
    header: &'a BamHeader,
    write_index: bool,
    compression_level: CompressionLevel,
    compression: Compressors,
}

impl<'a> BamWriterBuilder<'a, ToPath<'a>> {
    // r[impl bam_writer.create_from_path]
    /// Start configuring a [`BamWriter`] writing to a file path.
    ///
    /// Defaults: compression level 6, no index co-production. Configure with
    /// [`Self::write_index`] / [`Self::compression_level`], then call
    /// [`Self::build`] to create the file and write the BAM header.
    pub fn to_path(path: &'a Path, header: &'a BamHeader) -> Self {
        Self::with_target(ToPath { path }, header)
    }
}

impl<'a, W: Write> BamWriterBuilder<'a, ToWriter<W>> {
    // r[impl bam_writer.create_from_stdout]
    /// Start configuring a [`BamWriter`] over an arbitrary [`Write`] sink
    /// (e.g. `io::stdout()`).
    pub fn to_writer(writer: W, header: &'a BamHeader) -> Self {
        Self::with_target(ToWriter { writer }, header)
    }
}

impl<'a, T> BamWriterBuilder<'a, T> {
    fn with_target(target: T, header: &'a BamHeader) -> Self {
        Self {
            target,
            header,
            write_index: false,
            compression_level: CompressionLevel::default(),
            compression: Compressors::Inline,
        }
    }

    /// Co-produce a BAI index during writing. Defaults to `false`.
    ///
    /// Only meaningful when the underlying writer corresponds to a
    /// seekable/sidecar-friendly target (e.g. a file). Stdout output cannot
    /// usefully consume the produced index.
    #[must_use]
    pub fn write_index(mut self, build_index: bool) -> Self {
        self.write_index = build_index;
        self
    }

    // r[impl bam_writer.compression_level]
    /// Override the BGZF compression level. Defaults to
    /// [`CompressionLevel::Level6`] (htslib's default). Level 1 is commonly
    /// used in pipelines that re-compress downstream.
    #[must_use]
    pub fn compression_level(mut self, level: CompressionLevel) -> Self {
        self.compression_level = level;
        self
    }

    // r[impl bam_writer.multithreaded_compression+3]
    /// Compress BGZF blocks on `threads` threads of the writer's own (a rayon
    /// pool it starts in [`build`](Self::build)). Defaults to `0`: compress
    /// on the calling thread.
    ///
    /// The calling thread keeps serializing records and writes the compressed
    /// blocks in order, so the output — BAM and co-produced BAI — is
    /// byte-identical to the single-threaded writer's at the same level. This
    /// is htslib's `hts_set_threads`.
    #[must_use]
    pub fn compression_threads(mut self, threads: usize) -> Self {
        self.compression = Compressors::threads(threads);
        self
    }

    // r[impl bam_writer.multithreaded_compression+3]
    /// Compress with up to a few times `threads` blocks in flight on `pool`,
    /// a rayon pool shared with other work, instead of threads of the
    /// writer's own. Blocks then wait behind the pool's other jobs, and a job
    /// that blocks until this writer has written (a producer on a bounded
    /// channel to the writing thread) can stop it for good: share a pool only
    /// with work that does not wait for the writer.
    #[must_use]
    pub fn compression_threads_in(
        mut self,
        threads: usize,
        pool: impl Into<std::sync::Arc<rayon_core::ThreadPool>>,
    ) -> Self {
        self.compression = Compressors::threads_in(threads, pool.into());
        self
    }
}

impl<'a> BamWriterBuilder<'a, ToPath<'a>> {
    /// Create the file, wrap it in [`BufWriter`] and a BGZF compressor
    /// ([`BgzfWriter`](crate::io::BgzfWriter), or a rayon pool under
    /// [`compression_threads`](Self::compression_threads)), and write the BAM
    /// header eagerly.
    pub fn build(self) -> Result<BamWriter<BufWriter<File>>, BamWriteError> {
        // The pool first: a pool that cannot start leaves no empty file.
        let pool = self.compression.start()?;
        let file = File::create(self.target.path)?;
        let inner = BufWriter::new(file);
        let bgzf = BgzfSink::on(inner, self.compression_level, pool);
        BamWriter::from_bgzf(bgzf, self.header, self.write_index)
    }
}

impl<W: Write> BamWriterBuilder<'_, ToWriter<W>> {
    /// Wrap the supplied writer in a BGZF compressor
    /// ([`BgzfWriter`](crate::io::BgzfWriter), or a rayon pool under
    /// [`compression_threads`](Self::compression_threads)), and write the BAM
    /// header eagerly.
    ///
    /// `write_index(true)` is honoured only on path targets; for an arbitrary
    /// writer there is no sidecar `.bai` location, and BAI virtual offsets
    /// only make sense for a seekable BAM file. If set, the request is
    /// dropped (no `IndexBuilder` is constructed) and an `info!` is logged.
    ///
    /// A [`compression_threads`](Self::compression_threads) pool that cannot
    /// start fails this with [`BgzfError::CompressionPool`] before anything
    /// is written; the writer is dropped with the builder.
    pub fn build(self) -> Result<BamWriter<W>, BamWriteError> {
        if self.write_index {
            tracing::info!(
                "BAI index requested but not available when writing to a non-path target; \
                 skipping index construction"
            );
        }
        let pool = self.compression.start()?;
        let bgzf = BgzfSink::on(self.target.writer, self.compression_level, pool);
        BamWriter::from_bgzf(bgzf, self.header, false)
    }
}

// r[impl bam_writer.magic]
// r[impl bam_writer.header_text]
// r[impl bam_writer.header_references]
/// Write the BAM binary header (magic + text + references) to a BGZF stream.
fn write_bam_header<W: Write>(
    bgzf: &mut BgzfSink<W>,
    header: &BamHeader,
) -> Result<(), BamWriteError> {
    let mut buf = Vec::new();

    // r[impl bam_writer.magic]
    buf.extend_from_slice(b"BAM\x01");

    // r[impl bam_writer.header_text]
    let text = header.header_text().as_bytes();
    if text.len() > MAX_HEADER_TEXT {
        return Err(BamHeaderError::FieldTooLarge {
            field: "l_text",
            value: text.len(),
            limit: MAX_HEADER_TEXT,
        }
        .into());
    }
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_possible_wrap,
        reason = "text.len() ≤ MAX_HEADER_TEXT (256 MiB) < i32::MAX; validated above"
    )]
    buf.extend_from_slice(&(text.len() as i32).to_le_bytes());
    buf.extend_from_slice(text);

    // r[impl bam_writer.header_references]
    if header.target_count() > MAX_REFERENCES {
        return Err(BamHeaderError::FieldTooLarge {
            field: "n_ref",
            value: header.target_count(),
            limit: MAX_REFERENCES,
        }
        .into());
    }
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_possible_wrap,
        reason = "target_count() ≤ MAX_REFERENCES (1M) < i32::MAX; validated above"
    )]
    buf.extend_from_slice(&(header.target_count() as i32).to_le_bytes());
    for target in header.targets() {
        let name = target.name.as_bytes();
        let name_with_nul = name.len().saturating_add(1);
        if name_with_nul > MAX_REF_NAME {
            return Err(BamHeaderError::FieldTooLarge {
                field: "l_name",
                value: name_with_nul,
                limit: MAX_REF_NAME,
            }
            .into());
        }
        #[expect(
            clippy::cast_possible_truncation,
            clippy::cast_possible_wrap,
            reason = "name_with_nul ≤ MAX_REF_NAME (256 KiB) < i32::MAX; validated above"
        )]
        buf.extend_from_slice(&(name_with_nul as i32).to_le_bytes());
        buf.extend_from_slice(name);
        buf.push(0); // NUL terminator
        // BAM stores l_ref as i32; reject contigs > i32::MAX (≈2.1 Gbp).
        // This is the BAM format limit — no reasonable contig exceeds this.
        let l_ref =
            i32::try_from(target.length).map_err(|_| BamHeaderError::FieldTooLarge {
                field: "l_ref",
                #[expect(
                    clippy::cast_possible_truncation,
                    reason = "target.length is u64; cast to usize for error reporting only (display value)"
                )]
                value: target.length as usize,
                limit: i32::MAX as usize,
            })?;
        buf.extend_from_slice(&l_ref.to_le_bytes());
    }

    bgzf.write_all(&buf)?;
    Ok(())
}

#[cfg(test)]
#[allow(clippy::arithmetic_side_effects, reason = "test arithmetic on known small values")]
mod tests {
    use super::super::aux_data::AuxData;
    use super::super::cigar::{CigarOp, CigarOpType};
    use super::super::test_util::push_one_record_from_bgzf;
    use super::*;
    use crate::bam::MateFields;
    use crate::bam::test_util::tid;
    use seqair_types::BamFlags;
    use seqair_types::BaseQuality;
    use seqair_types::IupacBase;
    use seqair_types::MappingQuality;
    use seqair_types::Pos0;

    fn test_header() -> BamHeader {
        BamHeader::from_sam_text(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:248956422\n@SQ\tSN:chr2\tLN:242193529\n",
        )
        .unwrap()
    }

    fn test_record(tid: Option<Tid>, pos: u32, qname: &[u8]) -> OwnedBamRecord {
        OwnedBamRecord::builder(tid, Some(Pos0::new(pos).unwrap()), qname.to_vec())
            .mapq(MappingQuality::from_byte(30))
            .cigar(vec![CigarOp::new(CigarOpType::Match, 5)])
            .seq(vec![IupacBase::A, IupacBase::C, IupacBase::G, IupacBase::T, IupacBase::A])
            .qual([30, 31, 32, 33, 34].map(BaseQuality::from_byte).to_vec())
            .build()
            .unwrap()
    }

    // r[verify bam_writer.test_empty_file]
    #[test]
    fn empty_bam_has_valid_structure() {
        let header = test_header();
        let mut output = Vec::new();

        {
            let writer = BamWriterBuilder::to_writer(&mut output, &header).build().unwrap();
            writer.finish().unwrap();
        }

        // Should start with BGZF magic (gzip)
        assert!(output.len() > 28);
        assert_eq!(output[0], 0x1f);
        assert_eq!(output[1], 0x8b);

        // Decompress and check BAM magic
        let mut reader = super::super::bgzf::BgzfReader::from_reader(io::Cursor::new(&output));
        let mut decompressed = Vec::new();
        reader.read_to_end(&mut decompressed).unwrap();
        assert_eq!(&decompressed[..4], b"BAM\x01");
    }

    // r[verify bam_writer.test_roundtrip]
    #[test]
    fn write_and_read_back_records() {
        let header = test_header();
        let mut output = Vec::new();

        {
            let mut writer = BamWriterBuilder::to_writer(&mut output, &header).build().unwrap();

            let rec1 = test_record(Some(tid(0)), 100, b"read1");
            let rec2 = test_record(Some(tid(0)), 200, b"read2");
            writer.write(&rec1).unwrap();
            writer.write(&rec2).unwrap();
            writer.finish().unwrap();
        }

        // Read back using BgzfReader + manual BAM record parsing
        let mut reader = super::super::bgzf::BgzfReader::from_reader(io::Cursor::new(&output));

        // Skip BAM header
        let parsed_header = BamHeader::parse(&mut reader).unwrap();
        assert_eq!(parsed_header.target_count(), 2);

        // Read records back through the production decode path (RecordStore).
        let mut store = RecordStore::new();

        let idx0 = push_one_record_from_bgzf(&mut reader, &mut store);
        assert_eq!(store.record(idx0).unwrap().qname(), b"read1");
        assert_eq!(store.record(idx0).unwrap().pos.as_u32(), 100);
        assert_eq!(store.record(idx0).unwrap().mapq, MappingQuality::from_byte(30));

        let idx1 = push_one_record_from_bgzf(&mut reader, &mut store);
        assert_eq!(store.record(idx1).unwrap().qname(), b"read2");
        assert_eq!(store.record(idx1).unwrap().pos.as_u32(), 200);
    }

    // r[verify bam_writer.error_poisoning+2]
    #[test]
    fn poisoned_writer_rejects_subsequent_writes() {
        let header = test_header();
        let mut output = Vec::new();

        let mut writer = BamWriterBuilder::to_writer(&mut output, &header).build().unwrap();

        // Force poison by writing a record with an oversized qname
        let bad_rec = OwnedBamRecord {
            tid: Some(tid(0)),
            pos: Some(Pos0::new(0).unwrap()),
            mapq: MappingQuality::from_byte(0),
            flags: BamFlags::empty(),
            mate_fields: MateFields::default(),
            qname: vec![b'A'; 255], // too long
            cigar: Vec::new(),
            seq: Vec::new(),
            qual: Vec::new(),
            aux: AuxData::new(),
        };
        assert!(writer.write(&bad_rec).is_err());

        // Subsequent writes should fail with Poisoned
        let good_rec = test_record(Some(tid(0)), 100, b"ok");
        let err = writer.write(&good_rec).unwrap_err();
        assert!(matches!(err, BamWriteError::Poisoned));
    }

    // r[verify bam_writer.index_coproduction]
    #[test]
    fn index_coproduction_produces_builder() {
        let header = test_header();
        let tmp = tempfile::NamedTempFile::new().unwrap();

        let mut writer =
            BamWriterBuilder::to_path(tmp.path(), &header).write_index(true).build().unwrap();

        let rec = test_record(Some(tid(0)), 100, b"r1");
        writer.write(&rec).unwrap();

        let (_inner, index) = writer.finish().unwrap();
        assert!(index.is_some());

        let index = index.unwrap();
        let mut bai_buf = Vec::new();
        index.write_bai(&mut bai_buf, header.target_count()).unwrap();

        assert_eq!(&bai_buf[..4], b"BAI\x01");
        let n_ref = i32::from_le_bytes([bai_buf[4], bai_buf[5], bai_buf[6], bai_buf[7]]);
        assert_eq!(n_ref, 2);
    }

    // r[verify bam_writer.test_index_unsorted]
    #[test]
    fn unsorted_records_error_with_index() {
        let header = test_header();
        let tmp = tempfile::NamedTempFile::new().unwrap();

        let mut writer =
            BamWriterBuilder::to_path(tmp.path(), &header).write_index(true).build().unwrap();

        let rec1 = test_record(Some(tid(0)), 200, b"r1");
        let rec2 = test_record(Some(tid(0)), 100, b"r2"); // out of order
        writer.write(&rec1).unwrap();
        let err = writer.write(&rec2).unwrap_err();
        assert!(matches!(err, BamWriteError::Index { .. }));
    }

    // r[verify bam_writer.index_record_dispatch]
    #[test]
    fn mapped_without_reference_errors() {
        let header = test_header();
        let tmp = tempfile::NamedTempFile::new().unwrap();

        let mut writer =
            BamWriterBuilder::to_path(tmp.path(), &header).write_index(true).build().unwrap();

        // Mapped (flags & 0x4 == 0) but tid == -1
        let rec = OwnedBamRecord::builder(None, Some(Pos0::new(0).unwrap()), b"bad".to_vec())
            .flags(BamFlags::empty()) // mapped
            .cigar(vec![CigarOp::new(CigarOpType::Match, 3)])
            .seq(vec![IupacBase::A, IupacBase::C, IupacBase::G])
            .qual([30, 31, 32].map(BaseQuality::from_byte).to_vec())
            .build()
            .unwrap();

        let err = writer.write(&rec).unwrap_err();
        assert!(matches!(err, BamWriteError::MappedWithoutReference));
    }

    #[test]
    fn fully_unmapped_not_indexed() {
        let header = test_header();
        let tmp = tempfile::NamedTempFile::new().unwrap();

        let mut writer =
            BamWriterBuilder::to_path(tmp.path(), &header).write_index(true).build().unwrap();

        // Write a mapped record first (index needs at least one)
        let mapped = test_record(Some(tid(0)), 100, b"mapped");
        writer.write(&mapped).unwrap();

        // Fully unmapped: tid=-1, flags=0x4
        let unmapped = OwnedBamRecord::builder(None, None, b"unmapped".to_vec())
            .flags(BamFlags::from(0x4))
            .seq(vec![IupacBase::A])
            .build()
            .unwrap();
        // Should succeed (not pushed to index)
        writer.write(&unmapped).unwrap();

        let (_inner, index) = writer.finish().unwrap();
        assert!(index.is_some());
    }

    // r[verify bam_writer.create_from_stdout]
    #[test]
    fn write_index_on_writer_target_is_soft_noop() {
        let header = test_header();
        let mut output = Vec::new();

        // write_index(true) over an arbitrary writer is accepted for API
        // uniformity but produces no IndexBuilder — there is no place to
        // route a sidecar BAI for a stream sink, and BAI virtual offsets
        // are only meaningful against a seekable file.
        let mut writer =
            BamWriterBuilder::to_writer(&mut output, &header).write_index(true).build().unwrap();

        writer.write(&test_record(Some(tid(0)), 100, b"r1")).unwrap();

        let (_inner, index) = writer.finish().unwrap();
        assert!(index.is_none());
    }

    #[test]
    fn no_index_when_disabled() {
        let header = test_header();
        let mut output = Vec::new();

        let writer = BamWriterBuilder::to_writer(&mut output, &header).build().unwrap();
        let (_inner, index) = writer.finish().unwrap();
        assert!(index.is_none());
    }

    // r[verify bam_writer.test_store_roundtrip]
    #[test]
    fn write_store_record_roundtrips() {
        use super::super::record_store::RecordStore;

        let header = test_header();

        // Build a RecordStore with two records
        let mut store = RecordStore::new();
        let rec1 =
            OwnedBamRecord::builder(Some(tid(0)), Some(Pos0::new(100).unwrap()), b"read1".to_vec())
                .mapq(MappingQuality::from_byte(30))
                .flags(BamFlags::from(0x63))
                .mate_fields(MateFields {
                    tid: Some(tid(1)),
                    pos: Some(Pos0::new(500).unwrap()),
                    template_len: std::num::NonZeroI32::new(250),
                })
                .cigar(vec![CigarOp::new(CigarOpType::Match, 5)])
                .seq(vec![IupacBase::A, IupacBase::C, IupacBase::G, IupacBase::T, IupacBase::A])
                .qual([30, 31, 32, 33, 34].map(BaseQuality::from_byte).to_vec())
                .aux({
                    let mut a = AuxData::new();
                    a.set_string(*b"RG", b"group1").unwrap();
                    a
                })
                .build()
                .unwrap();
        let rec2 =
            OwnedBamRecord::builder(Some(tid(0)), Some(Pos0::new(200).unwrap()), b"read2".to_vec())
                .mapq(MappingQuality::from_byte(60))
                .cigar(vec![
                    CigarOp::new(CigarOpType::SoftClip, 2),
                    CigarOp::new(CigarOpType::Match, 3),
                ])
                .seq(vec![IupacBase::G, IupacBase::T, IupacBase::A, IupacBase::C, IupacBase::G])
                .qual([35, 36, 37, 38, 39].map(BaseQuality::from_byte).to_vec())
                .build()
                .unwrap();

        // Write via OwnedBamRecord to get them into the store
        let mut raw_buf = Vec::new();
        rec1.to_bam_bytes(&mut raw_buf).unwrap();
        store.push_raw(&raw_buf, crate::bam::test_util::header(), &mut ()).unwrap();
        raw_buf.clear();
        rec2.to_bam_bytes(&mut raw_buf).unwrap();
        store.push_raw(&raw_buf, crate::bam::test_util::header(), &mut ()).unwrap();

        // Write via write_store_record
        let mut output = Vec::new();
        {
            let mut writer = BamWriterBuilder::to_writer(&mut output, &header).build().unwrap();
            writer.write_store_record(&store, RecordIdx::ZERO).unwrap();
            writer.write_store_record(&store, RecordIdx::new(1).unwrap()).unwrap();
            writer.finish().unwrap();
        }

        // Read back into a fresh store and compare
        let mut reader = super::super::bgzf::BgzfReader::from_reader(io::Cursor::new(&output));
        let _ = BamHeader::parse(&mut reader).unwrap();

        let mut store2 = RecordStore::new();
        for _ in 0..2 {
            push_one_record_from_bgzf(&mut reader, &mut store2);
        }

        for i in store.indices() {
            let a = store.record(i).unwrap();
            let b = store2.record(i).unwrap();
            assert_eq!(a.pos.as_u32(), b.pos.as_u32(), "pos mismatch for record {i}");
            assert_eq!(a.flags, b.flags, "flags mismatch for record {i}");
            assert_eq!(a.mapq, b.mapq, "mapq mismatch for record {i}");
            assert_eq!(a.tid, b.tid, "tid mismatch for record {i}");
            assert_eq!(a.mate_fields, b.mate_fields, "mate fields mismatch for record {i}");
            assert_eq!(a.seq_len, b.seq_len, "seq_len mismatch for record {i}");
            assert_eq!(a.n_cigar_ops, b.n_cigar_ops, "n_cigar_ops mismatch for record {i}");
            assert_eq!(
                store.record(i).unwrap().qname(),
                store2.record(i).unwrap().qname(),
                "qname mismatch for record {i}"
            );
            assert_eq!(
                store.record(i).unwrap().cigar(),
                store2.record(i).unwrap().cigar(),
                "cigar mismatch for record {i}"
            );
            assert_eq!(
                store.record(i).unwrap().seq(),
                store2.record(i).unwrap().seq(),
                "seq mismatch for record {i}"
            );
            assert_eq!(
                store.record(i).unwrap().qual(),
                store2.record(i).unwrap().qual(),
                "qual mismatch for record {i}"
            );
            assert_eq!(
                store.record(i).unwrap().aux(),
                store2.record(i).unwrap().aux(),
                "aux mismatch for record {i}"
            );
        }
    }

    // r[verify bam_writer.write_store_record]
    #[test]
    fn write_store_record_with_index() {
        use super::super::record_store::RecordStore;

        let header = test_header();

        // Build a store with 3 sorted records (mapped, placed-unmapped, mapped)
        let mut store = RecordStore::new();
        let recs = [
            OwnedBamRecord::builder(Some(tid(0)), Some(Pos0::new(100).unwrap()), b"m1".to_vec())
                .mapq(MappingQuality::from_byte(30))
                .cigar(vec![CigarOp::new(CigarOpType::Match, 3)])
                .seq(vec![IupacBase::A, IupacBase::C, IupacBase::G])
                .qual([30, 31, 32].map(BaseQuality::from_byte).to_vec())
                .build()
                .unwrap(),
            OwnedBamRecord::builder(Some(tid(0)), Some(Pos0::new(200).unwrap()), b"pu1".to_vec())
                .flags(BamFlags::from(0x4)) // unmapped but placed
                .seq(vec![IupacBase::T, IupacBase::A])
                .qual([20, 21].map(BaseQuality::from_byte).to_vec())
                .build()
                .unwrap(),
            OwnedBamRecord::builder(Some(tid(0)), Some(Pos0::new(300).unwrap()), b"m2".to_vec())
                .mapq(MappingQuality::from_byte(60))
                .cigar(vec![CigarOp::new(CigarOpType::Match, 4)])
                .seq(vec![IupacBase::G, IupacBase::T, IupacBase::A, IupacBase::C])
                .qual([33, 34, 35, 36].map(BaseQuality::from_byte).to_vec())
                .build()
                .unwrap(),
        ];
        let mut raw_buf = Vec::new();
        for rec in &recs {
            raw_buf.clear();
            rec.to_bam_bytes(&mut raw_buf).unwrap();
            store.push_raw(&raw_buf, crate::bam::test_util::header(), &mut ()).unwrap();
        }

        let tmp = tempfile::NamedTempFile::new().unwrap();
        let mut writer =
            BamWriterBuilder::to_path(tmp.path(), &header).write_index(true).build().unwrap();
        for i in store.indices() {
            writer.write_store_record(&store, i).unwrap();
        }
        let (_inner, index) = writer.finish().unwrap();
        assert!(index.is_some());

        // Write the BAI and verify magic + n_ref
        let index = index.unwrap();
        let mut bai_buf = Vec::new();
        index.write_bai(&mut bai_buf, header.target_count()).unwrap();
        assert_eq!(&bai_buf[..4], b"BAI\x01");
        let n_ref = i32::from_le_bytes([bai_buf[4], bai_buf[5], bai_buf[6], bai_buf[7]]);
        assert_eq!(n_ref, 2);
    }

    // r[verify bam_writer.insertion_order]
    // r[verify bam_writer.record_spanning_blocks]
    #[test]
    fn records_written_in_insertion_order() {
        let header = test_header();
        let mut output = Vec::new();

        {
            let mut writer = BamWriterBuilder::to_writer(&mut output, &header).build().unwrap();

            for i in 0..5 {
                let name = format!("read{i}");
                let rec = test_record(Some(tid(0)), i * 100, name.as_bytes());
                writer.write(&rec).unwrap();
            }
            writer.finish().unwrap();
        }

        // Read back and verify order
        let mut reader = super::super::bgzf::BgzfReader::from_reader(io::Cursor::new(&output));
        let _ = BamHeader::parse(&mut reader).unwrap();

        let mut store = RecordStore::new();
        for i in 0..5 {
            let idx = push_one_record_from_bgzf(&mut reader, &mut store);
            let expected = format!("read{i}");
            assert_eq!(store.record(idx).unwrap().qname(), expected.as_bytes());
        }
    }
}
