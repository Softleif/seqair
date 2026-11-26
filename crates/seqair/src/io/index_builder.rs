//! Single-pass index builder for TBI/CSI. Mirrors htslib's `hts_idx_push`
//! algorithm: accumulates bin/chunk/linear index data during writing.
//!
//! The BAM, VCF and BCF writers drive one for you (`write_index(true)`); by
//! hand, each record is pushed with the virtual offset just past it:
//!
//! ```
//! use seqair::io::{IndexBuilder, VirtualOffset};
//!
//! // One reference; the header ends 120 bytes into the first BGZF block.
//! let mut index = IndexBuilder::bai(1, VirtualOffset::new(0, 120));
//! index.push(0, 1_000, 1_150, VirtualOffset::new(0, 400))?; // [1000, 1150) on tid 0
//! index.push(0, 1_020, 1_170, VirtualOffset::new(0, 680))?;
//! index.finish(VirtualOffset::new(0, 680))?;
//!
//! let mut bai = Vec::new();
//! index.write_bai(&mut bai, 1)?;
//! assert_eq!(&bai[..4], b"BAI\x01");
//!
//! // Records out of coordinate order are an error, not a broken index.
//! let mut index = IndexBuilder::bai(1, VirtualOffset::new(0, 120));
//! index.push(0, 500, 600, VirtualOffset::new(0, 200))?;
//! assert!(index.push(0, 100, 200, VirtualOffset::new(0, 300)).is_err());
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

use crate::io::VirtualOffset;
use seqair_types::SmolStr;
use std::collections::BTreeMap;

/// A chunk: contiguous range of virtual offsets in the compressed file.
#[derive(Debug, Clone, Copy)]
pub struct IndexChunk {
    pub begin: VirtualOffset,
    pub end: VirtualOffset,
}

#[non_exhaustive]
#[derive(Debug, thiserror::Error)]
pub enum IndexError {
    /// A record sorts before the previous one by `(tid, pos)`: records must
    /// be pushed in coordinate order. `tid` and `pos` are the offending
    /// record's.
    #[error("input not sorted: tid={tid}, pos={pos}")]
    UnsortedInput { tid: u32, pos: u64 },

    #[error("I/O error writing index")]
    Io(#[from] std::io::Error),

    #[error("BGZF error writing index")]
    Bgzf(#[from] crate::io::BgzfError),

    #[error("finish() must be called before writing the index")]
    NotFinished,

    #[error("index field `{field}` count {value} exceeds i32 limit")]
    CountOverflow { field: &'static str, value: usize },

    // r[impl index_builder.no_coor]
    /// A placed record came after an unplaced one: unplaced records (no
    /// reference) must all come at the end, as in a coordinate-sorted file.
    #[error("record on tid={tid} follows a record with no reference")]
    PlacedAfterUnplaced { tid: u32 },

    // r[impl index_builder.range_check]
    /// A record reaches past the last position the index's bins address:
    /// `max` is `2^(min_shift + 3·depth)`, 2^29 for TBI and BAI.
    #[error(
        "record on tid={tid} spans {beg}..{end}, past the {max} this index addresses; a CSI sized for the contig holds it"
    )]
    BeyondIndexRange { tid: u32, beg: u64, end: u64, max: u64 },
}

/// Per-reference accumulated index data.
#[derive(Debug, Clone)]
struct RefIndexBuilder {
    bins: BTreeMap<u32, Vec<IndexChunk>>,
    linear_index: Vec<VirtualOffset>,
    // Pseudo-bin metadata
    off_beg: VirtualOffset,
    n_mapped: u64,
    n_unmapped: u64,
}

impl RefIndexBuilder {
    fn new() -> Self {
        Self {
            bins: BTreeMap::new(),
            linear_index: Vec::new(),
            off_beg: VirtualOffset(u64::MAX),
            n_mapped: 0,
            n_unmapped: 0,
        }
    }
}

const UNSET: u64 = u64::MAX;

// r[impl index_builder.single_pass]
// r[impl index_builder.sort_validation]
// r[impl index_builder.offset_convention]
/// Incrementally builds a TBI or CSI index during writing.
///
/// Follows htslib's single-pass `hts_idx_push` algorithm. The offset
/// passed to `push()` is the virtual offset AFTER writing the record;
/// the previous call's offset is used as the start of the current record.
pub struct IndexBuilder {
    min_shift: u32,
    depth: u32,

    refs: Vec<RefIndexBuilder>,

    // State machine (mirrors htslib's hts_idx_t.z)
    last_off: VirtualOffset,
    save_off: VirtualOffset,
    last_bin: u32,
    save_bin: u32,
    /// `None` until the first record.
    last_tid: Option<u32>,
    save_tid: Option<u32>,
    last_coor: u64,
    /// Records with no reference, after every placed one (htslib's `n_no_coor`).
    n_no_coor: u64,
    finished: bool,
}

impl IndexBuilder {
    /// Create a new index builder.
    ///
    /// - `n_refs`: number of reference sequences
    /// - `min_shift`: minimum bin shift (14 for BAI/TBI)
    /// - `depth`: binning depth (5 for BAI/TBI)
    /// - `header_end_offset`: virtual offset after writing the file header
    pub fn new(
        n_refs: usize,
        min_shift: u32,
        depth: u32,
        header_end_offset: VirtualOffset,
    ) -> Self {
        let refs = (0..n_refs).map(|_| RefIndexBuilder::new()).collect();
        Self {
            min_shift,
            depth,
            refs,
            last_off: header_end_offset,
            save_off: header_end_offset,
            last_bin: u32::MAX,
            save_bin: u32::MAX,
            last_tid: None,
            save_tid: None,
            last_coor: 0,
            n_no_coor: 0,
            finished: false,
        }
    }

    /// Create a TBI-compatible builder (`min_shift=14`, depth=5).
    pub fn tbi(n_refs: usize, header_end_offset: VirtualOffset) -> Self {
        Self::new(n_refs, 14, 5, header_end_offset)
    }

    // r[impl index_builder.csi_depth]
    /// Create a CSI builder deep enough to address `max_ref_len`.
    ///
    /// `max_ref_len` is the length of the longest reference in the header.
    /// Pass `None` when no contig declares one; that takes htslib's fallback
    /// of assuming `i32::MAX`, which is what it does for a header whose contig
    /// lines carry no length.
    pub fn csi(
        n_refs: usize,
        min_shift: u32,
        max_ref_len: Option<u64>,
        header_end_offset: VirtualOffset,
    ) -> Self {
        Self::new(n_refs, min_shift, Self::csi_depth_for(min_shift, max_ref_len), header_end_offset)
    }

    // r[impl index_builder.csi_depth]
    /// The binning depth that covers `max_ref_len` at this `min_shift`.
    ///
    /// Depth `d` addresses positions below `2^(min_shift + 3d)`, so this is
    /// htslib's `hts_adjust_csi_settings` loop: raise `d` until the bound
    /// clears the longest reference, with htslib's same 256-base margin and
    /// its same ceiling of 9 (past which bin numbers would overflow).
    ///
    /// It differs from htslib in one way, deliberately. htslib starts its
    /// search at 0, so a small genome gets a shallower index than BAI's; this
    /// starts at [`Self::BAI_DEPTH`], so an index that fits inside the BAI
    /// scheme is laid out the way BAI would lay it out. Any depth that covers
    /// the references is correct — CSI stores the depth it used and every
    /// reader takes it from the file — so this costs nothing but keeps the
    /// common case identical to what seqair wrote before.
    #[must_use]
    pub fn csi_depth_for(min_shift: u32, max_ref_len: Option<u64>) -> u32 {
        /// Past this, bin ids overflow. htslib's `max_n_lvls`.
        const MAX_DEPTH: u32 = 9;
        /// htslib's fallback for a header that declares no contig length.
        const ASSUMED_LEN: u64 = (1 << 31) - 1;

        // htslib's `max_len_in + 256`: a record may start at the last base and
        // extend past the declared length, and the index still has to hold it.
        let need = max_ref_len.unwrap_or(ASSUMED_LEN).saturating_add(256);
        let mut depth = Self::BAI_DEPTH;
        while depth < MAX_DEPTH && maxpos(min_shift, depth) < need {
            depth = depth.saturating_add(1);
        }
        depth
    }

    /// The depth BAI and TBI are fixed at, and the floor for CSI.
    pub const BAI_DEPTH: u32 = 5;

    // r[impl index_builder.bai_constructor]
    /// Create a BAI-compatible builder (`min_shift=14`, depth=5).
    pub fn bai(n_refs: usize, header_end_offset: VirtualOffset) -> Self {
        Self::new(n_refs, 14, 5, header_end_offset)
    }

    // r[impl index_builder.sort_validation]
    // r[impl index_builder.range_check]
    /// Whether [`push`](Self::push) takes a record at `tid:beg-end`: a
    /// writer asks before it writes the record, so one the index refuses
    /// is not written either.
    pub(crate) fn check(&self, tid: u32, beg: u64, end: u64) -> Result<(), IndexError> {
        if self.n_no_coor > 0 {
            return Err(IndexError::PlacedAfterUnplaced { tid });
        }
        let max = maxpos(self.min_shift, self.depth);
        if beg > max || end > max {
            return Err(IndexError::BeyondIndexRange { tid, beg, end, max });
        }
        if let Some(last_tid) = self.last_tid
            && (tid < last_tid || (tid == last_tid && beg < self.last_coor))
        {
            return Err(IndexError::UnsortedInput { tid, pos: beg });
        }
        Ok(())
    }

    // r[impl index_builder.single_pass]
    // r[impl index_builder.sort_validation]
    // r[impl index_builder.binning]
    // r[impl index_builder.chunk_flush]
    // r[impl index_builder.linear_index]
    /// Register a record that was just written.
    ///
    /// - `tid`: reference sequence index (0-based)
    /// - `beg`: 0-based start position
    /// - `end`: 0-based exclusive end position
    /// - `offset`: virtual offset AFTER writing the record
    pub fn push(
        &mut self,
        tid: u32,
        beg: u64,
        end: u64,
        offset: VirtualOffset,
    ) -> Result<(), IndexError> {
        self.check(tid, beg, end)?;
        self.push_checked(tid, beg, end, offset);
        Ok(())
    }

    /// [`push`](Self::push) of a record [`check`](Self::check) took.
    pub(crate) fn push_checked(&mut self, tid: u32, beg: u64, end: u64, offset: VirtualOffset) {
        let bin = reg2bin(beg, end, self.min_shift, self.depth);

        if self.last_tid != Some(tid) {
            // New reference sequence
            if self.save_bin != u32::MAX {
                self.flush_chunk();
            }
            self.flush_pseudo_bin();
            // Initialize for new tid
            if let Some(r) = self.refs.get_mut(tid as usize) {
                r.off_beg = self.last_off;
            }
            self.save_off = self.last_off;
            self.save_bin = bin;
            self.save_tid = Some(tid);
        } else if bin != self.last_bin {
            // Same tid, different bin
            self.flush_chunk();
            self.save_off = self.last_off;
            self.save_bin = bin;
        }

        // Update linear index
        if let Some(r) = self.refs.get_mut(tid as usize) {
            #[expect(
                clippy::cast_possible_truncation,
                reason = "window index is beg/end >> min_shift (≥14); genomic coords fit well within usize on all supported targets"
            )]
            let beg_window = (beg >> self.min_shift) as usize;
            #[expect(
                clippy::cast_possible_truncation,
                reason = "window index is beg/end >> min_shift (≥14); genomic coords fit well within usize on all supported targets"
            )]
            let end_window = (end.saturating_sub(1) >> self.min_shift) as usize;
            if r.linear_index.len() <= end_window {
                r.linear_index.resize(end_window.saturating_add(1), VirtualOffset(UNSET));
            }
            for slot in r.linear_index.get_mut(beg_window..=end_window).unwrap_or(&mut []) {
                if slot.0 == UNSET {
                    *slot = self.last_off;
                }
            }
            r.n_mapped = r.n_mapped.saturating_add(1);
            if r.off_beg.0 == u64::MAX {
                r.off_beg = self.last_off;
            }
        }

        self.last_bin = bin;
        self.last_tid = Some(tid);
        self.last_coor = beg;
        self.last_off = offset;
    }

    /// Register a placed-unmapped record (flag 0x4 set, `ref_id` >= 0).
    /// Same as `push()` but increments `n_unmapped` instead of `n_mapped` in the
    /// pseudo-bin, matching htslib's `hts_idx_push` behavior for unmapped reads.
    pub fn push_unmapped(
        &mut self,
        tid: u32,
        beg: u64,
        end: u64,
        offset: VirtualOffset,
    ) -> Result<(), IndexError> {
        self.push(tid, beg, end, offset)?;
        // push() incremented n_mapped; correct it: undo mapped, add unmapped
        if let Some(r) = self.refs.get_mut(tid as usize) {
            r.n_mapped = r.n_mapped.saturating_sub(1);
            r.n_unmapped = r.n_unmapped.saturating_add(1);
        }
        Ok(())
    }

    // r[impl index_builder.amend_last]
    /// Rename the position after the last record: a writer that has just
    /// started a new block passes the block's start, `(block, 0)`, for what it
    /// pushed as the end of the previous one, `(block - 1, len)`. Both name the
    /// same byte; htslib's writer (`hts_idx_amend_last`) and reader name it the
    /// new block's way, so this keeps the index byte-identical to theirs.
    pub fn amend_last(&mut self, offset: VirtualOffset) {
        self.last_off = offset;
    }

    // r[impl index_builder.no_coor]
    /// Register a record with no reference (an unplaced, unmapped record),
    /// written just before `offset`. Such records come after every placed
    /// one; the first closes the last reference's chunk and pseudo-bin, as
    /// htslib's `hts_idx_push` does on its change of reference to `-1`, so
    /// neither stretches over them. They are counted for BAI's `n_no_coor`.
    pub fn push_no_coor(&mut self, offset: VirtualOffset) {
        if self.n_no_coor == 0 {
            if self.save_bin != u32::MAX {
                self.flush_chunk();
            }
            self.flush_pseudo_bin();
            self.save_bin = u32::MAX;
        }
        self.n_no_coor = self.n_no_coor.saturating_add(1);
        self.last_off = offset;
    }

    fn flush_chunk(&mut self) {
        let Some(save_tid) = self.save_tid else { return };
        if self.save_bin == u32::MAX {
            return;
        }
        let chunk = IndexChunk { begin: self.save_off, end: self.last_off };
        if let Some(r) = self.refs.get_mut(save_tid as usize) {
            r.bins.entry(self.save_bin).or_default().push(chunk);
        }
    }

    // r[impl index_builder.pseudo_bin]
    fn flush_pseudo_bin(&mut self) {
        let Some(last_tid) = self.last_tid else { return };
        let pseudo_bin_id = pseudo_bin(self.depth);
        if let Some(r) = self.refs.get_mut(last_tid as usize) {
            let chunks = vec![
                // Chunk 0: virtual offset range, to the end of the last record
                IndexChunk { begin: r.off_beg, end: self.last_off },
                // Chunk 1: mapped/unmapped counts packed as virtual offsets
                IndexChunk { begin: VirtualOffset(r.n_mapped), end: VirtualOffset(r.n_unmapped) },
            ];
            r.bins.insert(pseudo_bin_id, chunks);
        }
    }

    // r[impl index_builder.linear_backfill]
    /// Finalize the index after all records have been written.
    pub fn finish(&mut self, final_offset: VirtualOffset) -> Result<(), IndexError> {
        // After records with no reference, the last reference was closed
        // when the first of them came (`push_no_coor`).
        if self.n_no_coor == 0 {
            self.last_off = final_offset;
            if self.save_bin != u32::MAX {
                self.flush_chunk();
            }
            self.flush_pseudo_bin();
        }

        // Backfill linear index gaps (right-to-left propagation)
        for r in &mut self.refs {
            backfill_linear_index(&mut r.linear_index);
        }
        self.finished = true;
        Ok(())
    }

    // r[impl bgzf.writer.parallel.index_offsets]
    /// Rewrite every virtual offset the builder holds through `f`.
    ///
    /// A parallel BGZF writer builds the index from block *numbers* and
    /// translates them to file offsets here, once every block is written. The
    /// pseudo-bin's second chunk holds mapped/unmapped counts, not offsets, and
    /// unset sentinels stay unset.
    ///
    /// Until then the builder may compare offsets for order and block identity
    /// only: anything that depends on the distance between two offsets (such as
    /// htslib's merging of nearby chunks) has to run after this, or parallel and
    /// serial indexes differ.
    pub(crate) fn map_offsets(&mut self, mut f: impl FnMut(VirtualOffset) -> VirtualOffset) {
        let mut map = |v: &mut VirtualOffset| {
            if v.0 != UNSET {
                *v = f(*v);
            }
        };
        let pseudo = pseudo_bin(self.depth);
        for r in &mut self.refs {
            for (&bin, chunks) in &mut r.bins {
                let n_offsets = if bin == pseudo { 1 } else { chunks.len() };
                for chunk in chunks.iter_mut().take(n_offsets) {
                    map(&mut chunk.begin);
                    map(&mut chunk.end);
                }
            }
            r.linear_index.iter_mut().for_each(&mut map);
            map(&mut r.off_beg);
        }
        map(&mut self.last_off);
        map(&mut self.save_off);
    }

    // r[impl index_builder.tbi_format]
    /// Write TBI format to a writer. The output is BGZF-compressed.
    /// Only references with actual records are included (matching bcftools behavior).
    pub fn write_tbi<W: std::io::Write>(
        &self,
        writer: W,
        contig_names: &[SmolStr],
    ) -> Result<(), IndexError> {
        use crate::io::BgzfWriter;

        // r[impl index_builder.tbi_empty_refs]
        // Collect only references that have data (non-empty bins)
        let active_refs: Vec<(usize, &RefIndexBuilder)> =
            self.refs.iter().enumerate().filter(|(_, r)| !r.bins.is_empty()).collect();

        let mut bgzf = BgzfWriter::new(writer);
        let mut buf = Vec::new();

        // Magic
        buf.extend_from_slice(b"TBI\x01");
        // n_ref — only count references with data
        write_i32(&mut buf, count_i32(active_refs.len(), "n_ref")?);
        // format = 2 (VCF)
        write_i32(&mut buf, 2);
        // col_seq = 1, col_beg = 2, col_end = 0
        write_i32(&mut buf, 1);
        write_i32(&mut buf, 2);
        write_i32(&mut buf, 0);
        // meta = '#' = 35
        write_i32(&mut buf, 35);
        // skip = 0
        write_i32(&mut buf, 0);

        // Concatenated null-terminated sequence names — only for active refs
        let mut names_buf = Vec::new();
        for &(idx, _) in &active_refs {
            if let Some(name) = contig_names.get(idx) {
                names_buf.extend_from_slice(name.as_bytes());
                names_buf.push(0);
            }
        }
        write_i32(&mut buf, count_i32(names_buf.len(), "l_nm")?);
        buf.extend_from_slice(&names_buf);

        // Per-reference bin/chunk/linear data — only for active refs
        for &(_, r) in &active_refs {
            write_ref_index(&mut buf, r, self.depth)?;
        }
        // r[impl index_builder.no_coor_trailer]
        buf.extend_from_slice(&self.n_no_coor.to_le_bytes());

        bgzf.write_all(&buf)?;
        bgzf.finish()?;
        Ok(())
    }

    // r[impl index_builder.bai_format]
    // r[impl index_builder.bai_all_refs]
    // r[impl index_builder.bai_write]
    /// Write BAI format to a writer. The output is uncompressed (not BGZF-wrapped).
    ///
    /// `n_refs` is the total number of reference sequences in the BAM header — BAI
    /// includes an entry for every reference, even those with no records (`n_bin=0`, `n_intv=0`).
    pub fn write_bai<W: std::io::Write>(
        &self,
        mut writer: W,
        n_refs: usize,
    ) -> Result<(), IndexError> {
        if !self.finished {
            return Err(IndexError::NotFinished);
        }
        let mut buf = Vec::new();

        // Magic
        buf.extend_from_slice(b"BAI\x01");
        // n_ref — always the full header count (BAI uses positional lookup by tid)
        write_i32(&mut buf, count_i32(n_refs, "n_ref")?);

        // Per-reference data: include all refs, even empty ones
        for tid in 0..n_refs {
            match self.refs.get(tid) {
                Some(r) if !r.bins.is_empty() => write_ref_index(&mut buf, r, self.depth)?,
                _ => {
                    // Empty ref: n_bin=0, n_intv=0
                    write_i32(&mut buf, 0); // n_bin
                    write_i32(&mut buf, 0); // n_intv
                }
            }
        }
        // r[impl index_builder.no_coor]
        // Optional in the format, but htslib always writes it.
        buf.extend_from_slice(&self.n_no_coor.to_le_bytes());

        writer.write_all(&buf).map_err(IndexError::Io)?;
        Ok(())
    }

    // r[impl csi.write]
    // r[impl csi.write_format]
    // r[impl csi.write_loffset]
    /// Write CSI format to a writer, BGZF-compressed.
    ///
    /// `n_refs` is the total number of reference sequences in the BAM header —
    /// CSI includes an entry for every reference, even those with no records.
    ///
    /// The output is BGZF-compressed to match htslib's behavior. Some
    /// downstream tools strictly validate the gzip header and reject
    /// uncompressed CSI files; the compressed form is the interoperable
    /// default. The CSI reader transparently handles both forms.
    pub fn write_csi<W: std::io::Write>(
        &self,
        writer: W,
        n_refs: usize,
        aux: &[u8],
    ) -> Result<(), IndexError> {
        if !self.finished {
            return Err(IndexError::NotFinished);
        }
        use crate::io::BgzfWriter;

        let mut buf = Vec::new();

        // r[impl csi.write_format]
        buf.extend_from_slice(b"CSI\x01");
        write_i32(&mut buf, count_i32(self.min_shift as usize, "min_shift")?);
        write_i32(&mut buf, count_i32(self.depth as usize, "depth")?);
        write_i32(&mut buf, count_i32(aux.len(), "l_aux")?);
        buf.extend_from_slice(aux);
        write_i32(&mut buf, count_i32(n_refs, "n_ref")?);

        for tid in 0..n_refs {
            match self.refs.get(tid) {
                Some(r) if !r.bins.is_empty() => write_csi_ref_index(&mut buf, r, self.depth)?,
                _ => {
                    write_i32(&mut buf, 0); // n_bin
                }
            }
        }
        // r[impl index_builder.no_coor_trailer]
        // r[impl csi.write_format]
        buf.extend_from_slice(&self.n_no_coor.to_le_bytes());

        let mut bgzf = BgzfWriter::new(writer);
        bgzf.write_all(&buf)?;
        bgzf.finish()?;
        Ok(())
    }

    // r[impl csi.write_tabix_aux]
    /// Write CSI format with tabix metadata in the aux block (for VCF/BED/GFF).
    /// BGZF-compressed output.
    pub fn write_csi_tabix<W: std::io::Write>(
        &self,
        writer: W,
        contig_names: &[SmolStr],
    ) -> Result<(), IndexError> {
        if !self.finished {
            return Err(IndexError::NotFinished);
        }
        use crate::io::BgzfWriter;

        // Build tabix aux block
        let mut aux = Vec::new();
        // format = 2 (VCF)
        write_i32(&mut aux, 2);
        // col_seq = 1, col_beg = 2, col_end = 0
        write_i32(&mut aux, 1);
        write_i32(&mut aux, 2);
        write_i32(&mut aux, 0);
        // meta = '#' = 35
        write_i32(&mut aux, 35);
        // skip = 0
        write_i32(&mut aux, 0);

        // Collect only active references
        let active_refs: Vec<(usize, &RefIndexBuilder)> =
            self.refs.iter().enumerate().filter(|(_, r)| !r.bins.is_empty()).collect();

        let mut names_buf = Vec::new();
        for &(idx, _) in &active_refs {
            if let Some(name) = contig_names.get(idx) {
                names_buf.extend_from_slice(name.as_bytes());
                names_buf.push(0);
            }
        }
        write_i32(&mut aux, count_i32(names_buf.len(), "l_nm")?);
        aux.extend_from_slice(&names_buf);

        // Write into BGZF
        let mut bgzf = BgzfWriter::new(writer);
        let mut buf = Vec::new();

        buf.extend_from_slice(b"CSI\x01");
        write_i32(&mut buf, count_i32(self.min_shift as usize, "min_shift")?);
        write_i32(&mut buf, count_i32(self.depth as usize, "depth")?);
        write_i32(&mut buf, count_i32(aux.len(), "l_aux")?);
        buf.extend_from_slice(&aux);
        write_i32(&mut buf, count_i32(active_refs.len(), "n_ref")?);

        for &(_, r) in &active_refs {
            write_csi_ref_index(&mut buf, r, self.depth)?;
        }
        // r[impl index_builder.no_coor_trailer]
        buf.extend_from_slice(&self.n_no_coor.to_le_bytes());

        bgzf.write_all(&buf)?;
        bgzf.finish()?;
        Ok(())
    }

    /// Number of references in the index.
    pub fn n_refs(&self) -> usize {
        self.refs.len()
    }
}

/// Safe i32 cast for index field counts. These are structurally bounded
/// (max ~37451 bins for depth=5, linear index ≤ `genome_size` / 16KiB), but
/// we validate at the serialization boundary to catch corruption.
fn count_i32(n: usize, field: &'static str) -> Result<i32, IndexError> {
    i32::try_from(n).map_err(|_| IndexError::CountOverflow { field, value: n })
}

/// htslib's `hts_bin_bot`: the linear-index window that a bin's leftmost leaf
/// covers. Walking `(b - 1) >> 3` to the root gives the bin's level; the offset
/// within that level, shifted down to the leaf level, is the window.
fn bin_bot(bin: u32, depth: u32) -> u64 {
    let mut level = 0u32;
    let mut b = bin;
    while b != 0 {
        level = level.saturating_add(1);
        b = b.saturating_sub(1) >> 3;
    }
    let first = (1u64 << level.saturating_mul(3)).saturating_sub(1) / 7;
    let shift = depth.saturating_sub(level).saturating_mul(3);
    u64::from(bin).saturating_sub(first).checked_shl(shift).unwrap_or(u64::MAX)
}

// r[impl csi.write_loffset]
// r[impl csi.loffset_from_linear_index]
/// Write one reference's bin data in CSI format (with per-bin loffset, no linear index).
fn write_csi_ref_index(
    buf: &mut Vec<u8>,
    r: &RefIndexBuilder,
    depth: u32,
) -> Result<(), IndexError> {
    let pseudo = pseudo_bin(depth);
    let bins = compress_bins(&r.bins, depth);
    write_i32(buf, count_i32(bins.len(), "n_bin")?);

    for (&bin_id, chunks) in &bins {
        write_u32(buf, bin_id);
        // `loffset` is not this bin's own first chunk. It is the offset of the
        // first record at or after the start of the bin's *leftmost leaf
        // window*, which is what the linear index holds — and it can be far
        // smaller, because a record in another bin may begin earlier inside
        // that window. A reader takes `min_off` from here and discards every
        // chunk ending before it, so a `loffset` that is too large silently
        // drops records from a query. See `r[csi.loffset_from_linear_index]`.
        let loffset = if bin_id >= pseudo {
            0
        } else {
            usize::try_from(bin_bot(bin_id, depth))
                .ok()
                .and_then(|window| r.linear_index.get(window))
                .map_or(0, |offset| offset.0)
        };
        write_u64(buf, loffset);
        write_i32(buf, count_i32(chunks.len(), "n_chunk")?);
        for chunk in chunks {
            write_u64(buf, chunk.begin.0);
            write_u64(buf, chunk.end.0);
        }
    }
    Ok(())
}

/// Write one reference's bin data in BAI format (no per-bin loffset, with linear index).
// r[impl index_builder.compress_bins]
fn write_ref_index(buf: &mut Vec<u8>, r: &RefIndexBuilder, depth: u32) -> Result<(), IndexError> {
    let bins = compress_bins(&r.bins, depth);
    write_i32(buf, count_i32(bins.len(), "n_bin")?);

    for (&bin_id, chunks) in &bins {
        write_u32(buf, bin_id);
        write_i32(buf, count_i32(chunks.len(), "n_chunk")?);
        for chunk in chunks {
            write_u64(buf, chunk.begin.0);
            write_u64(buf, chunk.end.0);
        }
    }

    write_i32(buf, count_i32(r.linear_index.len(), "n_intv")?);
    for &offset in &r.linear_index {
        let val = if offset.0 == UNSET { 0 } else { offset.0 };
        write_u64(buf, val);
    }
    Ok(())
}

// r[impl index_builder.binning]
/// Compute the bin for a genomic interval.
/// The first position a `(min_shift, depth)` binning scheme cannot address:
/// `2^(min_shift + 3 * depth)`, htslib's `hts_bin_maxpos`.
///
/// Saturates at `u64::MAX` rather than wrapping, so an absurd depth reports
/// "covers everything" instead of silently reporting zero.
fn maxpos(min_shift: u32, depth: u32) -> u64 {
    let shift = min_shift.saturating_add(depth.saturating_mul(3));
    1u64.checked_shl(shift).unwrap_or(u64::MAX)
}

/// Matches htslib's `hts_reg2bin(beg, end, min_shift, n_lvls)`.
#[expect(
    clippy::cast_possible_truncation,
    reason = "bin values are bounded by the TBI/CSI spec (e.g. depth=5 → max bin 37449), fits in u32"
)]
pub fn reg2bin(beg: u64, end: u64, min_shift: u32, depth: u32) -> u32 {
    let end = end.saturating_sub(1);
    let mut s = min_shift;
    // Leaf-level offset: ((1 << depth*3) - 1) / 7
    let mut t = ((1u64 << depth.saturating_mul(3)).saturating_sub(1)).checked_div(7).unwrap_or(0);

    let mut l = depth;
    while l > 0 {
        if beg >> s == end >> s {
            return t.saturating_add(beg >> s) as u32;
        }
        // htslib: decrement l first, then update s and t with new l
        l = l.saturating_sub(1);
        s = s.saturating_add(3);
        t = t.saturating_sub(1u64 << l.saturating_mul(3));
    }
    0
}

/// Pseudo-bin ID for the given depth (one past the max valid bin).
/// For depth=5: 37450.
#[expect(
    clippy::cast_possible_truncation,
    reason = "pseudo-bin is one past the max valid bin, bounded by depth (e.g. depth=5 → 37450), fits in u32"
)]
fn pseudo_bin(depth: u32) -> u32 {
    // max_bin_id = ((1 << (depth+1)*3) - 1) / 7
    let bits = depth.saturating_add(1).saturating_mul(3);
    let max_id = ((1u64 << bits).saturating_sub(1)).checked_div(7).unwrap_or(0);
    max_id.saturating_add(1) as u32
}

// r[impl index_builder.linear_backfill]
fn backfill_linear_index(linear: &mut [VirtualOffset]) {
    if linear.is_empty() {
        return;
    }
    // Right-to-left: each unset slot gets the next valid value
    let mut last_valid = VirtualOffset(0);
    for slot in linear.iter_mut().rev() {
        if slot.0 == UNSET {
            *slot = last_valid;
        } else {
            last_valid = *slot;
        }
    }
}

// r[impl index_builder.compress_bins]
/// htslib's `compress_binning` (`hts_idx_finish`): from the deepest level up,
/// a bin whose chunks lie within one 64 KiB stretch of compressed file
/// (`HTS_MIN_MARKER_DIST`) moves them into its parent bin, if that exists;
/// then each bin's chunks that touch or overlap at block granularity are
/// merged. The pseudo-bin is left alone. Order of bins within a level does not
/// change the result: a child small enough to move moves the moment its parent
/// is seen to exist, and no bin is ever created.
fn compress_bins(
    bins: &BTreeMap<u32, Vec<IndexChunk>>,
    depth: u32,
) -> BTreeMap<u32, Vec<IndexChunk>> {
    const MIN_MARKER_DIST: u64 = 0x10000;
    let block = |v: VirtualOffset| v.0 >> 16;
    // Bins below this are real; the pseudo-bin and anything past it are not.
    let n_bins = first_bin_of_level(depth.saturating_add(1));
    let mut bins = bins.clone();
    for level in (1..=depth).rev() {
        let first = first_bin_of_level(level);
        let keys: Vec<u32> =
            bins.keys().copied().filter(|&k| (first..n_bins).contains(&u64::from(k))).collect();
        for key in keys {
            let Some(chunks) = bins.get_mut(&key) else { continue };
            if level < depth {
                chunks.sort_by_key(|c| c.begin);
            }
            let (Some(head), Some(tail)) = (chunks.first(), chunks.last()) else { continue };
            let parent = key.saturating_sub(1) >> 3;
            if block(tail.end).saturating_sub(block(head.begin)) < MIN_MARKER_DIST
                && bins.contains_key(&parent)
                && let Some(moved) = bins.remove(&key)
                && let Some(into) = bins.get_mut(&parent)
            {
                into.extend(moved);
            }
        }
    }
    if let Some(chunks) = bins.get_mut(&0) {
        chunks.sort_by_key(|c| c.begin);
    }
    for (_, chunks) in bins.iter_mut().filter(|(k, _)| u64::from(**k) < n_bins) {
        let mut merged: Vec<IndexChunk> = Vec::with_capacity(chunks.len());
        for chunk in chunks.drain(..) {
            match merged.last_mut() {
                Some(last) if block(last.end) >= block(chunk.begin) => {
                    last.end = last.end.max(chunk.end);
                }
                _ => merged.push(chunk),
            }
        }
        *chunks = merged;
    }
    bins
}

/// The first bin of `level` (0 = the whole reference): `(8^level - 1) / 7`.
fn first_bin_of_level(level: u32) -> u64 {
    (1u64 << level.saturating_mul(3)).saturating_sub(1) / 7
}

fn write_i32(buf: &mut Vec<u8>, val: i32) {
    buf.extend_from_slice(&val.to_le_bytes());
}

fn write_u32(buf: &mut Vec<u8>, val: u32) {
    buf.extend_from_slice(&val.to_le_bytes());
}

fn write_u64(buf: &mut Vec<u8>, val: u64) {
    buf.extend_from_slice(&val.to_le_bytes());
}

#[cfg(test)]
mod tests {
    use super::*;

    // r[verify index_builder.binning]
    #[test]
    fn reg2bin_leaf_level() {
        // Position 0..16384 should be in bin 4681 (first leaf)
        assert_eq!(reg2bin(0, 16384, 14, 5), 4681);
        // Position 16384..32768 should be in bin 4682
        assert_eq!(reg2bin(16384, 32768, 14, 5), 4682);
    }

    // r[verify index_builder.binning]
    #[test]
    fn reg2bin_spanning_bins() {
        // Interval spanning two leaf bins → goes to parent
        assert_eq!(reg2bin(0, 32768, 14, 5), 585);
    }

    // r[verify index_builder.binning]
    #[test]
    fn reg2bin_root() {
        // Very large interval → root bin 0
        assert_eq!(reg2bin(0, 512_000_000, 14, 5), 0);
    }

    #[test]
    fn pseudo_bin_id() {
        assert_eq!(pseudo_bin(5), 37450);
    }

    // r[verify index_builder.linear_backfill]
    #[test]
    fn backfill_linear() {
        let mut linear = vec![
            VirtualOffset(100),
            VirtualOffset(UNSET),
            VirtualOffset(UNSET),
            VirtualOffset(300),
            VirtualOffset(UNSET),
        ];
        backfill_linear_index(&mut linear);
        assert_eq!(linear[0].0, 100);
        assert_eq!(linear[1].0, 300); // backfilled from slot 3
        assert_eq!(linear[2].0, 300);
        assert_eq!(linear[3].0, 300);
        assert_eq!(linear[4].0, 0); // no valid slot to the right → 0
    }

    // r[verify index_builder.sort_validation]
    #[test]
    fn rejects_unsorted_tid() {
        let mut builder = IndexBuilder::tbi(2, VirtualOffset(0));
        builder.push(1, 100, 200, VirtualOffset(100)).unwrap();
        let result = builder.push(0, 50, 100, VirtualOffset(200));
        assert!(result.is_err());
    }

    // r[verify index_builder.sort_validation]
    #[test]
    fn rejects_unsorted_pos() {
        let mut builder = IndexBuilder::tbi(1, VirtualOffset(0));
        builder.push(0, 200, 300, VirtualOffset(100)).unwrap();
        let result = builder.push(0, 100, 200, VirtualOffset(200));
        assert!(result.is_err());
    }

    // r[verify index_builder.single_pass]
    // r[verify index_builder.chunk_flush]
    #[test]
    fn basic_index_building() {
        let mut builder = IndexBuilder::tbi(1, VirtualOffset(0));
        // Push a few records in the same bin
        builder.push(0, 100, 200, VirtualOffset(1000)).unwrap();
        builder.push(0, 150, 250, VirtualOffset(2000)).unwrap();
        // Push record in a different bin
        builder.push(0, 20000, 20100, VirtualOffset(3000)).unwrap();
        builder.finish(VirtualOffset(4000)).unwrap();

        // Should have bins + pseudo-bin for ref 0
        let r = &builder.refs[0];
        assert!(!r.bins.is_empty());
        // Pseudo-bin should exist
        assert!(r.bins.contains_key(&37450));
    }

    // r[verify index_builder.tbi_format]
    #[test]
    fn write_tbi_produces_valid_bgzf() {
        let mut builder = IndexBuilder::tbi(1, VirtualOffset(0));
        builder.push(0, 100, 200, VirtualOffset(1000)).unwrap();
        builder.finish(VirtualOffset(2000)).unwrap();

        let names = vec![SmolStr::from("chr1")];
        let mut output = Vec::new();
        builder.write_tbi(&mut output, &names).unwrap();

        // Output should be BGZF-compressed — starts with gzip magic
        assert!(output.len() > 28);
        assert_eq!(output[0], 0x1f);
        assert_eq!(output[1], 0x8b);

        // Decompress and check TBI magic
        let mut reader = crate::bam::bgzf::BgzfReader::from_reader(std::io::Cursor::new(output));
        let mut decompressed = Vec::new();
        reader.read_to_end(&mut decompressed).unwrap();
        assert_eq!(&decompressed[..4], b"TBI\x01");
    }

    // r[verify index_builder.range_check]
    /// TBI stops at 2^29, as htslib's `hts_idx_check_range` does: up to it a
    /// record is binned, one base past it is refused without touching the
    /// builder, and a CSI deep enough for the contig takes it.
    #[test]
    fn a_record_past_the_bins_is_refused() {
        let max = 1u64 << 29;
        let mut tbi = IndexBuilder::tbi(1, VirtualOffset(0));
        tbi.push(0, max - 10, max, VirtualOffset(100)).unwrap();
        let err = tbi.push(0, max - 5, max + 1, VirtualOffset(200)).unwrap_err();
        assert!(
            matches!(err, IndexError::BeyondIndexRange { tid: 0, end, max: m, .. } if end == max + 1 && m == max),
            "{err:?}"
        );
        assert_eq!(
            tbi.last_off,
            VirtualOffset(100),
            "a refused record leaves the builder as it was"
        );

        let mut csi = IndexBuilder::csi(1, 14, Some(max * 4), VirtualOffset(0));
        csi.push(0, max - 5, max + 1, VirtualOffset(200)).unwrap();
    }

    // r[verify csi.write_format]
    #[test]
    fn write_csi_tabix_rejects_unfinished() {
        let mut builder = IndexBuilder::tbi(1, VirtualOffset(0));
        builder.push(0, 100, 200, VirtualOffset(1000)).unwrap();
        // Intentionally skip finish()
        let names = vec![SmolStr::from("chr1")];
        let mut output = Vec::new();
        let result = builder.write_csi_tabix(&mut output, &names);
        assert!(
            matches!(result, Err(IndexError::NotFinished)),
            "write_csi_tabix without finish() must return NotFinished, got: {result:?}"
        );
    }
}
