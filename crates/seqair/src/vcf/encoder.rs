//! BCF encoding primitives. [`BcfRecordEncoder`] is the internal BCF encoder
//! used by the unified [`Writer`](super::unified::Writer) via enum dispatch.

use super::bcf_encoding::*;
use super::error::VcfError;
use super::field_set::FieldSet;
use super::unified::Chunk;
use crate::bam::bgzf_writer::BgzfSink;
use crate::io::{IndexBuilder, VirtualOffset};
use std::io::Write;

// ── BcfValue trait ──────────────────────────────────────────────────────

// r[impl bcf_encoder.bcf_value]
/// Trait for types that can be directly encoded into BCF typed values.
pub trait BcfValue: Copy {
    /// The BCF type code used for scalar encoding.
    const TYPE_CODE: u8;
    /// BCF type code for a specific scalar value. Defaults to `TYPE_CODE`.
    /// Overridden by i32 to select the smallest fitting type per `r[bcf_writer.smallest_int_type]`.
    fn scalar_type_code(self) -> u8 {
        Self::TYPE_CODE
    }
    /// Write this value's bytes into the buffer using the given type code.
    fn encode_bcf_as(self, buf: &mut Vec<u8>, type_code: u8);
    /// Write this value's bytes using the default type code.
    #[allow(dead_code, reason = "used by unified.rs via trait dispatch")]
    fn encode_bcf(self, buf: &mut Vec<u8>) {
        self.encode_bcf_as(buf, Self::TYPE_CODE)
    }
    /// Write the missing sentinel for this value type.
    #[allow(dead_code, reason = "used by unified.rs via trait dispatch")]
    fn encode_missing(buf: &mut Vec<u8>);
    // r[impl bcf_writer.end_of_vector]
    /// Write the end-of-vector sentinel for this value type.
    #[allow(dead_code, reason = "used by unified.rs via trait dispatch")]
    fn encode_end_of_vector(buf: &mut Vec<u8>);
}

// r[impl bcf_encoder.bcf_value_float]
impl BcfValue for f32 {
    const TYPE_CODE: u8 = BCF_BT_FLOAT;

    fn encode_bcf_as(self, buf: &mut Vec<u8>, _type_code: u8) {
        buf.extend_from_slice(&self.to_le_bytes());
    }

    fn encode_missing(buf: &mut Vec<u8>) {
        buf.extend_from_slice(&FLOAT_MISSING.to_le_bytes());
    }

    fn encode_end_of_vector(buf: &mut Vec<u8>) {
        buf.extend_from_slice(&FLOAT_END_OF_VECTOR.to_le_bytes());
    }
}

// r[impl bcf_encoder.bcf_value_int]
impl BcfValue for i32 {
    const TYPE_CODE: u8 = BCF_BT_INT32;

    /// Select smallest BCF int type for this value per `r[bcf_writer.smallest_int_type]`.
    fn scalar_type_code(self) -> u8 {
        if (INT8_MIN..=INT8_MAX).contains(&self) {
            BCF_BT_INT8
        } else if (INT16_MIN..=INT16_MAX).contains(&self) {
            BCF_BT_INT16
        } else {
            BCF_BT_INT32
        }
    }

    #[expect(
        clippy::cast_possible_truncation,
        reason = "type_code is selected by scalar_type_code/smallest_int_type which verified value fits"
    )]
    fn encode_bcf_as(self, buf: &mut Vec<u8>, type_code: u8) {
        match type_code {
            BCF_BT_INT8 => buf.push(self as u8),
            BCF_BT_INT16 => buf.extend_from_slice(&(self as i16).to_le_bytes()),
            _ => buf.extend_from_slice(&self.to_le_bytes()),
        }
    }

    fn encode_bcf(self, buf: &mut Vec<u8>) {
        // Use smallest type for scalars
        self.encode_bcf_as(buf, self.scalar_type_code());
    }

    fn encode_missing(buf: &mut Vec<u8>) {
        buf.extend_from_slice(&INT32_MISSING.to_le_bytes());
    }

    fn encode_end_of_vector(buf: &mut Vec<u8>) {
        buf.extend_from_slice(&INT32_END_OF_VECTOR.to_le_bytes());
    }
}

/// Pre-resolved contig (chromosome) handle. Carries the tid.
#[derive(Debug, Clone, Copy)]
pub(crate) struct ContigHandle(pub(crate) u32);

impl ContigHandle {
    #[allow(dead_code, reason = "used by unified.rs")]
    pub(crate) fn tid(self) -> u32 {
        self.0
    }
}

// ── Field deduplication tracker ─────────────────────────────────────────

// r[impl record_encoder.info_dedup+2]
// r[impl record_encoder.format_dedup+2]
/// Tracks written fields by `dict_idx` to detect duplicates within a record and
/// overwrite them in place. Reused across records: cleared per record, all
/// allocations retained.
///
/// Duplicate **detection** is O(1): a [`FieldSet`] keyed by `dict_idx`. The
/// linear `entries` scan only runs when a duplicate is actually found — i.e.
/// never on the common write-each-field-once path.
#[derive(Default)]
pub(crate) struct FieldTracker {
    /// `(dict_idx, start_offset)` per distinct field, in first-write order.
    /// Offsets stay ascending and are kept in sync across in-place overwrites.
    entries: Vec<(u32, usize)>,
    /// The `dict_idx` of every field in `entries`.
    seen: FieldSet,
    /// Reused scratch holding the freshly-appended field bytes during the rare
    /// overwrite path, so they can be spliced over the previous occurrence.
    scratch: Vec<u8>,
}

#[allow(
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    reason = "idx comes from find() (in bounds); old_end >= old_start are a tracked byte range; \
              start/end offsets stay within buf by construction"
)]
impl FieldTracker {
    pub(crate) fn clear(&mut self) {
        self.entries.clear();
        self.seen.clear();
        // `scratch` keeps its capacity for reuse.
    }

    /// Whether `dict_idx` has already been written in this record (O(1)).
    pub(crate) fn contains(&self, dict_idx: u32) -> bool {
        self.seen.contains(dict_idx)
    }

    /// Index of `dict_idx` in `entries`. Only called once a duplicate is known.
    fn find(&self, dict_idx: u32) -> Option<usize> {
        self.entries.iter().position(|(id, _)| *id == dict_idx)
    }

    /// Byte range of the entry at `idx`. Uses `buf_len` as the end for the last entry.
    fn byte_range(&self, idx: usize, buf_len: usize) -> (usize, usize) {
        let start = self.entries[idx].1;
        let end = self.entries.get(idx + 1).map_or(buf_len, |e| e.1);
        (start, end)
    }

    /// Shift the offsets of every field written after `idx` by `new_len - old_len`
    /// (the size change of an in-place overwrite). The field at `idx` keeps its
    /// start offset.
    fn adjust_after(&mut self, idx: usize, old_len: usize, new_len: usize) {
        if new_len >= old_len {
            let grow = new_len - old_len;
            for entry in &mut self.entries[idx + 1..] {
                entry.1 += grow;
            }
        } else {
            let shrink = old_len - new_len;
            for entry in &mut self.entries[idx + 1..] {
                entry.1 -= shrink;
            }
        }
    }

    /// Commit a field whose encoded bytes were just appended at `[start..buf.len()]`.
    ///
    /// Returns `true` for a new field (the caller increments its field count).
    /// For a duplicate, the freshly-appended bytes are spliced over the previous
    /// occurrence **in place** — preserving field order, matching htslib's
    /// `bcf_update_*` overwrite semantics — and `false` is returned. `skip_sep`
    /// drops one leading byte (the VCF `;` separator) from the appended bytes
    /// when the overwritten field occupies the first slot, which has no separator.
    pub(crate) fn commit(
        &mut self,
        buf: &mut Vec<u8>,
        dict_idx: u32,
        start: usize,
        skip_sep: bool,
    ) -> bool {
        if self.seen.insert(dict_idx) {
            self.entries.push((dict_idx, start));
            return true;
        }
        let idx = self.find(dict_idx).expect("`seen` holds exactly the ids in `entries`");
        let (old_start, old_end) = self.byte_range(idx, start);

        self.scratch.clear();
        self.scratch.extend_from_slice(&buf[start..]);
        buf.truncate(start);
        let off = usize::from(skip_sep && idx == 0);
        let new = &self.scratch[off..];
        let (old_len, new_len) = (old_end - old_start, new.len());
        buf.splice(old_start..old_end, new.iter().copied());
        self.adjust_after(idx, old_len, new_len);
        false
    }
}

impl FieldTracker {
    /// The fields written, in first-write order: each one's id and its
    /// bytes' range in the buffer of `buf_len` bytes they were written to.
    pub(crate) fn fields(
        &self,
        buf_len: usize,
    ) -> impl Iterator<Item = (u32, std::ops::Range<usize>)> + '_ {
        let ends = self.entries.iter().skip(1).map(|e| e.1).chain([buf_len]);
        self.entries.iter().zip(ends).map(|(&(id, start), end)| (id, start..end))
    }

    /// The range of field `dict_idx`'s bytes, if it was written.
    pub(crate) fn range(&self, dict_idx: u32, buf_len: usize) -> Option<std::ops::Range<usize>> {
        if !self.contains(dict_idx) {
            return None;
        }
        self.fields(buf_len).find(|(id, _)| *id == dict_idx).map(|(_, range)| range)
    }

    // r[impl vcf_passthrough.edit.remove+2]
    /// Remove field `dict_idx` from `buf`, keeping the others in place;
    /// `false` if it was not written. `skip_sep`: VCF text, where every field
    /// but the first starts with `;`, so removing the first takes the next
    /// one's `;` with it.
    pub(crate) fn remove(&mut self, buf: &mut Vec<u8>, dict_idx: u32, skip_sep: bool) -> bool {
        if !self.seen.remove(dict_idx) {
            return false;
        }
        let Some(idx) = self.find(dict_idx) else { return false };
        let (start, end) = self.byte_range(idx, buf.len());
        let next_sep = usize::from(skip_sep && idx == 0 && self.entries.len() > 1);
        let end = end.saturating_add(next_sep).min(buf.len());
        buf.drain(start..end);
        self.entries.remove(idx);
        // Every later field moves up by what was removed. The one that is
        // first now lost its `;` with it and starts where the removed one
        // did: with nothing before the fields, one byte before its `;` was.
        let removed = end.saturating_sub(start);
        for entry in self.entries.iter_mut().skip(idx) {
            entry.1 = entry.1.saturating_sub(removed).max(start);
        }
        true
    }
}

// ── BcfRecordEncoder ────────────────────────────────────────────────────

/// Zero-allocation BCF record encoder. Borrows the writer's buffers.
pub struct BcfRecordEncoder<'a> {
    pub(crate) shared_buf: &'a mut Vec<u8>,
    pub(crate) indiv_buf: &'a mut Vec<u8>,
    /// Where the record goes once emitted.
    pub(crate) out: Out<'a>,
    // Record state
    pub(crate) n_allele: u16,
    pub(crate) n_alt: u16,
    pub(crate) n_info: u16,
    pub(crate) n_fmt: u8,
    pub(crate) n_sample: u32,
    pub(crate) tid: u32,
    pub(crate) pos_0based: i32,
    pub(crate) rlen: i32,
    /// Where REF starts in `shared_buf`: the ID column is `24..alleles_start`.
    pub(crate) alleles_start: usize,
    /// A passthrough edit (`r[vcf_passthrough.edit+4]`): replacing a field
    /// is the point, so a duplicate is not warned of.
    pub(crate) editing: bool,
    // Dedup trackers (borrowed from WriterInner for cross-record reuse)
    pub(crate) info_tracker: &'a mut FieldTracker,
    pub(crate) fmt_tracker: &'a mut FieldTracker,
}

// r[impl bcf_writer.bgzf_blocks]
/// Trait to abstract over the BGZF sink for different W types.
pub(crate) trait BgzfWrite {
    /// The offset an index records for the current position: the virtual
    /// offset, or a block-number offset that `finish` translates when blocks
    /// are compressed in parallel (`r[bgzf.writer.parallel.index_offsets]`).
    #[allow(dead_code, reason = "called through dyn BgzfWrite in unified.rs")]
    fn index_offset(&self) -> VirtualOffset;
    #[allow(dead_code, reason = "called through dyn BgzfWrite in unified.rs")]
    fn flush_if_needed(&mut self, upcoming: usize) -> Result<(), crate::io::BgzfError>;
    #[allow(dead_code, reason = "called through dyn BgzfWrite in unified.rs")]
    fn write_all(&mut self, data: &[u8]) -> Result<(), crate::io::BgzfError>;
}

/// Where an encoded record goes: a plain VCF sink, a BGZF stream and the
/// index it co-produces, or the buffer a `copy_all` job writes into.
pub(crate) enum Out<'a> {
    Plain(&'a mut dyn Write),
    Bgzf { bgzf: &'a mut dyn BgzfWrite, index: Option<&'a mut IndexBuilder> },
    Chunk(&'a mut Chunk),
}

impl Out<'_> {
    // r[impl bcf_writer.bgzf_blocks]
    // r[impl vcf_writer.index_amend_last]
    /// Write one record, `parts` in order, and index it at `tid:beg-end`.
    /// Records written to a [`Chunk`] and written again from it with one
    /// part each come out as they would have here: a BGZF stream cuts its
    /// blocks by the record's whole length, whatever its parts.
    pub(crate) fn record(
        &mut self,
        parts: &[&[u8]],
        tid: u32,
        beg: u64,
        end: u64,
    ) -> Result<(), VcfError> {
        match self {
            Self::Plain(w) => {
                for part in parts {
                    w.write_all(part).map_err(VcfError::Io)?;
                }
            }
            Self::Bgzf { bgzf, index } => {
                // r[impl record_encoder.emit+2]
                // What the index refuses is refused before a byte of the
                // record, or a block cut for it, reaches the output.
                if let Some(index) = index {
                    index.check(tid, beg, end)?;
                }
                let total = parts.iter().map(|p| p.len()).fold(0usize, usize::saturating_add);
                bgzf.flush_if_needed(total)?;
                // A new block may have started: name the previous record's
                // end by it, as htslib's `vcf_write` does and `bcftools index`
                // names it reading the file back.
                if let Some(index) = index {
                    index.amend_last(bgzf.index_offset());
                }
                for part in parts {
                    bgzf.write_all(part)?;
                }
                if let Some(index) = index {
                    index.push_checked(tid, beg, end, bgzf.index_offset());
                }
            }
            Self::Chunk(chunk) => chunk.push(parts, tid, beg, end),
        }
        Ok(())
    }
}

impl<W: Write> BgzfWrite for BgzfSink<W> {
    fn index_offset(&self) -> VirtualOffset {
        self.index_offset()
    }
    fn flush_if_needed(&mut self, upcoming: usize) -> Result<(), crate::io::BgzfError> {
        self.flush_if_needed(upcoming)
    }
    fn write_all(&mut self, data: &[u8]) -> Result<(), crate::io::BgzfError> {
        self.write_all(data)
    }
}

impl<'a> BcfRecordEncoder<'a> {
    // r[impl record_encoder.rlen]
    /// Set the record's `rlen`, in the fixed header and for the index.
    pub(crate) fn set_rlen(&mut self, rlen: i32) {
        self.rlen = rlen;
        if let Some(dest) = self.shared_buf.get_mut(8..12) {
            dest.copy_from_slice(&rlen.to_le_bytes());
        }
    }

    // r[impl bcf_encoder.emit]
    /// Patch the header, write the record to BGZF, push to index.
    #[allow(dead_code, reason = "called by unified.rs do_emit_bcf")]
    pub(crate) fn emit_inner(&mut self) -> Result<(), VcfError> {
        // Patch n_info|n_allele and n_fmt|n_sample in the 24-byte fixed header
        // These are at offsets 16 and 20 in shared_buf
        let n_info_allele = (u32::from(self.n_allele) << 16) | u32::from(self.n_info);
        let n_fmt_sample = (u32::from(self.n_fmt) << 24) | self.n_sample;

        // Patch bytes 16..20 and 20..24 of shared_buf
        if let Some(dest) = self.shared_buf.get_mut(16..20) {
            dest.copy_from_slice(&n_info_allele.to_le_bytes());
        }
        if let Some(dest) = self.shared_buf.get_mut(20..24) {
            dest.copy_from_slice(&n_fmt_sample.to_le_bytes());
        }

        // r[impl bcf_writer.record_layout]
        let l_shared = u32::try_from(self.shared_buf.len()).map_err(|_| {
            VcfError::RecordTooLarge { section: "shared", size: self.shared_buf.len() }
        })?;
        let l_indiv = u32::try_from(self.indiv_buf.len()).map_err(|_| {
            VcfError::RecordTooLarge { section: "individual", size: self.indiv_buf.len() }
        })?;
        let beg = self.pos_0based as u64;
        let end = beg.saturating_add(self.rlen as u64);
        let parts: [&[u8]; 4] =
            [&l_shared.to_le_bytes(), &l_indiv.to_le_bytes(), self.shared_buf, self.indiv_buf];
        self.out.record(&parts, self.tid, beg, end)?;

        Ok(())
    }
}

// BcfRecordEncoder is used internally by the unified Writer/RecordEncoder
// in unified.rs. No trait impls needed — the unified encoder delegates directly.

// r[impl bcf_writer.fixed_fields]
/// The 24 fixed bytes that start a record's shared section. `n_info`,
/// `n_allele`, `n_fmt` and `n_sample` are zero until
/// [`BcfRecordEncoder::emit_inner`] writes them.
pub(crate) fn encode_fixed_fields(buf: &mut Vec<u8>, chrom: i32, pos: i32, rlen: i32, qual: u32) {
    buf.extend_from_slice(&chrom.to_le_bytes());
    buf.extend_from_slice(&pos.to_le_bytes());
    buf.extend_from_slice(&rlen.to_le_bytes());
    buf.extend_from_slice(&qual.to_le_bytes());
    buf.extend_from_slice(&[0; 8]);
}

// ── Alleles integration ─────────────────────────────────────────────────

use super::alleles::Alleles;
use seqair_types::Pos1;

impl Alleles {
    // r[impl bcf_encoder.begin_record+2]
    // r[impl bcf_encoder.checked_casts]
    // r[impl bcf_writer.shared_variable+2]
    /// Begin a BCF record: write the 24-byte fixed header, ID, and alleles.
    /// Sets `n_allele/n_alt` on the encoder for downstream field validation.
    pub(crate) fn begin_record(
        &self,
        enc: &mut BcfRecordEncoder<'_>,
        contig: ContigHandle,
        pos: Pos1,
        qual: Option<f32>,
    ) -> Result<(), VcfError> {
        enc.shared_buf.clear();
        enc.indiv_buf.clear();
        enc.n_info = 0;
        enc.n_fmt = 0;
        // n_sample is set from the header via the struct literal in Writer::begin_record each call.

        enc.tid = contig.0;
        // r[impl bcf_writer.coordinate_system]
        enc.pos_0based = pos.to_zero_based().as_i32();
        enc.rlen = i32::try_from(self.rlen()).map_err(|_| VcfError::ValueOverflow {
            field: "rlen",
            value: self.rlen() as u64,
            target_type: "i32",
        })?;
        enc.n_allele = u16::try_from(self.n_allele()).map_err(|_| VcfError::ValueOverflow {
            field: "n_allele",
            value: self.n_allele() as u64,
            target_type: "u16",
        })?;
        enc.n_alt = u16::try_from(self.n_allele().saturating_sub(1)).map_err(|_| {
            VcfError::ValueOverflow {
                field: "n_alt",
                value: self.n_allele().saturating_sub(1) as u64,
                target_type: "u16",
            }
        })?;

        // r[impl bcf_writer.qual_missing]
        let qual_bits = match qual {
            Some(q) => q.to_bits(),
            None => FLOAT_MISSING,
        };

        // r[impl bcf_writer.fixed_fields]
        // 24-byte fixed header (n_info/n_allele and n_fmt/n_sample patched at emit)
        let chrom = i32::try_from(enc.tid).map_err(|_| VcfError::ValueOverflow {
            field: "contig_tid",
            value: u64::from(enc.tid),
            target_type: "i32",
        })?;
        encode_fixed_fields(enc.shared_buf, chrom, enc.pos_0based, enc.rlen, qual_bits);

        // No ID until `RecordEncoder::ids` replaces it: the empty string.
        encode_type_byte(enc.shared_buf, 0, BCF_BT_CHAR);
        enc.alleles_start = enc.shared_buf.len();

        // REF allele (zero-alloc): compute length, write type header, then data.
        let ref_len = self.ref_byte_len();
        encode_type_byte(enc.shared_buf, ref_len, BCF_BT_CHAR);
        self.write_ref_into(enc.shared_buf);

        // ALT alleles (zero-alloc, one typed string each)
        match self {
            Alleles::Reference { .. } => {} // no ALT
            Alleles::Snv { alt_bases, .. } => {
                for b in alt_bases {
                    encode_type_byte(enc.shared_buf, 1, BCF_BT_CHAR);
                    enc.shared_buf.push(b.as_char() as u8);
                }
            }
            Alleles::Insertion { anchor, inserted } => {
                let alt_len = 1usize.saturating_add(inserted.len());
                encode_type_byte(enc.shared_buf, alt_len, BCF_BT_CHAR);
                enc.shared_buf.push(anchor.as_char() as u8);
                for b in inserted {
                    enc.shared_buf.push(b.as_char() as u8);
                }
            }
            Alleles::Deletion { anchor, .. } => {
                encode_type_byte(enc.shared_buf, 1, BCF_BT_CHAR);
                enc.shared_buf.push(anchor.as_char() as u8);
            }
            Alleles::Complex { alt_alleles, .. } => {
                for alt in alt_alleles {
                    encode_typed_string(enc.shared_buf, alt.as_bytes());
                }
            }
        }

        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::vcf::alleles::Alleles;
    use hegel::prelude::*;
    use seqair_types::Base;

    // r[verify vcf_passthrough.edit.remove+2]
    /// Text fields written `;`-joined after any prefix, also none (the
    /// fields an edit of a copy encodes start their buffer), and removed in
    /// any order: after each removal the tracker's ranges are where the
    /// fields left are, the first without a `;`.
    #[hegel::test]
    fn removed_text_fields_leave_the_others_where_the_tracker_says(tc: TestCase) {
        let prefix = tc.draw(gs::sampled_from(vec!["", "x", "chr1\t10\t"]));
        let n = tc.draw(gs::integers::<u32>().min_value(1).max_value(6));
        let mut buf = prefix.as_bytes().to_vec();
        let mut tracker = FieldTracker::default();
        let field = |id: u32| format!("K{id}={}", "v".repeat(id as usize % 3));
        for id in 0..n {
            let start = buf.len();
            if id > 0 {
                buf.push(b';');
            }
            buf.extend_from_slice(field(id).as_bytes());
            assert!(tracker.commit(&mut buf, id, start, true));
        }
        let mut left: Vec<u32> = (0..n).collect();
        while !left.is_empty() {
            let id = left
                .remove(tc.draw(gs::integers::<usize>().max_value(left.len().saturating_sub(1))));
            assert!(tracker.remove(&mut buf, id, true));
            assert!(!tracker.remove(&mut buf, id, true));
            let expected: Vec<String> = left.iter().map(|&id| field(id)).collect();
            assert_eq!(buf, format!("{prefix}{}", expected.join(";")).into_bytes());
            let fields: Vec<(u32, String)> = tracker
                .fields(buf.len())
                .map(|(id, range)| (id, String::from_utf8(buf[range].to_vec()).unwrap()))
                .collect();
            let expected: Vec<(u32, String)> = left
                .iter()
                .enumerate()
                .map(|(i, &id)| (id, format!("{}{}", if i > 0 { ";" } else { "" }, field(id))))
                .collect();
            assert_eq!(fields, expected);
        }
    }

    /// Create encoder with in-memory buffers for testing (no BGZF).
    fn test_encoder<'a>(
        shared: &'a mut Vec<u8>,
        indiv: &'a mut Vec<u8>,
        bgzf_buf: &'a mut TestBgzf,
        info_tracker: &'a mut FieldTracker,
        fmt_tracker: &'a mut FieldTracker,
    ) -> BcfRecordEncoder<'a> {
        BcfRecordEncoder {
            shared_buf: shared,
            indiv_buf: indiv,
            out: Out::Bgzf { bgzf: bgzf_buf, index: None },
            n_allele: 0,
            n_alt: 0,
            n_info: 0,
            n_fmt: 0,
            n_sample: 0,
            tid: 0,
            pos_0based: 0,
            rlen: 0,
            alleles_start: 0,
            editing: false,
            info_tracker,
            fmt_tracker,
        }
    }

    /// Mock BGZF for unit tests — just collects bytes.
    struct TestBgzf {
        data: Vec<u8>,
    }

    impl TestBgzf {
        fn new() -> Self {
            Self { data: Vec::new() }
        }
    }

    impl BgzfWrite for TestBgzf {
        fn index_offset(&self) -> VirtualOffset {
            VirtualOffset(self.data.len() as u64)
        }
        fn flush_if_needed(&mut self, _upcoming: usize) -> Result<(), crate::io::BgzfError> {
            Ok(())
        }
        fn write_all(&mut self, data: &[u8]) -> Result<(), crate::io::BgzfError> {
            self.data.extend_from_slice(data);
            Ok(())
        }
    }

    // r[verify bcf_encoder.begin_record+2]
    #[test]
    fn begin_record_writes_fixed_header_and_alleles() {
        let mut shared = Vec::new();
        let mut indiv = Vec::new();
        let mut bgzf = TestBgzf::new();
        let mut it = FieldTracker::default();
        let mut ft = FieldTracker::default();
        let mut enc = test_encoder(&mut shared, &mut indiv, &mut bgzf, &mut it, &mut ft);

        let alleles = Alleles::snv(Base::A, Base::T).unwrap();
        let pos = Pos1::new(100).unwrap();
        alleles.begin_record(&mut enc, ContigHandle(0), pos, Some(30.0)).unwrap();

        assert_eq!(enc.n_allele, 2);
        assert_eq!(enc.n_alt, 1);
        assert_eq!(enc.tid, 0);
        assert_eq!(enc.pos_0based, 99); // 0-based
        assert_eq!(enc.rlen, 1);
        assert!(shared.len() >= 24, "must have at least 24-byte header");
        assert_eq!(shared.get(24), Some(&0x07), "no ID is the empty string");
    }

    // ── FieldTracker unit tests ─────────────────────────────────────

    /// Mimic the encoder flow: append `bytes` at the buffer's end, then commit
    /// them as field `dict_idx`. Returns whether the field was new.
    fn append_commit(
        t: &mut FieldTracker,
        buf: &mut Vec<u8>,
        dict_idx: u32,
        bytes: &[u8],
        skip_sep: bool,
    ) -> bool {
        let start = buf.len();
        buf.extend_from_slice(bytes);
        t.commit(buf, dict_idx, start, skip_sep)
    }

    #[test]
    fn commit_new_fields_append_in_order() {
        let mut buf = Vec::new();
        let mut t = FieldTracker::default();
        assert!(append_commit(&mut t, &mut buf, 1, b"AAAA", false));
        assert!(append_commit(&mut t, &mut buf, 2, b"BBBB", false));
        assert!(append_commit(&mut t, &mut buf, 3, b"CCCC", false));
        assert_eq!(buf, b"AAAABBBBCCCC");
        assert_eq!(t.find(1), Some(0));
        assert_eq!(t.find(2), Some(1));
        assert_eq!(t.find(3), Some(2));
    }

    #[test]
    fn commit_duplicate_overwrites_in_place_same_width() {
        let mut buf = Vec::new();
        let mut t = FieldTracker::default();
        append_commit(&mut t, &mut buf, 1, b"AAAA", false);
        append_commit(&mut t, &mut buf, 2, b"BBBB", false);
        append_commit(&mut t, &mut buf, 3, b"CCCC", false);
        // Overwrite the middle field — it MUST keep its position, not move to end.
        assert!(!append_commit(&mut t, &mut buf, 2, b"DDDD", false));
        assert_eq!(buf, b"AAAADDDDCCCC");
        assert_eq!(t.find(1), Some(0));
        assert_eq!(t.find(2), Some(1)); // still the middle entry
        assert_eq!(t.find(3), Some(2));
        assert_eq!(t.byte_range(2, buf.len()), (8, 12)); // C field unmoved
    }

    #[test]
    fn commit_duplicate_overwrites_in_place_shrinks() {
        let mut buf = Vec::new();
        let mut t = FieldTracker::default();
        append_commit(&mut t, &mut buf, 1, b"AAAA", false);
        append_commit(&mut t, &mut buf, 2, b"BBBB", false);
        append_commit(&mut t, &mut buf, 3, b"CCCC", false);
        // Replace field 1 with a SHORTER value: trailing fields shift left.
        assert!(!append_commit(&mut t, &mut buf, 1, b"X", false));
        assert_eq!(buf, b"XBBBBCCCC");
        assert_eq!(t.byte_range(0, buf.len()), (0, 1)); // shrunk field 1
        assert_eq!(t.byte_range(1, buf.len()), (1, 5)); // field 2 followed it
        assert_eq!(t.byte_range(2, buf.len()), (5, 9)); // field 3 after that
    }

    #[test]
    fn commit_duplicate_overwrites_in_place_grows() {
        let mut buf = Vec::new();
        let mut t = FieldTracker::default();
        append_commit(&mut t, &mut buf, 1, b"AAAA", false);
        append_commit(&mut t, &mut buf, 2, b"BBBB", false);
        // Replace field 1 with a LONGER value: field 2 shifts right.
        assert!(!append_commit(&mut t, &mut buf, 1, b"AAAAAA", false));
        assert_eq!(buf, b"AAAAAABBBB");
        assert_eq!(t.byte_range(0, buf.len()), (0, 6));
        assert_eq!(t.byte_range(1, buf.len()), (6, 10));
    }

    #[test]
    fn commit_repeated_duplicate_keeps_position() {
        let mut buf = Vec::new();
        let mut t = FieldTracker::default();
        append_commit(&mut t, &mut buf, 1, b"AAAA", false);
        append_commit(&mut t, &mut buf, 2, b"BBBB", false);
        append_commit(&mut t, &mut buf, 1, b"PP", false);
        append_commit(&mut t, &mut buf, 1, b"QQQ", false);
        assert_eq!(buf, b"QQQBBBB");
        assert_eq!(t.find(1), Some(0));
        assert_eq!(t.find(2), Some(1));
    }

    #[test]
    fn commit_vcf_overwrite_first_drops_separator() {
        // "DP=50;BQ=30" then overwrite DP (the first slot) → "DP=99;BQ=30".
        let mut buf = Vec::new();
        let mut t = FieldTracker::default();
        append_commit(&mut t, &mut buf, 1, b"DP=50", true);
        append_commit(&mut t, &mut buf, 2, b";BQ=30", true);
        assert_eq!(buf, b"DP=50;BQ=30");
        // The encoder always appends a leading ';' for a non-first write; the
        // first-slot overwrite must drop it.
        assert!(!append_commit(&mut t, &mut buf, 1, b";DP=99", true));
        assert_eq!(buf, b"DP=99;BQ=30");
        assert_eq!(t.find(1), Some(0));
        assert_eq!(t.find(2), Some(1));
    }

    #[test]
    fn commit_vcf_overwrite_non_first_keeps_separator() {
        let mut buf = Vec::new();
        let mut t = FieldTracker::default();
        append_commit(&mut t, &mut buf, 1, b"DP=50", true);
        append_commit(&mut t, &mut buf, 2, b";BQ=30", true);
        // Overwriting a non-first slot keeps its ';' separator.
        assert!(!append_commit(&mut t, &mut buf, 2, b";BQ=99", true));
        assert_eq!(buf, b"DP=50;BQ=99");
    }

    #[test]
    fn commit_contains_and_clear() {
        let mut buf = Vec::new();
        let mut t = FieldTracker::default();
        append_commit(&mut t, &mut buf, 5, b"AAAA", false);
        assert!(t.contains(5));
        assert!(!t.contains(6));
        t.clear();
        assert!(!t.contains(5));
        assert!(t.find(5).is_none());
    }

    // r[verify record_encoder.info_dedup+2]
    /// Ids past the 64 an earlier `u64` bitset could address are told apart
    /// (no aliasing of 300 onto 300 % 64) and a duplicate still overwrites in place.
    #[test]
    fn commit_dedups_ids_beyond_one_word() {
        let mut buf = Vec::new();
        let mut t = FieldTracker::default();
        assert!(append_commit(&mut t, &mut buf, 300, b"AAAA", false));
        assert!(append_commit(&mut t, &mut buf, 300 % 64, b"BBBB", false));
        assert!(append_commit(&mut t, &mut buf, 65_535, b"CCCC", false));
        assert!(!append_commit(&mut t, &mut buf, 300, b"DD", false));
        assert_eq!(buf, b"DDBBBBCCCC");
        t.clear();
        assert!(append_commit(&mut t, &mut buf, 65_535, b"E", false));
    }
}
