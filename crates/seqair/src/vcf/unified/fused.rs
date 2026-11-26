//! The transfer (`r[vcf_passthrough.transfer+3]`): a stored record written
//! as VCF text or as BCF in one walk over its bytes, through a [`Plan`]
//! and without a [`DynValue`](crate::vcf::DynValue), a section index or a
//! definition lookup per field. It is how every copy is written.
//!
//! A walk has two halves that meet at one value. The reading half
//! ([`Walk`]) finds a stored record's site columns, INFO fields and FORMAT
//! columns, in BCF or in VCF text, and hands each value on as the reader's
//! own [`Stored`]. The writing half ([`text`], [`binary`]) decodes a value
//! with the reader's decoders (`BcfVec`, `BcfGt`, `parse_numbers`,
//! `TextGt`) and writes it with the encoder's value writers
//! (`super::values`), so neither half knows the other's format.
//!
//! The caller's edits are not applied to a record encoded first. The
//! fields it encodes are in the encoder's buffers ([`Delta`]), in the
//! output's format, and the walk splices them in: a stored field the
//! caller encoded again is replaced where it stands, one it removed is
//! left out, and what it encoded besides follows the stored fields.
//!
//! A walk writes into buffers of its own and gives up (`None`) at
//! whatever it cannot write: a malformed value, a key or filter no header
//! declares, a number or an identifier the encoder refuses. Nothing of the
//! record has reached the output then, and `passthrough::explain` finds
//! the error, with the reader's own decoding. What a reader logs once per
//! file (a key held twice, a reserved integer, a key or FILTER the header
//! does not declare, an END before POS) the walk logs through the same
//! calls.

use super::values::{
    Filters, bcf_float_column, bcf_floats, bcf_genotypes, bcf_ids, bcf_int_column, bcf_ints,
    bcf_str_column, text_floats, text_genotype, text_ids, text_ints as push_ints, text_qual,
    text_str,
};
use super::{
    Edit, EncoderInner, Escape, MAX_FORMAT_FIELDS, RecordEncoder, RlenState, emit_inner,
    nth_colon_field, overflow,
};
use crate::io::text_scan::{find_byte, for_each_info_entry};
use crate::vcf::bcf_encoding::{
    BCF_BT_NULL, FLOAT_MISSING, encode_type_byte, encode_typed_int_key, encode_typed_string,
    reserved_float, reserved_int,
};
use crate::vcf::encoder::{FieldTracker, encode_fixed_fields};
use crate::vcf::error::{KeyKind, VcfError};
use crate::vcf::field_set::FieldSet;
use crate::vcf::passthrough::{
    Action, FieldMap, FilterAction, FormatKeys, KeySlot, Plan, Shape, explain,
};
use crate::vcf::reader::DictId;
use crate::vcf::reader::access::{MAX_PLOIDY, Stored, StoredRepr, text_value};
use crate::vcf::reader::bcf_value::{BcfGt, BcfNumber, BcfVec, TypedValue, read_typed_int};
use crate::vcf::reader::entries::scan_cells;
use crate::vcf::reader::file::FileShared;
use crate::vcf::reader::locus::span_of;
use crate::vcf::reader::raw::{Col as TextCol, TextCols, TextRecord, text_span};
use crate::vcf::reader::stored::{Kept, Located, StoredBytes};
use crate::vcf::reader::text_value::{
    TextGt, TextNumber, parse_f32, parse_numbers, text_str as utf8,
};
use crate::vcf::reader::values::GtAlleles;
use crate::vcf::record::Genotype;
use crate::vcf::record_encoder::{ContigId, FieldId, FilterId};
use crate::vcf::unified::check_ids;
use seqair_types::{SmallVec, SmolStr};
use std::cell::Cell;
use std::ops::{ControlFlow, Range};

// r[impl vcf_passthrough.transfer+3]
// r[impl vcf_passthrough.edit+4]
/// Write the record `enc` copies, with the caller's edits.
///
/// # Errors
/// What the record cannot be written for, and what writing fails with.
pub(super) fn transfer(enc: &mut RecordEncoder<'_, Edit>) -> Result<(), VcfError> {
    let record = &mut *enc.record;
    let pending = &mut record.pending;
    let (seen, cells, keys) = (&mut pending.seen, &mut pending.cells, &mut pending.format_keys);
    let (out, out_indiv) = (&mut pending.out, &mut pending.out_indiv);
    let written = walk(&mut pending.record, pending.map.as_ref(), seen, cells, keys, |walk| {
        let parsed = Parsed {
            ints: &mut pending.ints,
            floats: &mut pending.floats,
            ends: &mut pending.ends,
        };
        let (rlen, unwritten, gts) = (&mut record.rlen, &mut pending.unwritten, &mut pending.gts);
        let refused = Refused::default();
        if pending.edited {
            let edits = Edits {
                delta: Delta::of(&enc.inner),
                removed_info: &pending.removed_info,
                removed_format: &pending.removed_format,
                placed: &mut pending.placed,
            };
            let to = Writing { edits, parsed, rlen, unwritten, refused };
            write(&enc.inner, out, out_indiv, gts, walk, to)
        } else {
            let to = Writing { edits: Unedited, parsed, rlen, unwritten, refused };
            write(&enc.inner, out, out_indiv, gts, walk, to)
        }
    })?;
    match &mut enc.inner {
        EncoderInner::Vcf(vcf) => {
            if written.n_format > 0 && vcf.n_samples == 0 {
                return Err(VcfError::FormatDataWithoutSamples);
            }
            std::mem::swap(vcf.buf, out);
            vcf.tid = written.tid;
            vcf.pos_0based = written.pos.cast_unsigned();
            let rlen = record.rlen.compute(i64::from(written.pos), i64::from(written.rlen));
            vcf.rlen = u32::try_from(rlen).map_err(|_| overflow("rlen", rlen, "u32"))?;
            vcf.write_line()?;
        }
        EncoderInner::Bcf(bcf) => {
            std::mem::swap(bcf.shared_buf, out);
            std::mem::swap(bcf.indiv_buf, out_indiv);
            bcf.n_allele = written.n_allele;
            bcf.n_alt = written.n_allele.saturating_sub(1);
            bcf.n_info = written.n_info;
            bcf.n_fmt = written.n_format;
            bcf.tid = written.tid;
            bcf.pos_0based = written.pos;
            bcf.rlen = written.rlen;
            emit_inner(&mut enc.inner, record)?;
        }
    }
    Ok(())
}

/// Walk the record into `out` (and `out_indiv`), in the format `inner` writes.
#[inline]
fn write<'d, E: Splice<'d>>(
    inner: &EncoderInner<'_>,
    out: &mut Vec<u8>,
    out_indiv: &mut Vec<u8>,
    gts: &mut Vec<Genotype>,
    walk: Walk<'_>,
    mut to: Writing<'_, E>,
) -> Option<Written> {
    match inner {
        EncoderInner::Vcf(_) => text(out, walk, &mut to),
        EncoderInner::Bcf(_) => binary(out, out_indiv, gts, walk, &mut to),
    }
}

/// What a walk wrote, for the record's fixed fields and its index entry.
struct Written {
    tid: u32,
    /// 0-based.
    pos: i32,
    /// REF's length: the record's, unless END, SVLEN or LEN lengthen it.
    rlen: i32,
    n_allele: u16,
    n_info: u16,
    // r[impl record_encoder.format_count_limit]
    /// BCF's `n_fmt`: a walk gives up on a record of more FORMAT fields,
    /// and `explain` tells why.
    n_format: u8,
}

/// How many alleles the stored record has for the encoder's counts, as
/// the walk writes them.
pub(crate) fn stored_allele_count(located: &Located<'_>) -> u16 {
    let n = match located.bytes {
        StoredBytes::Bcf { shared, fixed, .. } => {
            written_alleles(usize::from(fixed.n_allele), || {
                let mut cur = Cur(shared.get(24..)?);
                // ID, REF, then the one ALT.
                cur.value()?;
                cur.value()?;
                cur.value()?.str().ok()
            })
        }
        StoredBytes::Text { line, cols } => text_alleles(line, cols).map_or(1, |a| a.len()),
    };
    u16::try_from(n).unwrap_or(u16::MAX)
}

/// How many of a record's `n` stored alleles a copy writes: REF alone
/// where it stores none (an empty one) or where its one ALT is `.`, as
/// htslib writes a text ALT of `.`. `lone_alt` reads that ALT, and only
/// for a record of two.
#[inline]
fn written_alleles<'a>(n: usize, lone_alt: impl FnOnce() -> Option<&'a str>) -> usize {
    match n {
        0 => 1,
        2 if lone_alt() == Some(".") => 1,
        n => n,
    }
}

/// `alleles` as a copy writes them ([`written_alleles`]).
#[inline]
fn write_alleles(alleles: &mut SmallVec<&str, 4>) {
    let n = written_alleles(alleles.len(), || alleles.get(1).copied());
    if alleles.is_empty() {
        alleles.push("");
    }
    alleles.truncate(n);
}

/// A VCF line's REF and ALTs, as a copy writes them.
fn text_alleles<'a>(line: &'a [u8], cols: &TextCols) -> Option<SmallVec<&'a str, 4>> {
    let mut alleles: SmallVec<&str, 4> = SmallVec::new();
    alleles.push(utf8(cols.col(line, TextCol::Ref)).ok()?);
    alleles.extend(utf8(cols.col(line, TextCol::Alt)).ok()?.split(','));
    write_alleles(&mut alleles);
    Some(alleles)
}

/// Hand `read` the walk over the record a copy stores, read through
/// `map` with the walk's scratch; where `read` gives up, the error
/// `explain` finds in the record.
fn walk<T>(
    record: &mut Option<Kept>,
    map: Option<&FieldMap>,
    seen: &mut FieldSet,
    cells: &mut Vec<Range<u32>>,
    format_keys: &mut FormatKeys,
    read: impl FnOnce(Walk<'_>) -> Option<T>,
) -> Result<T, VcfError> {
    let (Some(kept), Some(map)) = (record, map) else {
        return Err(VcfError::HeaderNotWritten);
    };
    let found = kept.located().ok().and_then(|located| {
        // The contig the reader gave the record, as the map translates it.
        let contig = map.translated(located.contig).ok()?;
        let plan = map.plan();
        let (info, span) = (&[][..], false);
        read(Walk { map, plan, contig: &contig, located, seen, cells, format_keys, info, span })
    });
    found.ok_or_else(|| explain(kept, map))
}

/// A walk over the record `enc` copies that writes nothing: `read` is
/// handed the walk, its site columns read.
fn inspect<T>(
    enc: &mut RecordEncoder<'_, Edit>,
    read: impl FnOnce(Walk<'_>) -> Option<T>,
) -> Result<T, VcfError> {
    let pending = &mut enc.record.pending;
    let (seen, cells, keys) = (&mut pending.seen, &mut pending.cells, &mut pending.format_keys);
    walk(&mut pending.record, pending.map.as_ref(), seen, cells, keys, |mut walk| {
        walk.site()?;
        read(walk)
    })
}

// r[impl vcf_passthrough.edit.remove+2]
/// Whether the stored record holds a field of `kind` that is written as
/// output field `out`.
///
/// # Errors
/// What the record's keys cannot be read for.
pub(super) fn holds(
    enc: &mut RecordEncoder<'_, Edit>,
    kind: KeyKind,
    out: u32,
) -> Result<bool, VcfError> {
    if kind == KeyKind::Format {
        return Ok(stored_format(enc)?.contains(&out));
    }
    inspect(enc, |mut walk| {
        let mut held = false;
        walk.info(|field, _| {
            held |= matches!(field, Field::Kept { out: kept, .. } if kept == out);
            Some(())
        })?;
        Some(held)
    })
}

/// The output ids of the stored record's FORMAT fields the output keeps,
/// in record order.
///
/// # Errors
/// What the record's site columns and FORMAT fields cannot be read for.
fn stored_format(enc: &mut RecordEncoder<'_, Edit>) -> Result<SmallVec<u32, 8>, VcfError> {
    inspect(enc, |walk| {
        let mut format = Format::default();
        walk.format(&mut format)?;
        Some(format.columns.iter().map(|column| column.out).collect())
    })
}

// r[impl record_encoder.count_check+3]
/// Set the ploidies `Number=G` counts are checked against to the stored
/// record's GT's, once, unless the caller encoded or removed GT.
///
/// # Errors
/// What the record's FORMAT fields cannot be read for.
pub(super) fn stored_ploidies(enc: &mut RecordEncoder<'_, Edit>) -> Result<(), VcfError> {
    if std::mem::replace(&mut enc.record.pending.ploidies_settled, true) {
        return Ok(());
    }
    let ploidies = inspect(enc, |walk| {
        let n_samples = walk.plan.n_samples;
        let mut format = Format::default();
        walk.format(&mut format)?;
        let mut ploidies: SmallVec<usize, 4> = SmallVec::new();
        if let Some(gt) = format.columns.iter().find(|column| column.shape == Shape::Gt) {
            for sample in 0..n_samples {
                let alleles = genotype(format.cell(gt, sample)?)?;
                // A missing genotype has none, as the encoder counts it.
                ploidies.push(if alleles.is_missing() { 0 } else { alleles.len() });
            }
        }
        Some(ploidies)
    })?;
    enc.record.ploidies.clear();
    enc.record.ploidies.extend(ploidies);
    Ok(())
}

// r[impl record_encoder.format_count_limit]
// r[impl vcf_passthrough.edit+4]
/// Whether the record `enc` copies takes FORMAT field `id`: counted are
/// the stored FORMAT fields the edits keep and the encoded ones besides,
/// as an edit of the record encoded whole counted them. The stored fields
/// are read only where they and the encoded can reach the limit.
///
/// # Errors
/// The limit's, and what the record's FORMAT fields cannot be read for.
pub(super) fn format_room(enc: &mut RecordEncoder<'_, Edit>, id: &FieldId) -> Result<(), VcfError> {
    let (encoded, present) = enc.inner.format_fields(id.dict_idx());
    // Encoded already: it fits, and nothing need be read.
    if present {
        return Ok(());
    }
    let located = enc.record.pending.record.as_mut().and_then(|raw| raw.located().ok());
    let stored_at_most = located.map_or(usize::MAX, |located| match located.bytes {
        StoredBytes::Bcf { fixed, .. } => usize::from(fixed.n_fmt),
        StoredBytes::Text { line, cols } => {
            let keys = cols.rest(line).split(|&b| b == b'\t').next().unwrap_or_default();
            keys.iter().filter(|&&b| b == b':').count().saturating_add(1)
        }
    });
    if encoded.saturating_add(stored_at_most) < usize::from(MAX_FORMAT_FIELDS) {
        return Ok(());
    }
    let stored = stored_format(enc)?;
    let removed = &enc.record.pending.removed_format;
    let (mut count, mut present) = (encoded, false);
    for out in stored.into_iter().filter(|&out| !removed.contains(out)) {
        present |= out == id.dict_idx();
        // One the caller encoded again is counted with the encoded.
        if !enc.inner.format_fields(out).1 {
            count = count.saturating_add(1);
        }
    }
    super::format_room(count, present)
}

// ── The caller's edits ─────────────────────────────────────────────────

/// The fields the caller encoded, as the encoder holds them: in the
/// output's format, each section's fields in the order they were first
/// encoded.
enum Delta<'d> {
    None,
    /// INFO as `;`-joined `key=value` entries, FORMAT as its keys and each
    /// sample's `:`-joined values.
    Text {
        info: &'d [u8],
        info_fields: &'d FieldTracker,
        keys: &'d [SmolStr],
        samples: &'d [Vec<u8>],
    },
    /// Each field's key and typed value, back to back.
    Bcf {
        shared: &'d [u8],
        info: &'d FieldTracker,
        indiv: &'d [u8],
        format: &'d FieldTracker,
    },
}

impl<'d> Delta<'d> {
    fn of(inner: &'d EncoderInner<'_>) -> Self {
        match inner {
            EncoderInner::Vcf(vcf) => Self::Text {
                info: vcf.buf,
                info_fields: vcf.info_tracker,
                keys: vcf.fmt_keys,
                samples: vcf.sample_bufs,
            },
            EncoderInner::Bcf(bcf) => Self::Bcf {
                shared: bcf.shared_buf,
                info: bcf.info_tracker,
                indiv: bcf.indiv_buf,
                format: bcf.fmt_tracker,
            },
        }
    }

    /// The encoded INFO fields: each one's output id and its bytes, without
    /// the `;` that joins a text entry to the one before it.
    fn info(&self) -> impl Iterator<Item = (u32, &'d [u8])> + use<'d> {
        let (buf, fields): (&'d [u8], Option<&'d FieldTracker>) = match *self {
            Self::None => (&[], None),
            Self::Text { info, info_fields, .. } => (info, Some(info_fields)),
            Self::Bcf { shared, info, .. } => (shared, Some(info)),
        };
        let text = matches!(self, Self::Text { .. });
        fields.into_iter().flat_map(move |fields| fields.fields(buf.len())).map(
            move |(id, range)| {
                let entry = buf.get(range).unwrap_or_default();
                (id, if text { entry.strip_prefix(b";").unwrap_or(entry) } else { entry })
            },
        )
    }

    fn info_field(&self, out: u32) -> Option<&'d [u8]> {
        let (buf, fields, text): (&'d [u8], &'d FieldTracker, bool) = match *self {
            Self::None => return None,
            Self::Text { info, info_fields, .. } => (info, info_fields, true),
            Self::Bcf { shared, info, .. } => (shared, info, false),
        };
        let entry = buf.get(fields.range(out, buf.len())?)?;
        Some(if text { entry.strip_prefix(b";").unwrap_or(entry) } else { entry })
    }

    /// The encoded FORMAT field `name` (output id `out`): its place among
    /// the encoded ones.
    fn format_field(&self, out: u32, name: &str) -> Option<usize> {
        match self {
            Self::None => None,
            Self::Text { keys, .. } => keys.iter().position(|key| key == name),
            Self::Bcf { indiv, format, .. } => {
                format.fields(indiv.len()).position(|(id, _)| id == out)
            }
        }
    }

    fn n_format(&self) -> usize {
        match self {
            Self::None => 0,
            Self::Text { keys, .. } => keys.len(),
            Self::Bcf { indiv, format, .. } => format.fields(indiv.len()).count(),
        }
    }

    /// The name of the `k`th encoded FORMAT field of a text record.
    fn format_key(&self, k: usize) -> &'d [u8] {
        match self {
            Self::Text { keys, .. } => keys.get(k).map_or(&[][..], |key| key.as_bytes()),
            _ => &[],
        }
    }

    /// Sample `sample`'s value of the `k`th encoded FORMAT field of a text
    /// record.
    fn format_cell(&self, k: usize, sample: usize) -> &'d [u8] {
        let Self::Text { samples, .. } = self else { return &[] };
        let Some(values) = samples.get(sample) else { return &[] };
        let (start, end) = nth_colon_field(values, k);
        values.get(start..end).unwrap_or_default()
    }

    /// The `k`th encoded FORMAT field of a BCF record: its key and column.
    fn format_column(&self, k: usize) -> &'d [u8] {
        let Self::Bcf { indiv, format, .. } = self else { return &[] };
        let range = format.fields(indiv.len()).nth(k).map(|(_, range)| range);
        range.and_then(|range| indiv.get(range)).unwrap_or_default()
    }
}

/// What becomes of a stored field the output keeps.
#[derive(Clone, Copy)]
enum Fate<T> {
    /// Written.
    Keep,
    /// Left out: the caller removed it.
    Remove,
    /// The caller's encoding of it is written where it stands.
    Replace(T),
}

/// What a walk asks of the caller's edits as it writes. A copy without
/// edits answers with constants ([`Unedited`]), so that its walk is
/// compiled without the questions.
trait Splice<'d> {
    /// A section's stored fields follow: none of the encoded is placed yet.
    fn begin_section(&mut self);

    /// What becomes of the stored INFO field written as `out`; an encoded
    /// field is handed out as its bytes.
    fn info(&mut self, out: u32) -> Fate<&'d [u8]>;

    /// What becomes of each column of `format`, an encoded field handed
    /// out as its place among the encoded ones; none where every column
    /// is kept.
    fn format_fates(&mut self, format: &Format<'_>) -> SmallVec<Fate<usize>, 8>;

    /// The encoded INFO fields no stored one made room for, in order.
    fn appended_info(&self) -> impl Iterator<Item = &'d [u8]>;

    /// The places of the encoded FORMAT fields no stored one made room for.
    fn appended_format(&self) -> impl Iterator<Item = usize> + Clone;

    /// The fate of column `i`, of those [`Self::format_fates`] decided.
    fn fate(&self, fates: &[Fate<usize>], i: usize) -> Fate<usize>;

    fn delta(&self) -> &Delta<'d>;
}

/// A copy the caller did not edit.
struct Unedited;

impl<'d> Splice<'d> for Unedited {
    #[inline(always)]
    fn begin_section(&mut self) {}

    #[inline(always)]
    fn info(&mut self, _: u32) -> Fate<&'d [u8]> {
        Fate::Keep
    }

    #[inline(always)]
    fn format_fates(&mut self, _: &Format<'_>) -> SmallVec<Fate<usize>, 8> {
        SmallVec::new()
    }

    #[inline(always)]
    fn appended_info(&self) -> impl Iterator<Item = &'d [u8]> {
        std::iter::empty()
    }

    #[inline(always)]
    fn appended_format(&self) -> impl Iterator<Item = usize> + Clone {
        std::iter::empty()
    }

    #[inline(always)]
    fn fate(&self, _: &[Fate<usize>], _: usize) -> Fate<usize> {
        Fate::Keep
    }

    #[inline(always)]
    fn delta(&self) -> &Delta<'d> {
        &Delta::None
    }
}

/// The caller's edits of the record being written.
struct Edits<'d> {
    delta: Delta<'d>,
    removed_info: &'d FieldSet,
    removed_format: &'d FieldSet,
    /// The encoded fields written where a stored one stood: an INFO
    /// field's output id, a FORMAT field's place among the encoded ones.
    placed: &'d mut FieldSet,
}

impl<'d> Splice<'d> for Edits<'d> {
    fn begin_section(&mut self) {
        self.placed.clear();
    }

    // r[impl vcf_passthrough.edit+4]
    /// A field removed and then encoded again is a new field, after the
    /// stored ones: only one not removed is replaced where it stands.
    fn info(&mut self, out: u32) -> Fate<&'d [u8]> {
        if self.removed_info.contains(out) {
            return Fate::Remove;
        }
        match self.delta.info_field(out) {
            Some(bytes) => {
                self.placed.insert(out);
                Fate::Replace(bytes)
            }
            None => Fate::Keep,
        }
    }

    fn format_fates(&mut self, format: &Format<'_>) -> SmallVec<Fate<usize>, 8> {
        let mut fate = |column: &Column<'_>| {
            if self.removed_format.contains(column.out) {
                return Fate::Remove;
            }
            match self.delta.format_field(column.out, column.name) {
                Some(k) => {
                    self.placed.insert(u32::try_from(k).unwrap_or(u32::MAX));
                    Fate::Replace(k)
                }
                None => Fate::Keep,
            }
        };
        format.columns.iter().map(&mut fate).collect()
    }

    fn appended_info(&self) -> impl Iterator<Item = &'d [u8]> {
        self.delta.info().filter(|(id, _)| !self.placed.contains(*id)).map(|(_, bytes)| bytes)
    }

    fn appended_format(&self) -> impl Iterator<Item = usize> + Clone {
        (0..self.delta.n_format())
            .filter(|&k| !self.placed.contains(u32::try_from(k).unwrap_or(u32::MAX)))
    }

    #[inline]
    fn fate(&self, fates: &[Fate<usize>], i: usize) -> Fate<usize> {
        fates.get(i).copied().unwrap_or(Fate::Keep)
    }

    fn delta(&self) -> &Delta<'d> {
        &self.delta
    }
}

// ── Reading a stored record ────────────────────────────────────────────

// r[impl vcf_passthrough.transfer.validation+3]
/// The typed values not yet read of one BCF section: every step checks
/// its descriptor and length against the bytes left.
struct Cur<'a>(&'a [u8]);

impl<'a> Cur<'a> {
    fn value(&mut self) -> Option<TypedValue<'a>> {
        self.column(1)
    }

    /// A BCF record's `n` alleles, as a copy writes them.
    fn alleles(&mut self, n: u16) -> Option<SmallVec<&'a str, 4>> {
        let mut alleles = SmallVec::new();
        for _ in 0..n {
            alleles.push(self.value()?.str().ok()?);
        }
        write_alleles(&mut alleles);
        Some(alleles)
    }

    /// The values of `n` samples under one descriptor.
    fn column(&mut self, n: usize) -> Option<TypedValue<'a>> {
        let (value, len) = TypedValue::parse_column(self.0, n).ok()?;
        self.0 = self.0.get(len..)?;
        Some(value)
    }

    // r[impl io.fuzz.alloc_limits]
    /// The next field's key and what the plan does with it: `None` for a
    /// key the plan does not know, `Some(None)` for one the record held
    /// before (logged, as a reader logs it). Only a key of the plan enters
    /// `seen`, which grows to the largest id it holds: a record cannot
    /// size it.
    #[expect(clippy::option_option, reason = "unknown, then held twice or the action")]
    #[inline]
    fn field<'p>(
        &mut self,
        actions: &'p [Action],
        seen: &mut FieldSet,
        file: &FileShared,
    ) -> Option<Option<&'p Action>> {
        let (key, len) = read_typed_int(self.0).ok()?;
        self.0 = self.0.get(len..)?;
        let key = u32::try_from(key).ok()?;
        let action = actions.get(key as usize)?;
        // A BCF key is a field of its section by the input's header, or
        // the record is malformed.
        if matches!(action, Action::ByName) {
            return None;
        }
        if !seen.insert(key) {
            warn_duplicate(file, key);
            return Some(None);
        }
        Some(Some(action))
    }
}

// r[impl vcf_values.duplicates+2]
#[cold]
fn warn_duplicate(file: &FileShared, key: u32) {
    let name = DictId::new(key).and_then(|id| file.fields.name(&file.header, id));
    file.warn_duplicate(name.unwrap_or_default());
}

/// A record's site columns, read and checked.
struct Site<'a> {
    contig: &'a ContigId,
    /// 0-based.
    pos: i32,
    qual: Option<f32>,
    /// None for `.`.
    ids: SmallVec<&'a str, 2>,
    /// REF, then the ALTs.
    alleles: SmallVec<&'a str, 4>,
    /// `None`: no filters applied; else the output filters failed, none
    /// for a record that passes.
    failed: Option<Failed<'a>>,
}

/// The output filters a record failed.
enum Failed<'a> {
    /// The plan's, for filters the input declares.
    Mapped(SmallVec<&'a FilterId, 4>),
    /// Resolved by name, for a column with one the input does not declare.
    Named(SmallVec<FilterId, 4>),
}

impl<'a> Site<'a> {
    /// The reference length of a record no END, SVLEN or LEN lengthens.
    fn reference(&self) -> &'a str {
        self.alleles.first().copied().unwrap_or_default()
    }

    fn filters(&self) -> Option<Filters<'_>> {
        match &self.failed {
            None => Some(Filters::Missing),
            Some(Failed::Mapped(failed)) if failed.is_empty() => Some(Filters::Pass),
            Some(Failed::Named(failed)) if failed.is_empty() => Some(Filters::Pass),
            Some(Failed::Mapped(failed)) => Filters::failed(failed.iter().copied()).ok(),
            Some(Failed::Named(failed)) => Filters::failed(failed).ok(),
        }
    }

    fn written(&self) -> Option<Written> {
        Some(Written {
            tid: self.contig.tid(),
            pos: self.pos,
            rlen: i32::try_from(self.reference().len()).ok()?,
            n_allele: u16::try_from(self.alleles.len()).ok()?,
            n_info: 0,
            n_format: 0,
        })
    }
}

/// The identifiers of an ID column, as the encoder takes them.
fn ids(id: &str) -> Option<SmallVec<&str, 2>> {
    let ids: SmallVec<&str, 2> = match id {
        "." => SmallVec::new(),
        id => id.split(';').filter(|id| !id.is_empty()).collect(),
    };
    check_ids(&ids).ok()?;
    Some(ids)
}

/// A field of the stored record, as the map sees it.
#[derive(Clone, Copy)]
enum Field<'k> {
    /// Written as output field `out`, unless the caller's edits say otherwise.
    Kept { out: u32, name: &'k str, shape: Shape },
    /// Left out of every copy; read, as `shape`, and logged of as `name`.
    Dropped { name: &'k str, shape: Shape },
}

impl<'k> Field<'k> {
    fn of(action: &'k Action) -> Option<Self> {
        match action {
            Action::Copy { id, shape } => {
                Some(Self::Kept { out: id.dict_idx(), name: id.name(), shape: *shape })
            }
            Action::Drop { name, shape } => Some(Self::Dropped { name, shape: *shape }),
            Action::ByName => None,
        }
    }
}

/// A FORMAT field the output keeps.
struct Column<'a> {
    out: u32,
    name: &'a SmolStr,
    shape: Shape,
    values: ColumnValues<'a>,
}

#[derive(Clone, Copy)]
enum ColumnValues<'a> {
    /// Every sample's values under one descriptor.
    Bcf(TypedValue<'a>),
    /// The key's position among the FORMAT keys.
    Text(usize),
}

/// The FORMAT fields the output keeps, in record order, and where a VCF
/// text record's samples hold their values.
#[derive(Default)]
struct Format<'a> {
    columns: SmallVec<Column<'a>, 8>,
    samples: &'a [u8],
    /// Sample `s`'s value of key `k` at `s * n_keys + k`, in `samples`.
    cells: &'a [Range<u32>],
    n_keys: usize,
}

impl<'a> Format<'a> {
    /// Sample `sample`'s value of `column`.
    #[inline]
    fn cell(&self, column: &Column<'a>, sample: usize) -> Option<Stored<'a>> {
        Some(Stored(match column.values {
            ColumnValues::Bcf(values) => StoredRepr::Bcf(values.sample(sample)?),
            ColumnValues::Text(key) => {
                let at = sample.checked_mul(self.n_keys)?.checked_add(key)?;
                let cell = self.cells.get(at)?;
                // A sample that dropped the field holds an empty value: missing.
                StoredRepr::Text(Some(self.samples.get(cell.start as usize..cell.end as usize)?))
            }
        }))
    }
}

/// One stored record being walked: where it is, what the map does with
/// it, and the walk's scratch.
struct Walk<'a> {
    map: &'a FieldMap,
    plan: &'a Plan,
    contig: &'a ContigId,
    located: Located<'a>,
    seen: &'a mut FieldSet,
    cells: &'a mut Vec<Range<u32>>,
    format_keys: &'a mut FormatKeys,
    /// A BCF record's INFO fields, where `site` stopped reading.
    info: &'a [u8],
    /// Whether a VCF text record holds a field a reader computes its span
    /// from: [`Self::format`] then computes it too.
    span: bool,
}

impl<'a> Walk<'a> {
    // r[impl vcf_passthrough.transfer.validation+3]
    /// The site columns.
    fn site(&mut self) -> Option<Site<'a>> {
        let (plan, contig) = (self.plan, self.contig);
        // `copy_record` refused the telomere, and no record has a 1-based
        // position past the last.
        let position = |pos: i64| i32::try_from(pos).ok().filter(|pos| (0..i32::MAX).contains(pos));
        match self.located.bytes {
            StoredBytes::Bcf { shared, fixed, .. } => {
                let qual = (fixed.qual != FLOAT_MISSING).then(|| f32::from_bits(fixed.qual));
                if qual.is_some_and(|q| reserved_float(q).is_some()) {
                    return None;
                }
                let pos = position(i64::from(fixed.pos))?;
                // A record that holds FORMAT fields for another number of
                // samples than the header's is malformed, also where the
                // header has none.
                if fixed.n_fmt > 0 && fixed.n_sample as usize != plan.n_samples {
                    return None;
                }
                let mut cur = Cur(shared.get(24..)?);
                let id = cur.value()?.str().ok()?;
                let alleles = cur.alleles(fixed.n_allele)?;
                // A missing element names no filter.
                let indices = cur.value()?.numbers::<i32>().ok()?.flatten();
                let (stored, only_pass) = (indices.clone().count(), indices.clone().eq([0]));
                let mut failed = SmallVec::new();
                for index in indices {
                    match plan.filters.get(usize::try_from(index).ok()?)? {
                        FilterAction::Undeclared => return None,
                        FilterAction::Removed => {}
                        FilterAction::To(out) => failed.push(out),
                    }
                }
                self.info = cur.0;
                // A record whose failed filters were all removed passes
                // (`r[vcf_passthrough.field_map.removed+2]`).
                let failed = match stored {
                    0 => None,
                    _ if only_pass => Some(Failed::Mapped(SmallVec::new())),
                    _ => Some(Failed::Mapped(failed)),
                };
                Some(Site { contig, pos, qual, ids: ids(id)?, alleles, failed })
            }
            StoredBytes::Text { line, cols } => {
                let file = self.located.file;
                let pos = position(self.located.pos?)?;
                let column = |col| utf8(cols.col(line, col)).ok();
                let id = column(TextCol::Id)?;
                let alleles = text_alleles(line, cols)?;
                // More alleles than a record counts are refused when decoded.
                u16::try_from(alleles.len()).ok()?;
                let qual = parse_f32(cols.col(line, TextCol::Qual)).ok()?;
                // A record without END, SVLEN or LEN is as long as its
                // REF: the span a reader computes for it, and checks.
                // With one of them, `format` computes it as a reader does.
                let reference: &str = alleles.first().copied().unwrap_or_default();
                span_of(i64::from(pos), i64::try_from(reference.len()).ok()?.max(1)).ok()?;
                let failed = match cols.col(line, TextCol::Filter) {
                    b"." | b"" => None,
                    b"PASS" => Some(Failed::Mapped(SmallVec::new())),
                    names => {
                        let names = || names.split(|&b| b == b';');
                        let declared = |name: &[u8]| {
                            let id = file.fields.get(name)?.get() as usize;
                            file.filters.get(id)?.as_ref()?;
                            plan.filters.get(id)
                        };
                        let mut failed = SmallVec::new();
                        let mut undeclared = false;
                        for name in names() {
                            match declared(name) {
                                Some(FilterAction::To(out)) => failed.push(out),
                                Some(FilterAction::Removed) => {}
                                Some(FilterAction::Undeclared) | None => {
                                    // r[impl vcf_reader.undeclared.filter+2]
                                    file.warn_undeclared_filter(name);
                                    undeclared = true;
                                }
                            }
                        }
                        // With a FILTER the input does not declare, every
                        // name is resolved by name.
                        Some(if undeclared {
                            Failed::Named(self.map.filters_named(names()).ok()?)
                        } else {
                            Failed::Mapped(failed)
                        })
                    }
                };
                Some(Site { contig, pos, qual, ids: ids(id)?, alleles, failed })
            }
        }
    }

    // r[impl vcf_passthrough.transfer.validation+3]
    // r[impl vcf_passthrough.undeclared+2]
    /// Call `each` with every INFO field in record order, a key held twice
    /// once: what the map makes of it, and its value as stored.
    #[inline]
    fn info(&mut self, mut each: impl FnMut(Field<'_>, Stored<'a>) -> Option<()>) -> Option<()> {
        let (plan, map, file) = (self.plan, self.map, self.located.file);
        let seen = &mut *self.seen;
        seen.clear();
        match self.located.bytes {
            StoredBytes::Bcf { fixed, .. } => {
                let mut cur = Cur(self.info);
                for _ in 0..fixed.n_info {
                    let action = cur.field(&plan.info, seen, file)?;
                    let value = cur.value()?;
                    if let Some(action) = action {
                        each(Field::of(action)?, Stored(StoredRepr::Bcf(value)))?;
                    }
                }
                cur.0.is_empty().then_some(())
            }
            StoredBytes::Text { line, cols } => {
                let info = cols.col(line, TextCol::Info);
                if info == b"." {
                    return Some(());
                }
                let mut span = false;
                let flow = for_each_info_entry(info, |entry| {
                    let mut field = || {
                        let key = info.get(entry.key.clone())?;
                        // An empty key holds nothing, and a key no id can
                        // be given (not UTF-8) is not read.
                        let Some(id) = file.fields.text_id(KeyKind::Info, key) else {
                            return Some(());
                        };
                        // A key with an id is UTF-8; its name is asked
                        // for only where it is not the plan's.
                        let name = || std::str::from_utf8(key).ok();
                        if !seen.insert(id.get()) {
                            file.warn_duplicate(name()?);
                            return Some(());
                        }
                        span |= plan.span_info.contains(id.get());
                        let value = match entry.value.clone() {
                            Some(value) => Some(info.get(value)?),
                            None => None,
                        };
                        let value = Stored(StoredRepr::Text(value));
                        match plan.info.get(id.get() as usize).and_then(Field::of) {
                            Some(field) => each(field, value),
                            // Neither header defines it as INFO: a string,
                            // if the output declares it one.
                            None => match map.field(KeyKind::Info, id, name()?).ok()? {
                                Some(out) => each(
                                    Field::Kept {
                                        out: out.dict_idx(),
                                        name: out.name(),
                                        shape: Shape::Str,
                                    },
                                    value,
                                ),
                                None => {
                                    each(Field::Dropped { name: name()?, shape: Shape::Str }, value)
                                }
                            },
                        }
                    };
                    match (!entry.key.is_empty()).then(&mut field).unwrap_or(Some(())) {
                        Some(()) => ControlFlow::Continue(()),
                        None => ControlFlow::Break(()),
                    }
                });
                self.span |= span;
                flow.is_continue().then_some(())
            }
        }
    }

    // r[impl vcf_passthrough.transfer.validation+3]
    /// Fill `format` with the FORMAT fields the output keeps; none for a
    /// file without samples, whose FORMAT data is not read. The last
    /// thing a walk reads: it then knows whether the record's span is one
    /// to compute as a reader does.
    fn format(self, format: &mut Format<'a>) -> Option<()> {
        let Self { map, plan, contig: _, located, seen, cells, format_keys, span, .. } = self;
        // The reader's own contig: its END before POS is logged by name.
        let check_span = |span: bool| match located.bytes {
            StoredBytes::Text { line, cols } if span => {
                let text = TextRecord { line, cols };
                text_span(located.file, located.contig, located.pos, text).ok().map(drop)
            }
            _ => Some(()),
        };
        if plan.n_samples == 0 {
            return check_span(span);
        }
        match located.bytes {
            StoredBytes::Bcf { indiv, fixed, .. } => {
                let mut cur = Cur(indiv);
                seen.clear();
                for _ in 0..fixed.n_fmt {
                    let action = cur.field(&plan.format, seen, located.file)?;
                    let values = cur.column(plan.n_samples)?;
                    // The values of a field no copy holds are not read.
                    if let Some(Action::Copy { id, shape }) = action {
                        if *shape == Shape::Gt {
                            if values.count() > MAX_PLOIDY {
                                return None;
                            }
                            values.check_gt().ok()?;
                        }
                        let values = ColumnValues::Bcf(values);
                        let (out, name, shape) = (id.dict_idx(), &id.name, *shape);
                        format.columns.push(Column { out, name, shape, values });
                    }
                }
                cur.0.is_empty().then_some(())
            }
            StoredBytes::Text { line, cols } => {
                let rest = cols.rest(line);
                let (keys, samples) = match find_byte(rest, b'\t') {
                    Some(tab) => (rest.get(..tab)?, rest.get(tab.saturating_add(1)..)?),
                    None => (rest, &[][..]),
                };
                // No keys: the samples are not read.
                if keys.is_empty() || keys == b"." {
                    return check_span(span);
                }
                let (slots, len) = format_keys.resolve(keys, map, located.file, seen)?;
                for (key, slot) in slots.iter().enumerate() {
                    let values = ColumnValues::Text(key);
                    match slot {
                        KeySlot::Skip => {}
                        KeySlot::Plan(slot) => {
                            if let Some(Action::Copy { id, shape }) =
                                plan.format.get(*slot as usize)
                            {
                                let (out, name, shape) = (id.dict_idx(), &id.name, *shape);
                                format.columns.push(Column { out, name, shape, values });
                            }
                        }
                        KeySlot::Named(id) => format.columns.push(Column {
                            out: id.dict_idx(),
                            name: &id.name,
                            shape: Shape::Str,
                            values,
                        }),
                    }
                }
                // r[impl record_encoder.format_count_limit]
                // More than a record holds, before any edit removes one, as
                // encoding it whole refused it; `explain` says so. A BCF
                // record's count is a u8.
                if format.columns.len() > usize::from(MAX_FORMAT_FIELDS) {
                    return None;
                }
                scan_cells(cells, samples, plan.n_samples, slots.len()).ok()?;
                (format.samples, format.cells, format.n_keys) = (samples, cells, slots.len());
                check_span(span || len)
            }
        }
    }
}

impl FormatKeys {
    // r[impl vcf_passthrough.undeclared+2]
    /// What `map` makes of every key of the FORMAT column `keys`, in order,
    /// and whether one is the input's LEN; `None` if one of them cannot be
    /// written (a key no header declares, in a map that does not drop
    /// such). FORMAT columns repeat from record to record, so the last
    /// one's answer is kept and most records cost one comparison; what
    /// resolving a key logs, it logs once per file or map anyway.
    fn resolve(
        &mut self,
        keys: &[u8],
        map: &FieldMap,
        file: &FileShared,
        seen: &mut FieldSet,
    ) -> Option<(&[KeySlot], bool)> {
        if self.text != keys {
            let plan = map.plan();
            self.text.clear();
            self.text.extend_from_slice(keys);
            self.slots.clear();
            self.span = false;
            seen.clear();
            let mut slot = |key: &[u8]| {
                // A key no id can be given is not read.
                let Some(id) = file.fields.text_id(KeyKind::Format, key) else {
                    return Some(KeySlot::Skip);
                };
                let name = std::str::from_utf8(key).ok()?;
                if !seen.insert(id.get()) {
                    file.warn_duplicate(name);
                    return Some(KeySlot::Skip);
                }
                self.span |= plan.span_format.contains(id.get());
                Some(match plan.format.get(id.get() as usize) {
                    Some(Action::Copy { .. }) => KeySlot::Plan(id.get()),
                    Some(Action::Drop { .. }) => KeySlot::Skip,
                    Some(Action::ByName) | None => {
                        match map.field(KeyKind::Format, id, name).ok()? {
                            Some(out) => KeySlot::Named(out.into_owned()),
                            None => KeySlot::Skip,
                        }
                    }
                })
            };
            self.usable = true;
            for key in keys.split(|&b| b == b':') {
                match slot(key) {
                    Some(slot) => self.slots.push(slot),
                    None => {
                        self.usable = false;
                        break;
                    }
                }
            }
        }
        self.usable.then_some((&self.slots[..], self.span))
    }
}

// ── Decoding one value ─────────────────────────────────────────────────

/// Buffers the numbers of VCF text values are parsed into, once, before
/// they are written.
struct Parsed<'s> {
    ints: &'s mut Vec<Option<i32>>,
    floats: &'s mut Vec<Option<f32>>,
    /// Where each sample's numbers end, for a column parsed as a whole.
    ends: &'s mut Vec<usize>,
}

/// Set when a walk meets, in a value it is writing, what makes the record
/// one it must not write (a reserved number, which the encoder refuses; a
/// string that is none): the walk checks it once it has written, so that a
/// value is read once.
type Refused = Cell<bool>;

/// A number both formats store, and whether it is one of BCF's reserved values.
trait Number: BcfNumber + TextNumber {
    fn is_reserved(self) -> bool;
}

impl Number for i32 {
    #[inline(always)]
    fn is_reserved(self) -> bool {
        reserved_int(self).is_some()
    }
}

impl Number for f32 {
    #[inline(always)]
    fn is_reserved(self) -> bool {
        reserved_float(self).is_some()
    }
}

// r[impl vcf_passthrough.copy.values+2]
/// A stored number vector as a copy writes it: one missing element where
/// it is missing as a whole (BCF's empty vector, a VCF text key without a
/// value; a lone missing value already is that). Notes a reserved number
/// in `refused` as it yields it.
#[derive(Clone)]
struct Whole<'a, I> {
    values: I,
    missing: bool,
    refused: &'a Refused,
}

impl<'a, T: Number, I: ExactSizeIterator<Item = Option<T>>> Whole<'a, I> {
    #[inline]
    fn new(values: I, refused: &'a Refused) -> Self {
        Self { missing: values.len() == 0, values, refused }
    }
}

impl<T: Number, I: ExactSizeIterator<Item = Option<T>>> Iterator for Whole<'_, I> {
    type Item = Option<T>;

    #[inline(always)]
    fn next(&mut self) -> Option<Option<T>> {
        if std::mem::take(&mut self.missing) {
            return Some(None);
        }
        let value = self.values.next()?;
        if value.is_some_and(T::is_reserved) {
            self.refused.set(true);
        }
        Some(value)
    }

    #[inline]
    fn size_hint(&self) -> (usize, Option<usize>) {
        let len = self.values.len().saturating_add(usize::from(self.missing));
        (len, Some(len))
    }
}

impl<T: Number, I: ExactSizeIterator<Item = Option<T>>> ExactSizeIterator for Whole<'_, I> {}

/// Who is told that a VCF text integer of BCF's reserved band was read as
/// missing: the file, by the field's name, once.
#[derive(Clone, Copy)]
struct Reads<'a> {
    file: &'a FileShared,
    name: &'a str,
}

// r[impl vcf_values.text_numbers+2]
/// Parse the numbers of the VCF text value `text` onto `parsed`; `None`
/// for one that is not a number.
#[inline]
fn parse<T: Number>(text: &[u8], parsed: &mut Vec<Option<T>>, reads: Reads<'_>) -> Option<()> {
    if parse_numbers(text_value(text), |v| parsed.push(v)).ok()? {
        reads.file.warn_reserved_int(reads.name);
    }
    Some(())
}

/// Evaluate `$body` with `$numbers` bound to the numbers of the stored
/// `$value` as a [`Whole`], returning `None` from the enclosing function
/// if it holds something else. A macro, so that the stored format is
/// matched once per value and each format's iterator reaches the writer
/// as its own type: a loop over a BCF vector's elements and one over
/// parsed text numbers, not one that asks which per element.
macro_rules! with_numbers {
    ($t:ty, $value:expr, $parsed:expr, $reads:expr, $refused:expr, |$numbers:ident| $body:expr) => {
        match $value.0 {
            StoredRepr::Bcf(stored) => {
                let $numbers = Whole::new(stored.numbers::<$t>().ok()?, $refused);
                $body
            }
            StoredRepr::Text(text) => {
                $parsed.clear();
                if let Some(text) = text {
                    parse(text, $parsed, $reads)?;
                }
                let $numbers = Whole::new($parsed.iter().copied(), $refused);
                $body
            }
        }
    };
}

/// [`with_numbers`] for a FORMAT column: `$samples` is bound to a closure
/// that yields every sample's numbers. A VCF text column's are parsed
/// here onto `$values`, each sample's ending where `$ends` says.
macro_rules! with_column_numbers {
    ($t:ty, $format:expr, $column:expr, $n:expr, $values:expr, $ends:expr, $reads:expr,
     $refused:expr, |$samples:ident| $body:expr) => {
        match $column.values {
            ColumnValues::Bcf(stored) => {
                // The column's type is checked once; each sample is read as its own vector.
                stored.numbers::<$t>().ok()?;
                let $samples =
                    || stored.samples().map(|s| Whole::new(BcfVec::<$t>::new(s), $refused));
                $body
            }
            ColumnValues::Text(_) => {
                $values.clear();
                $ends.clear();
                for sample in 0..$n {
                    let StoredRepr::Text(text) = $format.cell($column, sample)?.0 else {
                        return None;
                    };
                    parse(text.unwrap_or_default(), $values, $reads)?;
                    $ends.push($values.len());
                }
                let (values, ends) = (&*$values, &*$ends);
                let $samples = || {
                    (0..$n).map(|sample: usize| {
                        let start =
                            sample.checked_sub(1).and_then(|s| ends.get(s)).copied().unwrap_or(0);
                        let end = ends.get(sample).copied().unwrap_or(start);
                        let sample = values.get(start..end).unwrap_or_default();
                        Whole::new(sample.iter().copied(), $refused)
                    })
                };
                $body
            }
        }
    };
}

/// The string of `value` as a copy keeps it: empty for `.` or none.
#[inline]
fn string(value: Stored<'_>) -> Option<&str> {
    let s = match value.0 {
        StoredRepr::Bcf(value) => value.str().ok()?,
        StoredRepr::Text(text) => utf8(text.unwrap_or_default()).ok()?,
    };
    Some(if s == "." { "" } else { s })
}

/// The genotype of `value`, its alleles checked. A BCF column's were
/// checked when its descriptor was read.
#[inline]
fn genotype(value: Stored<'_>) -> Option<GtAlleles<'_>> {
    Some(match value.0 {
        StoredRepr::Bcf(value) => GtAlleles::Bcf(BcfGt::new(value, true)),
        StoredRepr::Text(text) => {
            let text = text_value(text.unwrap_or_default());
            let (ploidy, alleles) = TextGt::check(text);
            alleles.ok()?;
            if ploidy > MAX_PLOIDY {
                return None;
            }
            GtAlleles::Text(TextGt::new(text, true))
        }
    })
}

/// What a walk writes with besides the record: the caller's edits, the
/// record's length as it builds up, and scratch.
struct Writing<'w, E> {
    edits: E,
    parsed: Parsed<'w>,
    rlen: &'w mut RlenState,
    /// Where the value of a stored field that is not written goes: read
    /// and checked as one that is.
    unwritten: &'w mut Vec<u8>,
    refused: Refused,
}

// ── Writing VCF text ───────────────────────────────────────────────────

// r[impl vcf_passthrough.edit+4]
/// The record `walk` reads as a VCF line in `buf`.
fn text<'d, E: Splice<'d>>(
    buf: &mut Vec<u8>,
    mut walk: Walk<'_>,
    to: &mut Writing<'_, E>,
) -> Option<Written> {
    let site = walk.site()?;
    let mut written = site.written()?;
    let (file, n_samples) = (walk.located.file, walk.plan.n_samples);
    let Writing { edits, parsed, rlen, unwritten, refused } = to;
    edits.begin_section();
    rlen.set_alleles(site.reference(), site.alleles.iter().skip(1).copied());
    // Few headers declare a field the record's length depends on.
    let lengthens = rlen.declared();
    buf.clear();
    buf.extend_from_slice(site.contig.name().as_bytes());
    buf.push(b'\t');
    buf.extend_from_slice(itoa::Buffer::new().format(site.pos.saturating_add(1)).as_bytes());
    buf.push(b'\t');
    text_ids(buf, &site.ids);
    buf.push(b'\t');
    buf.extend_from_slice(site.reference().as_bytes());
    buf.push(b'\t');
    for (i, alt) in site.alleles.iter().skip(1).enumerate() {
        if i > 0 {
            buf.push(b',');
        }
        buf.extend_from_slice(alt.as_bytes());
    }
    if site.alleles.len() == 1 {
        buf.push(b'.');
    }
    buf.push(b'\t');
    text_qual(buf, site.qual).ok()?;
    buf.push(b'\t');
    site.filters()?.text(buf);
    buf.push(b'\t');

    let mut entry = |buf: &mut Vec<u8>| {
        if written.n_info > 0 {
            buf.push(b';');
        }
        written.n_info = written.n_info.saturating_add(1);
    };
    walk.info(|field, value| {
        let (out, name, shape) = match field {
            Field::Kept { out, name, shape } => (out, name, shape),
            Field::Dropped { name, shape } => {
                let reads = Reads { file, name };
                return text_value_of(unwritten, value, shape, b';', parsed, reads, refused);
            }
        };
        let reads = Reads { file, name };
        match edits.info(out) {
            Fate::Keep => {
                entry(buf);
                buf.extend_from_slice(name.as_bytes());
                if shape != Shape::Flag {
                    buf.push(b'=');
                    let start = buf.len();
                    text_value_of(buf, value, shape, b';', parsed, reads, refused)?;
                    // r[impl record_encoder.rlen]
                    if lengthens && let Some(target) = rlen.info_target(out) {
                        target.extend_from_slice(buf.get(start..)?);
                    }
                }
            }
            fate => {
                unwritten.clear();
                text_value_of(unwritten, value, shape, b';', parsed, reads, refused)?;
                if let Fate::Replace(encoded) = fate {
                    entry(buf);
                    buf.extend_from_slice(encoded);
                }
            }
        }
        Some(())
    })?;
    for encoded in edits.appended_info() {
        entry(buf);
        buf.extend_from_slice(encoded);
    }
    if written.n_info == 0 {
        buf.push(b'.');
    }

    // Filled in place: it is some hundred bytes a record would move.
    let mut format = Format::default();
    walk.format(&mut format)?;
    edits.begin_section();
    let fates = edits.format_fates(&format);
    let columns =
        || format.columns.iter().enumerate().map(|(i, column)| (column, edits.fate(&fates, i)));
    // The one column whose values the record's length is computed from.
    let length = columns().position(|(column, fate)| {
        lengthens && matches!(fate, Fate::Keep) && rlen.format_target(column.out).is_some()
    });
    let appended = edits.appended_format();
    let n_format = columns().filter(|(_, fate)| !matches!(fate, Fate::Remove)).count();
    written.n_format = u8::try_from(n_format.saturating_add(appended.clone().count())).ok()?;
    if n_samples > 0 || written.n_format > 0 {
        let mut first = true;
        let cell = |buf: &mut Vec<u8>, first: &mut bool| {
            if !std::mem::take(first) {
                buf.push(b':');
            }
        };
        buf.push(b'\t');
        for (column, fate) in columns() {
            if !matches!(fate, Fate::Remove) {
                cell(buf, &mut first);
                buf.extend_from_slice(column.name.as_bytes());
            }
        }
        for k in appended.clone() {
            cell(buf, &mut first);
            buf.extend_from_slice(edits.delta().format_key(k));
        }
        if first {
            buf.push(b'.');
        }
        for sample in 0..n_samples {
            buf.push(b'\t');
            let mut first = true;
            for (i, (column, fate)) in columns().enumerate() {
                let value = format.cell(column, sample)?;
                let reads = Reads { file, name: column.name };
                match fate {
                    Fate::Keep => {
                        cell(buf, &mut first);
                        let start = buf.len();
                        text_value_of(buf, value, column.shape, b':', parsed, reads, refused)?;
                        if length == Some(i) {
                            rlen.len_sample(buf.get(start..)?);
                        }
                    }
                    fate => {
                        unwritten.clear();
                        text_value_of(
                            unwritten,
                            value,
                            column.shape,
                            b':',
                            parsed,
                            reads,
                            refused,
                        )?;
                        if let Fate::Replace(k) = fate {
                            cell(buf, &mut first);
                            buf.extend_from_slice(edits.delta().format_cell(k, sample));
                        }
                    }
                }
            }
            for k in appended.clone() {
                cell(buf, &mut first);
                buf.extend_from_slice(edits.delta().format_cell(k, sample));
            }
            if first {
                buf.push(b'.');
            }
        }
    }
    buf.push(b'\n');
    (!refused.get()).then_some(written)
}

/// One INFO field's value, or one sample's of a FORMAT field, as VCF text;
/// `sep` separates the fields of its section.
#[inline]
fn text_value_of(
    buf: &mut Vec<u8>,
    value: Stored<'_>,
    shape: Shape,
    sep: u8,
    parsed: &mut Parsed<'_>,
    reads: Reads<'_>,
    refused: &Refused,
) -> Option<()> {
    match shape {
        Shape::Int => with_numbers!(i32, value, parsed.ints, reads, refused, |v| push_ints(buf, v)),
        Shape::Float => {
            with_numbers!(f32, value, parsed.floats, reads, refused, |v| text_floats(buf, v)
                .ok()?);
        }
        Shape::Str => text_str(buf, string(value)?.as_bytes(), Escape::Structure(sep)),
        // A BCF column's elements were checked with its descriptor.
        Shape::Gt => text_genotype(buf, genotype(value)?.map(|a| (a.allele, a.phased))),
        // Present, whatever value a writer gave it.
        Shape::Flag => {}
    }
    Some(())
}

// ── Writing BCF ────────────────────────────────────────────────────────

// r[impl vcf_passthrough.edit+4]
/// The record `walk` reads as a BCF record's two sections in `buf` and
/// `indiv`, every value encoded by the writer's rules. The counts of its
/// fixed fields are the caller's to write.
fn binary<'d, E: Splice<'d>>(
    buf: &mut Vec<u8>,
    indiv: &mut Vec<u8>,
    gts: &mut Vec<Genotype>,
    mut walk: Walk<'_>,
    to: &mut Writing<'_, E>,
) -> Option<Written> {
    let site = walk.site()?;
    let mut written = site.written()?;
    let (file, n_samples) = (walk.located.file, walk.plan.n_samples);
    let Writing { edits, parsed, rlen, unwritten, refused } = to;
    edits.begin_section();
    rlen.set_alleles(site.reference(), site.alleles.iter().skip(1).copied());
    let lengthens = rlen.declared();
    buf.clear();
    indiv.clear();
    let tid = i32::try_from(site.contig.tid()).ok()?;
    let qual = site.qual.map_or(FLOAT_MISSING, f32::to_bits);
    encode_fixed_fields(buf, tid, site.pos, written.rlen, qual);
    bcf_ids(buf, &site.ids);
    for allele in &site.alleles {
        encode_typed_string(buf, allele.as_bytes());
    }
    site.filters()?.bcf(buf);

    walk.info(|field, value| {
        let (out, name, shape) = match field {
            Field::Kept { out, name, shape } => (out, name, shape),
            Field::Dropped { name, shape } => {
                let reads = Reads { file, name };
                return binary_value(unwritten, value, shape, parsed, reads, refused);
            }
        };
        let reads = Reads { file, name };
        match edits.info(out) {
            Fate::Keep => {
                encode_typed_int_key(buf, out);
                binary_value(buf, value, shape, parsed, reads, refused)?;
                // r[impl record_encoder.rlen]
                // The length is computed from the field as VCF text.
                if lengthens && let Some(target) = rlen.info_target(out) {
                    text_value_of(target, value, shape, b';', parsed, reads, refused)?;
                }
                written.n_info = written.n_info.saturating_add(1);
            }
            fate => {
                unwritten.clear();
                binary_value(unwritten, value, shape, parsed, reads, refused)?;
                if let Fate::Replace(encoded) = fate {
                    buf.extend_from_slice(encoded);
                    written.n_info = written.n_info.saturating_add(1);
                }
            }
        }
        Some(())
    })?;
    for encoded in edits.appended_info() {
        buf.extend_from_slice(encoded);
        written.n_info = written.n_info.saturating_add(1);
    }

    let mut format = Format::default();
    walk.format(&mut format)?;
    edits.begin_section();
    let fates = edits.format_fates(&format);
    for (i, column) in format.columns.iter().enumerate() {
        let reads = Reads { file, name: column.name };
        match edits.fate(&fates, i) {
            Fate::Keep => {
                encode_typed_int_key(indiv, column.out);
                binary_column(indiv, gts, &format, column, n_samples, parsed, reads, refused)?;
                // r[impl record_encoder.rlen]
                if lengthens && let Some(target) = rlen.format_target(column.out) {
                    for sample in 0..n_samples {
                        target.push(b'\t');
                        let value = format.cell(column, sample)?;
                        text_value_of(target, value, column.shape, b':', parsed, reads, refused)?;
                    }
                }
                written.n_format = written.n_format.checked_add(1)?;
            }
            fate => {
                unwritten.clear();
                binary_column(unwritten, gts, &format, column, n_samples, parsed, reads, refused)?;
                if let Fate::Replace(k) = fate {
                    indiv.extend_from_slice(edits.delta().format_column(k));
                    written.n_format = written.n_format.checked_add(1)?;
                }
            }
        }
    }
    for k in edits.appended_format() {
        indiv.extend_from_slice(edits.delta().format_column(k));
        written.n_format = written.n_format.checked_add(1)?;
    }
    (!refused.get()).then_some(written)
}

/// One INFO field's value after its key.
#[inline]
fn binary_value(
    buf: &mut Vec<u8>,
    value: Stored<'_>,
    shape: Shape,
    parsed: &mut Parsed<'_>,
    reads: Reads<'_>,
    refused: &Refused,
) -> Option<()> {
    match shape {
        Shape::Flag => encode_type_byte(buf, 0, BCF_BT_NULL),
        Shape::Str => match string(value)? {
            "" => encode_typed_string(buf, b"."),
            s => encode_typed_string(buf, s.as_bytes()),
        },
        Shape::Int => with_numbers!(i32, value, parsed.ints, reads, refused, |v| bcf_ints(buf, v)),
        Shape::Float => {
            with_numbers!(f32, value, parsed.floats, reads, refused, |v| bcf_floats(buf, v));
        }
        Shape::Gt => return None,
    }
    Some(())
}

/// One FORMAT field's descriptor and every sample's values, after its key.
#[expect(clippy::too_many_arguments, reason = "the walk's scratch, piece by piece")]
fn binary_column(
    buf: &mut Vec<u8>,
    gts: &mut Vec<Genotype>,
    format: &Format<'_>,
    column: &Column<'_>,
    n_samples: usize,
    parsed: &mut Parsed<'_>,
    reads: Reads<'_>,
    refused: &Refused,
) -> Option<()> {
    let cells = || (0..n_samples).map(|sample| format.cell(column, sample));
    match column.shape {
        Shape::Gt => {
            gts.clear();
            for cell in cells() {
                let alleles = genotype(cell?)?;
                gts.push(if alleles.is_missing() {
                    Genotype { alleles: SmallVec::new(), phased: SmallVec::new() }
                } else {
                    alleles.into_genotype()
                });
            }
            bcf_genotypes(buf, gts);
        }
        Shape::Int => with_column_numbers!(
            i32,
            format,
            column,
            n_samples,
            parsed.ints,
            parsed.ends,
            reads,
            refused,
            |samples| bcf_int_column(buf, samples)
        ),
        Shape::Float => with_column_numbers!(
            f32,
            format,
            column,
            n_samples,
            parsed.floats,
            parsed.ends,
            reads,
            refused,
            |samples| bcf_float_column(buf, samples)
        ),
        // Read twice, for the width and for the bytes, with no list between.
        Shape::Str => bcf_str_column(
            buf,
            cells().map(|cell| match cell.and_then(string) {
                Some(s) => s.as_bytes(),
                None => {
                    refused.set(true);
                    &[]
                }
            }),
        ),
        Shape::Flag => return None,
    }
    Some(())
}

#[cfg(test)]
mod tests {
    #![allow(
        clippy::unwrap_used,
        clippy::unwrap_in_result,
        clippy::indexing_slicing,
        clippy::arithmetic_side_effects,
        reason = "test code on records of a known file"
    )]

    use super::{Edit, RecordEncoder, VcfError};
    use super::{Escape, reserved_float};
    use crate::vcf::reader::bcf_value::{TypedValue, read_typed_int};
    use crate::vcf::record_encoder::{
        FieldId, Flag, FormatEncoder, FormatKey, InfoEncoder, InfoInt, InfoKey,
    };
    use crate::vcf::unified::Reencoded;
    use crate::vcf::{
        Alleles, Any, FieldMap, FullRecord, Genotype, OutputFormat, Pos1, Raw, VcfFile, VcfHeader,
        Writer,
    };
    use hegel::prelude::*;
    use seqair_types::Base;
    use std::marker::PhantomData;

    #[allow(
        clippy::unwrap_used,
        clippy::indexing_slicing,
        clippy::arithmetic_side_effects,
        clippy::format_push_string,
        clippy::format_collect,
        dead_code,
        reason = "test code building VCF text; each includer uses its part"
    )]
    mod vcf_text {
        include!(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/support/vcf_text.rs"));
    }

    const FORMATS: [OutputFormat; 3] = [OutputFormat::Vcf, OutputFormat::VcfGz, OutputFormat::Bcf];

    fn file() -> VcfFile {
        let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/data/vcf/rastair.bcf");
        VcfFile::open(path).unwrap()
    }

    /// `text` as a BCF file (re-encoded: a VCF text record is never transferred).
    fn bcf_of(text: &str) -> VcfFile {
        let file = VcfFile::from_bytes(text.as_bytes().to_vec(), None).unwrap();
        let mut writer =
            Writer::new(Vec::new(), OutputFormat::Bcf).write_header(file.header()).unwrap();
        for record in file.reader::<FullRecord>().open().unwrap() {
            writer.copy_record(&record.unwrap()).unwrap().emit().unwrap();
        }
        VcfFile::from_bytes(writer.finish().unwrap().0, None).unwrap()
    }

    const HEADER: &str = "##fileformat=VCFv4.3
##FILTER=<ID=q10,Description=\"q\">
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">
##INFO=<ID=AF,Number=A,Type=Float,Description=\"a\">
##INFO=<ID=DB,Number=0,Type=Flag,Description=\"f\">
##INFO=<ID=S1,Number=.,Type=String,Description=\"s\">
##INFO=<ID=FA,Number=.,Type=Float,Description=\"f\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"a\">
##FORMAT=<ID=FO,Number=.,Type=Float,Description=\"f\">
##FORMAT=<ID=XS,Number=1,Type=String,Description=\"x\">
##contig=<ID=chr1,length=100000>
";

    /// A file without samples.
    fn sites_only() -> VcfFile {
        bcf_of(&sites_only_text())
    }

    fn sites_only_text() -> String {
        format!(
            "{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t10\trs1\tA\tG\t30\tPASS\tDP=3;AF=0.5;DB;S1=a,b
chr1\t20\t.\tAC\tA,<DEL>\t.\tq10\tS1=x;DP=70000
chr1\t30\t.\tT\t.\t1.5\t.\t.
"
        )
    }

    /// A file of three samples: mixed ploidy, vectors of several lengths,
    /// missing values and dropped trailing fields.
    fn three_samples() -> VcfFile {
        bcf_of(&three_samples_text())
    }

    fn three_samples_text() -> String {
        format!(
            "{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC
chr1\t10\t.\tA\tG\t30\tPASS\tDP=3\tGT:DP:AD:FO:XS\t0/1:3:1,2:0.5,1.5:ab\t1|1:.:.:.:.\t.:300:0,70000:2:c
chr1\t20\t.\tAC\tA,<DEL>\t.\tq10\tAF=0.25,.\tGT:XS\t0/2\t1:long\t./.
chr1\t30\t.\tT\t.\t1.5\t.\t.\tDP\t1\t.\t-5
"
        )
    }

    fn text_file(text: &str) -> VcfFile {
        VcfFile::from_bytes(text.as_bytes().to_vec(), None).unwrap()
    }

    /// The test file as VCF text: its header and its lines.
    fn rastair_text() -> String {
        let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/data/vcf/rastair.vcf.gz");
        let file = VcfFile::open(path).unwrap();
        let mut text = file.header().to_vcf_text();
        for raw in records(&file) {
            text.push_str(std::str::from_utf8(raw.raw_bytes()).unwrap());
            text.push('\n');
        }
        text
    }

    /// `text`'s header (through the `#CHROM` line) and its record lines.
    fn split_header(text: &str) -> (&str, Vec<&str>) {
        let at = text.find("#CHROM").unwrap();
        let (header, records) = text.split_at(at + text[at..].find('\n').unwrap() + 1);
        (header, records.lines().collect())
    }

    fn records(file: &VcfFile) -> Vec<Raw> {
        file.reader::<Raw>().open().unwrap().into_iter().collect::<Result<_, _>>().unwrap()
    }

    /// `raw` with `bytes` for its own.
    fn with_bytes(raw: &Raw, bytes: &[u8]) -> Raw {
        Raw::of(bytes, raw.file(), raw.contig(), raw.at())
    }

    /// One edit of a copy, by field name.
    #[derive(Debug, Clone)]
    enum Op {
        InfoInts(&'static str, Vec<Option<i32>>),
        InfoFloats(&'static str, Vec<Option<f32>>),
        InfoFlag(&'static str),
        InfoString(&'static str, String),
        RemoveInfo(&'static str),
        Gt(Vec<Genotype>),
        FormatInts(&'static str, Vec<Vec<Option<i32>>>),
        FormatFloats(&'static str, Vec<Vec<Option<f32>>>),
        FormatStrings(&'static str, Vec<String>),
        RemoveFormat(&'static str),
    }

    /// A copy that takes edits: the transfer's, and the oracle's.
    trait Edited: InfoEncoder + FormatEncoder {
        fn drop_info(&mut self, id: &FieldId) -> Result<bool, VcfError>;
        fn drop_format(&mut self, id: &FieldId) -> Result<bool, VcfError>;
        fn format_strings(&mut self, id: &FieldId, values: &[&str]) -> Result<(), VcfError>;
    }

    impl Edited for RecordEncoder<'_, Edit> {
        fn drop_info(&mut self, id: &FieldId) -> Result<bool, VcfError> {
            self.remove_info(&InfoKey::<Flag>(id.clone(), PhantomData))
        }
        fn drop_format(&mut self, id: &FieldId) -> Result<bool, VcfError> {
            self.remove_format(&FormatKey::<Flag>(id.clone(), PhantomData))
        }
        fn format_strings(&mut self, id: &FieldId, values: &[&str]) -> Result<(), VcfError> {
            self.format_string(id, values)
        }
    }

    impl Edited for RecordEncoder<'_, Reencoded> {
        fn drop_info(&mut self, id: &FieldId) -> Result<bool, VcfError> {
            self.remove_info_id(id)
        }
        fn drop_format(&mut self, id: &FieldId) -> Result<bool, VcfError> {
            self.remove_format_id(id)
        }
        fn format_strings(&mut self, id: &FieldId, values: &[&str]) -> Result<(), VcfError> {
            self.format_string(id, values)
        }
    }

    /// Apply `op` with the keys of `header`; whether a removal found its
    /// field. An edit of a field `header` does not declare is none.
    fn apply(copy: &mut dyn Edited, header: &VcfHeader, op: &Op) -> Result<bool, VcfError> {
        let (info, format) = match op {
            Op::InfoInts(name, _)
            | Op::InfoFloats(name, _)
            | Op::InfoFlag(name)
            | Op::InfoString(name, _)
            | Op::RemoveInfo(name) => (header.info_key::<Any>(name).ok(), None),
            Op::Gt(_) => (None, header.format_key::<Any>("GT").ok()),
            Op::FormatInts(name, _)
            | Op::FormatFloats(name, _)
            | Op::FormatStrings(name, _)
            | Op::RemoveFormat(name) => (None, header.format_key::<Any>(name).ok()),
        };
        let Some(id) = info.map(|key| key.0).or(format.map(|key| key.0)) else { return Ok(false) };
        match op {
            Op::InfoInts(_, values) => copy.info_int_opts(&id, values)?,
            Op::InfoFloats(_, values) => copy.info_float_opts(&id, values)?,
            Op::InfoFlag(_) => copy.info_flag(&id)?,
            Op::InfoString(_, value) => copy.info_string(&id, value)?,
            Op::RemoveInfo(_) => return copy.drop_info(&id),
            Op::Gt(genotypes) => copy.format_gt(&id, genotypes)?,
            Op::FormatInts(_, samples) => {
                let samples: Vec<&[Option<i32>]> = samples.iter().map(Vec::as_slice).collect();
                copy.format_int_opts(&id, &samples)?;
            }
            Op::FormatFloats(_, samples) => {
                let samples: Vec<&[Option<f32>]> = samples.iter().map(Vec::as_slice).collect();
                copy.format_float_opts(&id, &samples)?;
            }
            Op::FormatStrings(_, values) => {
                let values: Vec<&str> = values.iter().map(String::as_str).collect();
                copy.format_strings(&id, &values)?;
            }
            Op::RemoveFormat(_) => return copy.drop_format(&id),
        }
        Ok(false)
    }

    /// What became of a copy: each edit's result, and the allele count it
    /// reported before it was emitted with the file and the index written
    /// after the header, or the error's text.
    #[derive(Debug, PartialEq)]
    struct Outcome {
        ops: Vec<Result<bool, String>>,
        written: Result<(usize, Vec<u8>, Vec<u8>), String>,
    }

    /// One record copied through a writer: its edits, and whether the
    /// copy is emitted or dropped.
    struct Step<'r> {
        raw: &'r Raw,
        ops: &'r [Op],
        emit: bool,
    }

    /// What became of one record of several: each edit's result, and the
    /// allele count reported before `emit` or `emit`'s error; `None` for a
    /// copy dropped. A copy `copy_record` refuses is an error either way.
    #[derive(Debug, PartialEq)]
    struct Done {
        ops: Vec<Result<bool, String>>,
        emitted: Option<Result<usize, String>>,
    }

    /// Copy every step's record through `map` into one writer of `format`;
    /// `oracle`: by encoding each whole and editing that, as before the
    /// transfer. What became of each, and the file and index written after
    /// the header.
    fn copy_steps(
        map: &FieldMap,
        steps: &[Step<'_>],
        format: OutputFormat,
        oracle: bool,
    ) -> (Vec<Done>, Vec<u8>, Vec<u8>) {
        let header = map.output();
        let mut out = Vec::new();
        let mut writer = Writer::new(&mut out, format).write_header(header).unwrap();
        let mut done = Vec::new();
        for step in steps {
            let mut results = Vec::new();
            let mut edit = |copy: &mut dyn EditedCopy| {
                results.extend(step.ops.iter().map(|op| apply(copy.edited(), header, op)));
                copy.n_allele()
            };
            // What `copy_record` refuses before it reads a field, it refuses
            // before the oracle reads one too.
            let refused = writer.copy_record_with(map, step.raw).err();
            let emitted = if let Some(refused) = refused {
                Some(Err(refused))
            } else if oracle {
                match crate::vcf::passthrough::oracle::copy(&mut writer, map, step.raw) {
                    Err(error) => Some(Err(error)),
                    Ok(mut copy) => {
                        let n_allele = edit(&mut copy);
                        step.emit.then(|| copy.emit().map(|()| n_allele))
                    }
                }
            } else {
                let mut copy = writer.copy_record_with(map, step.raw).unwrap();
                let n_allele = edit(&mut copy);
                step.emit.then(|| copy.emit().map(|()| n_allele))
            };
            // r[verify vcf_passthrough.error_position]
            // Every error of the transfer names the record; the oracle's
            // did not, so the two are compared past it.
            let text = |e: VcfError| {
                if !oracle {
                    assert_eq!(e.record_at(), Some(&step.raw.place()), "{e}");
                }
                e.without_record().to_string()
            };
            let ops = results.into_iter().map(|r| r.map_err(text)).collect();
            done.push(Done { ops, emitted: emitted.map(|r| r.map_err(text)) });
        }
        let mut index = Vec::new();
        if let Some(coordinates) = writer.finish().unwrap().1 {
            coordinates.write(&mut index).unwrap();
        }
        (done, out, index)
    }

    /// A copy the steps edit, whichever way it was made.
    trait EditedCopy {
        fn edited(&mut self) -> &mut dyn Edited;
        fn n_allele(&self) -> usize;
    }

    impl<S> EditedCopy for RecordEncoder<'_, S>
    where
        Self: Edited,
    {
        fn edited(&mut self) -> &mut dyn Edited {
            self
        }
        fn n_allele(&self) -> usize {
            InfoEncoder::n_allele(self)
        }
    }

    /// Copy `raw` through `map` into `format` with `ops`; `oracle`: by
    /// encoding it whole and editing that, as before the transfer.
    fn copy_with(
        map: &FieldMap,
        raw: &Raw,
        format: OutputFormat,
        ops: &[Op],
        oracle: bool,
    ) -> Outcome {
        let (mut done, out, index) =
            copy_steps(map, &[Step { raw, ops, emit: true }], format, oracle);
        let done = done.pop().unwrap();
        Outcome { ops: done.ops, written: done.emitted.unwrap().map(|n| (n, out, index)) }
    }

    /// Hold the transfer's outcome to the oracle's. The oracle reads the
    /// whole record before the first edit and fails there; the transfer
    /// reads it when it writes, so for a record the oracle cannot encode
    /// only the error has to be the same.
    #[track_caller]
    fn assert_same(got: &Outcome, oracle: &Outcome, context: &dyn std::fmt::Debug) {
        if oracle.ops.is_empty() && oracle.written.is_err() {
            assert_eq!(got.written, oracle.written, "{context:?}");
        } else {
            assert_eq!(got, oracle, "{context:?}");
        }
    }

    /// The allele count a copy of `raw` reports before it is emitted and
    /// the file and index it writes after the header, or the error's text;
    /// `oracle`: as before the transfer.
    fn copied(
        file: &VcfFile,
        raw: &Raw,
        format: OutputFormat,
        oracle: bool,
    ) -> Result<(usize, Vec<u8>, Vec<u8>), String> {
        let map = FieldMap::new(file, file.header()).unwrap();
        copy_with(&map, raw, format, &[], oracle).written
    }

    // ── Edits ───────────────────────────────────────────────────────────

    fn small_ints(tc: &TestCase) -> Vec<Option<i32>> {
        let n = tc.draw(gs::integers::<usize>().max_value(3));
        (0..n)
            .map(|_| {
                tc.draw(hegel::one_of!(
                    gs::integers::<i32>().min_value(-3).max_value(300).map(Some),
                    gs::sampled_from(vec![None, Some(70_000), Some(i32::MIN), Some(i32::MAX)]),
                ))
            })
            .collect()
    }

    fn small_floats(tc: &TestCase) -> Vec<Option<f32>> {
        let n = tc.draw(gs::integers::<usize>().max_value(3));
        let values = vec![None, Some(0.5), Some(-1.0), Some(1e-5), Some(f32::NAN), Some(3e38)];
        (0..n).map(|_| tc.draw(gs::sampled_from(values.clone()))).collect()
    }

    fn small_string(tc: &TestCase) -> String {
        let n = tc.draw(gs::integers::<usize>().max_value(4));
        let alphabet = vec!['a', 'Z', '0', ';', ':', ',', '=', '%', '\t', ' ', '.'];
        (0..n).map(|_| tc.draw(gs::sampled_from(alphabet.clone()))).collect()
    }

    fn small_genotype(tc: &TestCase) -> Genotype {
        let ploidy = tc.draw(gs::integers::<usize>().max_value(3));
        let allele = |tc: &TestCase| tc.draw(gs::optional(gs::integers::<u16>().max_value(3)));
        Genotype {
            alleles: (0..ploidy).map(|_| allele(tc)).collect(),
            phased: (1..ploidy).map(|_| tc.draw(gs::booleans())).collect(),
        }
    }

    /// The fields edits are drawn for, by the type each is declared with:
    /// a typed key encodes no other.
    struct Names {
        info_ints: Vec<&'static str>,
        info_floats: Vec<&'static str>,
        info_flags: Vec<&'static str>,
        info_strings: Vec<&'static str>,
        format_ints: Vec<&'static str>,
        format_floats: Vec<&'static str>,
        format_strings: Vec<&'static str>,
    }

    impl Names {
        /// The INFO and FORMAT fields `(ID, Number, Type)` declare.
        fn of(info: &[(&'static str, &str, &str)], format: &[(&'static str, &str, &str)]) -> Self {
            let typed = |fields: &[(&'static str, &str, &str)], typ: &str| {
                fields.iter().filter(|(id, _, t)| *t == typ && *id != "GT").map(|f| f.0).collect()
            };
            Self {
                info_ints: typed(info, "Integer"),
                info_floats: typed(info, "Float"),
                info_flags: typed(info, "Flag"),
                info_strings: typed(info, "String"),
                format_ints: typed(format, "Integer"),
                format_floats: typed(format, "Float"),
                format_strings: typed(format, "String"),
            }
        }
    }

    /// Up to five edits of a record of `n_samples` samples: encodes of
    /// every kind (some of which the encoder refuses, for a count or a
    /// reserved value), removals, and both of the same field in any order.
    fn ops(tc: &TestCase, n_samples: usize, names: &Names) -> Vec<Op> {
        let name =
            |tc: &TestCase, names: &[&'static str]| tc.draw(gs::sampled_from(names.to_vec()));
        let any = |tc: &TestCase, lists: [&Vec<&'static str>; 3]| {
            name(tc, &lists.into_iter().flatten().copied().collect::<Vec<_>>())
        };
        let n = tc.draw(gs::integers::<usize>().max_value(5));
        (0..n)
            .map(|_| match tc.draw(gs::integers::<u8>().max_value(11)) {
                0 | 1 => Op::InfoInts(name(tc, &names.info_ints), small_ints(tc)),
                2 => Op::InfoFloats(name(tc, &names.info_floats), small_floats(tc)),
                3 => Op::InfoFlag(name(tc, &names.info_flags)),
                4 => Op::InfoString(name(tc, &names.info_strings), small_string(tc)),
                5 => Op::RemoveInfo(any(
                    tc,
                    [&names.info_ints, &names.info_floats, &names.info_strings],
                )),
                6 => Op::RemoveInfo(name(tc, &names.info_flags)),
                7 => Op::Gt((0..n_samples).map(|_| small_genotype(tc)).collect()),
                8 => Op::FormatInts(
                    name(tc, &names.format_ints),
                    (0..n_samples).map(|_| small_ints(tc)).collect(),
                ),
                9 => Op::FormatFloats(
                    name(tc, &names.format_floats),
                    (0..n_samples).map(|_| small_floats(tc)).collect(),
                ),
                10 => Op::FormatStrings(
                    name(tc, &names.format_strings),
                    (0..n_samples).map(|_| small_string(tc)).collect(),
                ),
                _ => Op::RemoveFormat(any(
                    tc,
                    [&names.format_ints, &names.format_floats, &names.format_strings],
                )),
            })
            .collect()
    }

    /// Records whose edits touch what an edit can: fields the record's
    /// length depends on (END, SVLEN of a symbolic allele, the LEN of a
    /// gVCF block), `Number=A`, `R` and `G` fields, several identifiers,
    /// mixed ploidy, a record without FORMAT.
    fn edited_text() -> String {
        let header = HEADER.replace(
            "##contig=",
            "##INFO=<ID=END,Number=1,Type=Integer,Description=\"e\">\n\
             ##INFO=<ID=SVLEN,Number=A,Type=Integer,Description=\"s\">\n\
             ##FORMAT=<ID=GL,Number=G,Type=Float,Description=\"g\">\n\
             ##FORMAT=<ID=LEN,Number=1,Type=Integer,Description=\"l\">\n\
             ##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"p\">\n\
             ##contig=",
        );
        format!(
            "{header}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC
chr1\t10\t.\tA\tG\t30\tPASS\tDP=3;AF=0.5;DB;S1=a,b\tGT:DP:AD:FO:XS:GL\t0/1:3:1,2:0.5:ab:1,2,3\t1|1:.:.:.:.:.\t.:300:0,7:2:c:.
chr1\t20\trs2;rs3\tAC\tA,<DEL>\t.\tq10\tEND=120;SVLEN=.,-100;AF=0.25,.\tGT:XS\t0/2\t1:long\t./.
chr1\t30\t.\tT\t<*>\t1.5\t.\tEND=40\tGT:LEN:DP\t0/0:11:1\t.:.:.\t0:5:-5
chr1\t40\t.\tG\t.\t.\tPASS\t.
chr1\t50\t.\tG\tT\t.\tPASS\tFA=1,.,3;DP=.\tPS:GT\t7:0|1\t.:1\t9
"
        )
    }

    /// The fields of [`edited_text`]'s header; GT is removed like any.
    fn edited_names() -> Names {
        let mut names = Names::of(
            &[
                ("DP", "1", "Integer"),
                ("END", "1", "Integer"),
                ("SVLEN", "A", "Integer"),
                ("AF", "A", "Float"),
                ("FA", ".", "Float"),
                ("DB", "0", "Flag"),
                ("S1", ".", "String"),
            ],
            &[
                ("DP", "1", "Integer"),
                ("AD", "R", "Integer"),
                ("LEN", "1", "Integer"),
                ("PS", "1", "Integer"),
                ("FO", ".", "Float"),
                ("GL", "G", "Float"),
                ("XS", "1", "String"),
            ],
        );
        names.format_strings.push("GT");
        names
    }

    /// [`edited_text`]'s header with INFO NEW before DP and FORMAT NF
    /// before DP, for an output that declares fields the input does not:
    /// every field after them takes another dictionary index.
    fn added_header() -> VcfFile {
        let text = edited_text();
        let (header, _) = split_header(&text);
        text_file(
            &header
                .replace(
                    "##INFO=<ID=DP,",
                    "##INFO=<ID=NEW,Number=1,Type=Integer,Description=\"n\">\n##INFO=<ID=DP,",
                )
                .replace(
                    "##FORMAT=<ID=DP,",
                    "##FORMAT=<ID=NF,Number=.,Type=Float,Description=\"n\">\n##FORMAT=<ID=DP,",
                ),
        )
    }

    /// Hold what became of each record of the transfer's copy to the
    /// oracle's, and the files they wrote. The oracle reads a whole record
    /// before the first edit and fails there; the transfer reads it when it
    /// writes, so for a record the oracle cannot encode only an emitted
    /// copy's error has to be the same.
    #[track_caller]
    fn assert_same_steps(
        steps: &[Step<'_>],
        got: &(Vec<Done>, Vec<u8>, Vec<u8>),
        oracle: &(Vec<Done>, Vec<u8>, Vec<u8>),
        context: &dyn std::fmt::Debug,
    ) {
        for ((step, got), oracle) in steps.iter().zip(&got.0).zip(&oracle.0) {
            if oracle.ops.is_empty() && matches!(oracle.emitted, Some(Err(_))) {
                if step.emit {
                    assert_eq!(got.emitted, oracle.emitted, "{context:?}");
                }
            } else {
                assert_eq!(got, oracle, "{context:?}");
            }
        }
        assert_eq!((&got.1, &got.2), (&oracle.1, &oracle.2), "{context:?}");
    }

    // r[verify vcf_passthrough.edit+4]
    // r[verify vcf_passthrough.edit.remove+2]
    // r[verify vcf_passthrough.edit.emit]
    // r[verify vcf_passthrough.transfer+3]
    /// Any sequence of edits (encode, encode again, remove, remove and
    /// encode again, a new genotype, fields counted by `A`, `R` and `G`,
    /// the fields a record's length depends on) of stored records, VCF
    /// text or BCF, copied in turn through one writer, some dropped
    /// without `emit`, under a map that keeps every field, one that drops
    /// some, or one to an output that declares fields the input does not,
    /// gives what the same edits of the records encoded whole gave: every
    /// edit's result, the records' bytes in every format, and the index.
    #[hegel::test(test_cases = crate::pinned::cases(400))]
    fn edits_of_a_stored_record_are_edits_of_the_encoded_one(tc: TestCase) {
        let text = edited_text();
        let file = if tc.draw(gs::booleans()) { text_file(&text) } else { bcf_of(&text) };
        let added = added_header();
        let mut b = if tc.draw(gs::booleans()) {
            added.header().to_builder()
        } else {
            file.header().to_builder()
        };
        if tc.draw(gs::booleans()) {
            b.remove_filter("q10");
            b.remove_info("AF");
            b.remove_info("END");
            b.remove_format("AD");
            b.remove_format("GT");
        }
        let map = FieldMap::new(&file, &b.build().unwrap()).unwrap();
        let records = records(&file);
        let mut names = edited_names();
        names.info_ints.push("NEW");
        names.format_floats.push("NF");
        // Records in file order, which an index takes, and at least one.
        let chosen: Vec<&Raw> = records.iter().filter(|_| tc.draw(gs::booleans())).collect();
        let chosen = if chosen.is_empty() {
            vec![&records[tc.draw(gs::integers::<usize>().max_value(records.len() - 1))]]
        } else {
            chosen
        };
        let edits: Vec<(Vec<Op>, bool)> = chosen
            .iter()
            .map(|_| (ops(&tc, 3, &names), tc.draw(gs::integers::<u8>().max_value(3)) > 0))
            .collect();
        let steps: Vec<Step<'_>> = chosen
            .iter()
            .zip(&edits)
            .map(|(raw, (ops, emit))| Step { raw, ops, emit: *emit })
            .collect();
        for format in FORMATS {
            let context = || {
                let records: Vec<String> =
                    steps.iter().map(|s| s.raw.raw_bytes().escape_ascii().to_string()).collect();
                (format, records, &edits)
            };
            assert_same_steps(
                &steps,
                &copy_steps(&map, &steps, format, false),
                &copy_steps(&map, &steps, format, true),
                &context(),
            );
        }
    }

    fn bcftools() -> bool {
        std::process::Command::new("bcftools").arg("--version").output().is_ok()
    }

    /// `text` as the inputs a copy reads: the VCF text itself, seqair's
    /// BCF of it and, where there is one, bcftools', which fills and pads
    /// as htslib does.
    fn inputs(text: &str) -> Vec<VcfFile> {
        let mut files = vec![text_file(text), bcf_of(text)];
        if bcftools() {
            let dir = tempfile::tempdir().unwrap();
            let (vcf, bcf) = (dir.path().join("in.vcf"), dir.path().join("in.bcf"));
            std::fs::write(&vcf, text).unwrap();
            let made = std::process::Command::new("bcftools")
                .args(["view", "--no-version", "-Ob", "-o"])
                .args([&bcf, &vcf])
                .output()
                .unwrap();
            assert!(made.status.success(), "{}", String::from_utf8_lossy(&made.stderr));
            files.push(VcfFile::from_bytes(std::fs::read(&bcf).unwrap(), None).unwrap());
        }
        files
    }

    /// Generated records, as VCF text and as BCF, under a map that keeps
    /// everything or one that drops fields and a filter, with and without
    /// edits, are written to `format` byte for byte as they were before
    /// the transfer, index entry included.
    fn generated_records_are_written_as_before(tc: &TestCase, format: OutputFormat) {
        use vcf_text::{FORMAT, INFO};
        let text = vcf_text::vcf_text(tc);
        let info: Vec<&'static str> = INFO.iter().map(|(id, ..)| *id).collect();
        let formats: Vec<&'static str> = FORMAT.iter().map(|(id, ..)| *id).collect();
        let names = Names::of(&INFO, &FORMAT);
        for file in inputs(&text) {
            let mut b = file.header().to_builder();
            if tc.draw(gs::booleans()) {
                b.remove_filter("q10");
            }
            for id in &info {
                if tc.draw(gs::integers::<u8>().max_value(3)) == 0 {
                    b.remove_info(id);
                }
            }
            for id in &formats {
                if tc.draw(gs::integers::<u8>().max_value(3)) == 0 {
                    b.remove_format(id);
                }
            }
            let map = FieldMap::new(&file, &b.build().unwrap()).unwrap();
            let n_samples = file.header().samples().len();
            for raw in records(&file) {
                let edits =
                    if tc.draw(gs::booleans()) { ops(tc, n_samples, &names) } else { Vec::new() };
                assert_same(
                    &copy_with(&map, &raw, format, &edits, false),
                    &copy_with(&map, &raw, format, &edits, true),
                    &(format, &text, &edits),
                );
            }
        }
    }

    // r[verify vcf_passthrough.transfer+3]
    // r[verify vcf_passthrough.copy.encoder+3]
    // r[verify vcf_passthrough.plan+2]
    // r[verify vcf_passthrough.edit+4]
    #[hegel::test(test_cases = crate::pinned::cases(60))]
    fn generated_records_to_vcf_are_written_as_before(tc: TestCase) {
        generated_records_are_written_as_before(&tc, OutputFormat::Vcf);
    }

    // r[verify vcf_passthrough.transfer+3]
    // r[verify vcf_passthrough.copy.encoder+3]
    #[hegel::test(test_cases = crate::pinned::cases(60))]
    fn generated_records_to_bgzf_vcf_are_written_as_before(tc: TestCase) {
        generated_records_are_written_as_before(&tc, OutputFormat::VcfGz);
    }

    // r[verify vcf_passthrough.transfer+3]
    // r[verify vcf_passthrough.copy.encoder+3]
    #[hegel::test(test_cases = crate::pinned::cases(60))]
    fn generated_records_to_bcf_are_written_as_before(tc: TestCase) {
        generated_records_are_written_as_before(&tc, OutputFormat::Bcf);
    }

    fn add_u32(bytes: &mut [u8], at: usize, by: usize) {
        let v =
            u32::from_le_bytes(bytes[at..at + 4].try_into().unwrap()) + u32::try_from(by).unwrap();
        bytes[at..at + 4].copy_from_slice(&v.to_le_bytes());
    }

    /// Where a well-formed record's first INFO field starts and its shared
    /// section ends.
    fn info_span(bytes: &[u8]) -> (usize, usize) {
        let n_allele = usize::from(u16::from_le_bytes([bytes[26], bytes[27]]));
        let mut at = 32;
        // ID, the alleles, FILTER.
        for _ in 0..n_allele + 2 {
            at += TypedValue::parse(&bytes[at..]).unwrap().1;
        }
        (at, 8 + u32::from_le_bytes(bytes[..4].try_into().unwrap()) as usize)
    }

    /// The record with its first INFO field once more at the end of INFO;
    /// `None` without INFO fields.
    fn repeat_info(bytes: &[u8]) -> Option<Vec<u8>> {
        let (start, end) = info_span(bytes);
        let n_info = u16::from_le_bytes([bytes[24], bytes[25]]);
        if n_info == 0 {
            return None;
        }
        let key = read_typed_int(&bytes[start..]).unwrap().1;
        let len = key + TypedValue::parse(&bytes[start + key..]).unwrap().1;
        let mut out = bytes.to_vec();
        out.splice(end..end, bytes[start..start + len].iter().copied());
        add_u32(&mut out, 0, len);
        out[24..26].copy_from_slice(&(n_info + 1).to_le_bytes());
        Some(out)
    }

    /// The record with its first FORMAT field once more at the end; `None`
    /// without FORMAT fields.
    fn repeat_format(bytes: &[u8], n_samples: usize) -> Option<Vec<u8>> {
        let (_, start) = info_span(bytes);
        if bytes[31] == 0 || bytes[31] == u8::MAX {
            return None;
        }
        let key = read_typed_int(&bytes[start..]).unwrap().1;
        let len = key + TypedValue::parse_column(&bytes[start + key..], n_samples).unwrap().1;
        let mut out = bytes.to_vec();
        out.extend_from_slice(&bytes[start..start + len]);
        add_u32(&mut out, 4, len);
        out[31] += 1;
        Some(out)
    }

    /// The record with `key` as an `int32` for its first INFO (or FORMAT)
    /// field's key; `None` without such fields.
    fn with_key(bytes: &[u8], format: bool, key: i32) -> Option<Vec<u8>> {
        let (info, indiv) = info_span(bytes);
        let (at, n) = if format {
            (indiv, usize::from(bytes[31]))
        } else {
            (info, usize::from(u16::from_le_bytes([bytes[24], bytes[25]])))
        };
        if n == 0 {
            return None;
        }
        let old = read_typed_int(&bytes[at..]).unwrap().1;
        let mut out = bytes.to_vec();
        out.splice(at..at + old, [0x13].into_iter().chain(key.to_le_bytes()));
        add_u32(&mut out, if format { 4 } else { 0 }, 5 - old);
        Some(out)
    }

    // r[verify vcf_passthrough.transfer+3]
    // r[verify vcf_passthrough.transfer.validation+3]
    /// A record damaged anywhere (bytes overwritten, counts and lengths
    /// changed, a field held twice, a key of any size, cut short), of a
    /// file with one sample, with three or with none, is written exactly as
    /// re-encoding writes it, or refused with the error re-encoding
    /// reports: the walk never writes a record it should have left.
    #[hegel::test(test_cases = crate::pinned::cases(400))]
    fn a_damaged_record_is_written_or_refused_as_reencoding_does(tc: TestCase) {
        let file = match tc.draw(gs::integers::<u8>().max_value(2)) {
            0 => file(),
            1 => sites_only(),
            _ => three_samples(),
        };
        let n_samples = file.header().samples().len();
        let records = records(&file);
        let raw = &records[tc.draw(gs::integers::<usize>().max_value(records.len() - 1))];
        let mut bytes = raw.raw_bytes().to_vec();
        let repeated = match tc.draw(gs::integers::<u8>().max_value(7)) {
            0 => repeat_info(&bytes),
            1 => repeat_format(&bytes, n_samples),
            2 => with_key(&bytes, tc.draw(gs::booleans()), tc.draw(gs::integers::<i32>())),
            _ => None,
        };
        bytes = repeated.unwrap_or(bytes);
        let last = bytes.len() - 1;
        for _ in 0..tc.draw(gs::integers::<usize>().max_value(3)) {
            let at = tc.draw(gs::integers::<usize>().max_value(last));
            bytes[at] = tc.draw(hegel::one_of!(
                gs::integers::<u8>(),
                // Descriptors of every type, and the values a reader treats specially.
                gs::sampled_from(vec![0x00, 0x11, 0x12, 0x13, 0x15, 0x17, 0x1f, 0x80, 0x81, 0xff]),
            ));
        }
        if tc.draw(gs::integers::<u8>().max_value(4)) == 0 {
            // POS: the telomere, or the last position.
            let pos = tc.draw(gs::sampled_from(vec![-1i32, -2, i32::MAX]));
            bytes[12..16].copy_from_slice(&pos.to_le_bytes());
        }
        if tc.draw(gs::integers::<u8>().max_value(4)) == 0 {
            // n_allele, n_sample and n_fmt: counts the header or the bytes contradict.
            let at = tc.draw(gs::sampled_from(vec![26usize, 28, 31]));
            bytes[at] = tc.draw(gs::integers::<u8>().max_value(3));
        }
        if tc.draw(gs::integers::<u8>().max_value(4)) == 0 {
            // Cut the individual section short, with `l_indiv` to match or not.
            let cut = tc.draw(gs::integers::<usize>().max_value(8).min_value(1)).min(last);
            bytes.truncate(bytes.len() - cut);
        }
        let damaged = with_bytes(raw, &bytes);
        for format in FORMATS {
            assert_eq!(
                copied(&file, &damaged, format, false),
                copied(&file, &damaged, format, true),
                "{format:?}: {bytes:?}"
            );
        }
    }

    // r[verify vcf_passthrough.transfer+3]
    /// A sites-only file's record that claims FORMAT fields for a sample is
    /// refused by the transfer as by re-encoding.
    #[test]
    fn a_sample_count_the_header_contradicts_is_refused() {
        let file = sites_only();
        let raw = &records(&file)[0];
        let mut bytes = raw.raw_bytes().to_vec();
        (bytes[28], bytes[31]) = (1, 1);
        let damaged = with_bytes(raw, &bytes);
        for format in FORMATS {
            let transferred = copied(&file, &damaged, format, false);
            assert!(transferred.is_err(), "{format:?}");
            assert_eq!(transferred, copied(&file, &damaged, format, true), "{format:?}");
        }
    }

    // r[verify io.fuzz.alloc_limits]
    /// Whatever key a record names, in INFO or FORMAT, the set of keys the
    /// walk has met stays as small as the map's tables: a record cannot make
    /// the writer allocate (and clear, for every record after it) by its
    /// key's size.
    #[hegel::test]
    fn no_key_sizes_the_set_of_keys_met(tc: TestCase) {
        let file = if tc.draw(gs::booleans()) { file() } else { three_samples() };
        let records = records(&file);
        let raw = &records[tc.draw(gs::integers::<usize>().max_value(records.len() - 1))];
        let key = tc.draw(hegel::one_of!(
            gs::integers::<i32>().min_value(0),
            gs::integers::<i32>().min_value(i32::MAX - 64),
        ));
        let Some(bytes) = with_key(raw.raw_bytes(), tc.draw(gs::booleans()), key) else { return };
        let format = tc.draw(gs::sampled_from(FORMATS.to_vec()));
        let mut writer = Writer::new(Vec::new(), format).write_header(file.header()).unwrap();
        // Refused or written: either way the key was read.
        if let Err(error) = writer.copy_record(&with_bytes(raw, &bytes)).unwrap().emit() {
            assert!(matches!(error, crate::vcf::VcfError::Read(_)), "{error}");
        }
        let pending = &writer.record.pending;
        let plan = pending.map.as_ref().unwrap().plan();
        // The set grows by 64 ids to hold the largest it was given, and
        // the largest the plan knows is its last.
        let ids = plan.info.len().max(plan.format.len());
        assert!(
            pending.seen.capacity() <= ids.div_ceil(64) * 64,
            "{} for {ids} ids",
            pending.seen.capacity()
        );
    }

    // r[verify vcf_passthrough.transfer+3]
    /// The test files' records are all written.
    #[test]
    fn plain_records_are_written() {
        let files = [
            file(),
            three_samples(),
            text_file(&rastair_text()),
            text_file(&sites_only_text()),
            text_file(&three_samples_text()),
        ];
        for (file, format) in files.iter().flat_map(|file| FORMATS.map(|format| (file, format))) {
            let records = records(file);
            let mut out = Vec::new();
            let mut writer = Writer::new(&mut out, format).write_header(file.header()).unwrap();
            for raw in &records {
                writer.copy_record(raw).unwrap().emit().unwrap();
            }
            writer.finish().unwrap();
        }
    }

    // r[verify vcf_passthrough.transfer+3]
    // r[verify vcf_passthrough.transfer.validation+3]
    /// A VCF line damaged anywhere (bytes overwritten, inserted or removed;
    /// an INFO field held twice, a sample with a field too many or a sample
    /// column too few, POS 0), read back by the reader, is written exactly
    /// as re-encoding writes it, or refused with the error it reports.
    #[hegel::test(test_cases = crate::pinned::cases(400))]
    fn a_damaged_line_is_written_or_refused_as_reencoding_does(tc: TestCase) {
        let text = match tc.draw(gs::integers::<u8>().max_value(2)) {
            0 => rastair_text(),
            1 => sites_only_text(),
            _ => three_samples_text(),
        };
        let (header, lines) = split_header(&text);
        let mut line =
            lines[tc.draw(gs::integers::<usize>().max_value(lines.len() - 1))].as_bytes().to_vec();
        match tc.draw(gs::integers::<u8>().max_value(9)) {
            0 => {
                // The first INFO field once more.
                let info = line.split(|&b| b == b'\t').nth(7).unwrap().to_vec();
                let first = info.split(|&b| b == b';').next().unwrap().to_vec();
                let at = line.windows(info.len()).position(|w| w == info).unwrap() + info.len();
                line.splice(at..at, b";".iter().copied().chain(first));
            }
            1 => line.extend_from_slice(b":1"),
            2 => {
                let last = line.iter().rposition(|&b| b == b'\t').unwrap();
                line.truncate(last);
            }
            3 => {
                let tab = line.iter().position(|&b| b == b'\t').unwrap();
                let end = tab + 1 + line[tab + 1..].iter().position(|&b| b == b'\t').unwrap();
                line.splice(tab + 1..end, *b"0");
            }
            _ => {}
        }
        // What structures a line, what a number is made of, and what is no text at all.
        let special = b"\t;:,=.|/+-0123456789eEnaifN%<>* \n\r\0\xff\xc3".to_vec();
        for _ in 0..tc.draw(gs::integers::<usize>().max_value(3)) {
            let at = tc.draw(gs::integers::<usize>().max_value(line.len() - 1));
            let byte =
                tc.draw(hegel::one_of!(gs::integers::<u8>(), gs::sampled_from(special.clone())));
            match tc.draw(gs::integers::<u8>().max_value(2)) {
                0 => line[at] = byte,
                1 => line.insert(at, byte),
                _ if line.len() > 1 => drop(line.remove(at)),
                _ => {}
            }
        }
        let mut bytes = header.as_bytes().to_vec();
        bytes.extend_from_slice(&line);
        bytes.push(b'\n');
        // The reader decides what the bytes are: no file, no record, or several.
        let Ok(file) = VcfFile::from_bytes(bytes, None) else { return };
        let Ok(reader) = file.reader::<Raw>().open() else { return };
        let Ok(records) = reader.into_iter().collect::<Result<Vec<Raw>, _>>() else { return };
        for (raw, format) in records.iter().flat_map(|raw| FORMATS.map(|format| (raw, format))) {
            assert_eq!(
                copied(&file, raw, format, false),
                copied(&file, raw, format, true),
                "{format:?}: {:?}",
                line.escape_ascii().to_string()
            );
        }
    }

    // r[verify vcf_passthrough.transfer+3]
    // r[verify vcf_passthrough.copy.encoder+3]
    /// Numbers a VCF file may spell in many ways (a sign, leading zeros, an
    /// exponent, no digit before or after the point, infinities, NaN, what
    /// overflows or underflows a float, what is no number, an integer BCF
    /// reserves) are written by the transfer as re-encoding writes them.
    #[hegel::test(test_cases = crate::pinned::cases(300))]
    fn numbers_however_spelled_are_written_alike(tc: TestCase) {
        // What reads as a number (`.`: missing), and what does not or is
        // left to re-encoding; mostly the former, so that most records are
        // transferred.
        let ints = (
            vec!["0", "+5", "-0", "007", "-12", "2147483647", "-2147483640", ".", "+000"],
            vec!["2147483648", "-2147483648", "-2147483641", "99999999999", "1.5", "", "+", " 1"],
        );
        let floats = (
            vec![
                "0.10",
                "1E3",
                ".5",
                "5.",
                "-0.0",
                "+1.25",
                "inf",
                "-Infinity",
                "INF",
                "nan",
                "-NaN",
                "1e-50",
                "1e50",
                "1.17549435e-38",
                "3.4028235e38",
                "7",
                ".",
                "1e-40",
            ],
            vec!["0x10", "1_0", "", "1e", "--1", "1,"],
        );
        let token = |tc: &TestCase, (valid, invalid): &(Vec<&'static str>, Vec<&'static str>)| {
            let tokens =
                if tc.draw(gs::integers::<u8>().max_value(39)) == 0 { invalid } else { valid };
            tc.draw(gs::sampled_from(tokens.clone()))
        };
        let list = |tc: &TestCase, tokens: &(Vec<&'static str>, Vec<&'static str>)| {
            let n = tc.draw(gs::integers::<usize>().min_value(1).max_value(3));
            (0..n).map(|_| token(tc, tokens)).collect::<Vec<_>>().join(",")
        };
        let sample = |tc: &TestCase| {
            format!("0/1:{}:{}:{}", list(tc, &ints), list(tc, &ints), list(tc, &floats))
        };
        let text = format!(
            "{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n\
             chr1\t10\t.\tA\tG\t{}\tPASS\tDP={};FA={}\tGT:DP:AD:FO\t{}\t{}\t{}\n",
            token(&tc, &floats),
            list(&tc, &ints),
            list(&tc, &floats),
            sample(&tc),
            sample(&tc),
            sample(&tc),
        );
        let file = text_file(&text);
        let Ok(reader) = file.reader::<Raw>().open() else { return };
        let Ok(records) = reader.into_iter().collect::<Result<Vec<Raw>, _>>() else { return };
        for (raw, format) in records.iter().flat_map(|raw| FORMATS.map(|format| (raw, format))) {
            assert_eq!(
                copied(&file, raw, format, false),
                copied(&file, raw, format, true),
                "{format:?}\n{text}"
            );
        }
    }

    // r[verify vcf_passthrough.transfer+3]
    /// The FORMAT column a writer resolved last is resolved again for
    /// another map: two inputs that number the same keys differently,
    /// copied in turn through one writer.
    #[test]
    fn a_resolved_format_column_is_not_kept_across_maps() {
        let record = "chr1\t10\t.\tA\tG\t.\tPASS\t.\tDP:XS\t7:ab\t.:c\n";
        let columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n";
        let one = text_file(&format!("{HEADER}{columns}{record}"));
        // XS before DP: the two take each other's dictionary index.
        let swapped = HEADER
            .replace("##FORMAT=<ID=DP,Number=1,Type=Integer,", "##FORMAT=<ID=tmp,")
            .replace(
                "##FORMAT=<ID=XS,Number=1,Type=String,",
                "##FORMAT=<ID=DP,Number=1,Type=Integer,",
            )
            .replace("##FORMAT=<ID=tmp,", "##FORMAT=<ID=XS,Number=1,Type=String,");
        let other = text_file(&format!("{swapped}{columns}{record}"));
        assert_ne!(one.header().string_map().get("XS"), other.header().string_map().get("XS"));
        let maps = [
            crate::vcf::FieldMap::new(&one, one.header()).unwrap(),
            crate::vcf::FieldMap::new(&other, one.header()).unwrap(),
        ];
        let (first, second) = (&records(&one)[0], &records(&other)[0]);
        for format in FORMATS {
            for (map, raw) in [(&maps[0], first), (&maps[1], second)] {
                let (got, oracle) = (
                    copy_with(map, raw, format, &[], false),
                    copy_with(map, raw, format, &[], true),
                );
                assert_same(&got, &oracle, &format);
            }
            // One writer, the maps in turn: each resolves the column anew.
            let mut out = Vec::new();
            let mut writer = Writer::new(&mut out, format).write_header(one.header()).unwrap();
            for (map, raw) in [(&maps[0], first), (&maps[1], second), (&maps[0], first)] {
                writer.copy_record_with(map, raw).unwrap().emit().unwrap();
            }
            writer.finish().unwrap();
            let lines =
                |bytes: &[u8]| VcfFile::from_bytes(bytes.to_vec(), None).map(|f| records(&f));
            let written = lines(&out).unwrap();
            assert_eq!(written[0].raw_bytes(), written[1].raw_bytes(), "{format:?}");
            assert_eq!(written[0].raw_bytes(), written[2].raw_bytes(), "{format:?}");
        }
    }

    // r[verify vcf_passthrough.field_map.contigs]
    // r[verify vcf_passthrough.transfer+3]
    /// A VCF text record on a contig its own header does not declare is
    /// written under the output's contig of that name, as it always was.
    #[test]
    fn a_contig_only_the_output_declares_is_found_by_name() {
        let (header, lines) = {
            let text = three_samples_text();
            let (header, lines) = split_header(&text);
            (header.to_owned(), lines.join("\n") + "\n")
        };
        let undeclared = header.replace("##contig=<ID=chr1,length=100000>\n", "");
        let file = text_file(&format!("{undeclared}{lines}"));
        let output = text_file(&header);
        let map = FieldMap::new(&file, output.header()).unwrap();
        for (raw, format) in records(&file).iter().flat_map(|raw| FORMATS.map(|f| (raw, f))) {
            let got = copy_with(&map, raw, format, &[], false);
            assert!(got.written.is_ok(), "{:?}", got.written);
            assert_same(&got, &copy_with(&map, raw, format, &[], true), &format);
        }
    }

    /// A BCF record whose shared section is shorter than its fixed fields
    /// is refused with the section's length.
    #[test]
    fn a_short_shared_section_is_reported_with_its_length() {
        let file = file();
        let raw = &records(&file)[0];
        let mut bytes = 20u32.to_le_bytes().to_vec();
        bytes.extend_from_slice(&0u32.to_le_bytes());
        bytes.extend_from_slice(&raw.raw_bytes()[8..28]);
        let short = with_bytes(raw, &bytes);
        let mut writer =
            Writer::new(Vec::new(), OutputFormat::Vcf).write_header(file.header()).unwrap();
        let error = format!("{:?}", writer.copy_record(&short).err().unwrap());
        assert!(error.contains("SharedTooShort { len: 20 }"), "{error}");
    }

    // r[verify vcf_values.text_numbers+2]
    /// A VCF text integer in BCF's reserved band, in an INFO field the
    /// output removed, is warned of with the field's name, as a reader
    /// warns of it.
    #[test]
    fn a_reserved_integer_of_a_removed_field_is_warned_of_by_name() {
        use crate::vcf::reader::rlen::tests::Warnings;
        let header = HEADER.replace(
            "##contig=",
            "##INFO=<ID=XI,Number=1,Type=Integer,Description=\"x\">\n##contig=",
        );
        let text = format!(
            "{header}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             chr1\t10\t.\tA\tG\t.\tPASS\tDP=1;XI=-2147483648\n"
        );
        for format in FORMATS {
            // A new file: the warning is logged once per file.
            let file = text_file(&text);
            let mut b = file.header().to_builder();
            b.remove_info("XI");
            let map = FieldMap::new(&file, &b.build().unwrap()).unwrap();
            let raw = &records(&file)[0];
            let warnings = std::sync::Arc::new(Warnings::default());
            let written = tracing::subscriber::with_default(warnings.clone(), || {
                copy_with(&map, raw, format, &[], false).written
            });
            assert!(written.is_ok(), "{written:?}");
            let warnings = warnings.0.lock().unwrap();
            assert_eq!(warnings.len(), 1, "{warnings:?}");
            assert!(warnings[0].contains("field=\"XI\""), "{warnings:?}");
        }
    }

    // r[verify record_encoder.format_count_limit]
    /// A field encoded again fits without reading the stored record, also
    /// where the count is near the limit and the record cannot be read.
    #[test]
    fn a_field_encoded_again_near_the_limit_reads_nothing() {
        use std::fmt::Write as _;
        let mut declared = String::new();
        for i in 1..=255 {
            writeln!(declared, "##FORMAT=<ID=F{i},Number=1,Type=Integer,Description=\"f\">")
                .unwrap();
        }
        let keys: Vec<String> = (1..=254).map(|i| format!("F{i}")).collect();
        let values = vec!["1"; 254].join(":");
        let text = format!(
            "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=100>\n{declared}\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\n\
             chr1\t10\t.\tA\tG\tabc\tPASS\t.\t{}\t{values}\n",
            keys.join(":")
        );
        let file = text_file(&text);
        let map = FieldMap::new(&file, file.header()).unwrap();
        let raw = &records(&file)[0];
        let new = Op::FormatInts("F255", vec![vec![Some(2)]]);
        let got = copy_with(&map, raw, OutputFormat::Vcf, &[new.clone(), new], false);
        assert_eq!(got.ops, [Ok(false), Ok(false)], "{got:?}");
        assert!(got.written.is_err(), "{got:?}");
    }

    // r[verify record_encoder.format_count_limit]
    // r[verify vcf_passthrough.edit+4]
    /// A VCF line of 256 FORMAT fields the output keeps is refused, as
    /// encoding it whole refused it, whatever the edits remove: it is
    /// never written.
    #[test]
    fn a_line_of_256_format_fields_is_refused_whatever_the_edits_remove() {
        use std::fmt::Write as _;
        let mut declared = String::new();
        for i in 1..=256 {
            writeln!(declared, "##FORMAT=<ID=F{i},Number=1,Type=Integer,Description=\"f\">")
                .unwrap();
        }
        let keys: Vec<String> = (1..=256).map(|i| format!("F{i}")).collect();
        let values = vec!["1"; 256].join(":");
        let text = format!(
            "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=100>\n{declared}\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\n\
             chr1\t10\t.\tA\tG\t.\tPASS\t.\t{}\t{values}\n",
            keys.join(":")
        );
        let file = text_file(&text);
        let map = FieldMap::new(&file, file.header()).unwrap();
        let raw = &records(&file)[0];
        for ops in [vec![], vec![Op::RemoveFormat("F1")], vec![Op::RemoveFormat("F256")]] {
            for format in FORMATS {
                let got = copy_with(&map, raw, format, &ops, false);
                let error = got.written.as_ref().unwrap_err();
                assert!(error.contains("n_fmt value 256"), "{error}");
                assert_same(&got, &copy_with(&map, raw, format, &ops, true), &(format, &ops));
            }
        }
    }

    // r[verify record_encoder.format_count_limit]
    // r[verify vcf_passthrough.edit+4]
    /// A record of 255 FORMAT fields refuses the encode of a 256th, and is
    /// then written as it was, as an edit of the record encoded whole was;
    /// with one of them removed, the new field fits and the next does not.
    #[test]
    fn a_256th_format_field_fails_its_encode_and_the_record_is_written() {
        use std::fmt::Write as _;
        let mut declared = String::new();
        for i in 1..=257 {
            writeln!(declared, "##FORMAT=<ID=F{i},Number=1,Type=Integer,Description=\"f\">")
                .unwrap();
        }
        let keys: Vec<String> = (1..=255).map(|i| format!("F{i}")).collect();
        let values = vec!["1"; 255].join(":");
        let text = format!(
            "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=100>\n{declared}\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\n\
             chr1\t10\t.\tA\tG\t.\tPASS\t.\t{}\t{values}\n",
            keys.join(":")
        );
        let new = |name: &'static str| Op::FormatInts(name, vec![vec![Some(2)]]);
        for file in [text_file(&text), bcf_of(&text)] {
            let map = FieldMap::new(&file, file.header()).unwrap();
            let raw = &records(&file)[0];
            for format in FORMATS {
                let unedited = copy_with(&map, raw, format, &[], false);
                let got = copy_with(&map, raw, format, &[new("F256")], false);
                assert!(got.ops[0].as_ref().unwrap_err().contains("n_fmt"), "{got:?}");
                assert_eq!(got.written, unedited.written, "{format:?}");
                let oracle = copy_with(&map, raw, format, &[new("F256")], true);
                assert_same(&got, &oracle, &format);

                let ops = [Op::RemoveFormat("F1"), new("F256"), new("F257"), new("F7")];
                let got = copy_with(&map, raw, format, &ops, false);
                assert!(got.ops[1].is_ok() && got.ops[2].is_err() && got.ops[3].is_ok(), "{got:?}");
                assert_same(&got, &copy_with(&map, raw, format, &ops, true), &format);
            }
        }
    }

    // r[verify vcf_passthrough.edit.remove+2]
    /// A removal reads the site columns too: a VCF line whose QUAL is not a
    /// number fails `remove_info` with the error `emit` reports.
    #[test]
    fn a_removal_reads_the_site_columns() {
        let text = format!(
            "{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             chr1\t10\t.\tA\tG\tabc\tPASS\tDP=3\n"
        );
        let file = text_file(&text);
        let map = FieldMap::new(&file, file.header()).unwrap();
        let raw = &records(&file)[0];
        let got = copy_with(&map, raw, OutputFormat::Vcf, &[Op::RemoveInfo("DP")], false);
        let emitted = copy_with(&map, raw, OutputFormat::Vcf, &[], false).written.unwrap_err();
        assert_eq!(got.ops, [Err(emitted.clone())]);
        assert_eq!(got.written.unwrap_err(), emitted);
    }

    // r[verify vcf_passthrough.edit.lazy+3]
    /// A stored record whose INFO cannot be read takes an edit, which
    /// reads none of it, and fails `emit`; a removal, which looks for its
    /// field among the stored ones, fails as `emit` does. Nothing of the
    /// record is written.
    #[test]
    fn a_record_that_cannot_be_read_fails_where_it_is_read() {
        let file = file();
        let raw = &records(&file)[0];
        let mut bytes = raw.raw_bytes().to_vec();
        // One INFO field more than the shared section holds.
        let n_info = u16::from_le_bytes([bytes[24], bytes[25]]) + 1;
        bytes[24..26].copy_from_slice(&n_info.to_le_bytes());
        let damaged = with_bytes(raw, &bytes);
        let dp: InfoInt = file.header().info_key("DP").unwrap();
        let mq0: InfoInt = file.header().info_key("MQ0").unwrap();

        let mut out = Vec::new();
        let mut writer =
            Writer::new(&mut out, OutputFormat::Vcf).write_header(file.header()).unwrap();
        let mut copy = writer.copy_record(&damaged).unwrap();
        dp.encode(&mut copy, 1).unwrap();
        let removal = copy.remove_info(&mq0).unwrap_err().to_string();
        assert_eq!(copy.emit().unwrap_err().to_string(), removal);
        // The writer is still good for the next record.
        writer.copy_record(raw).unwrap().emit().unwrap();
        writer.finish().unwrap();
        let text = String::from_utf8(out).unwrap();
        let lines: Vec<&str> = text.lines().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(lines.len(), 1, "{text}");
        assert!(lines[0].starts_with("chr1\t10009\t.\tA\t.\t99\tPASS\tAD=136;"), "{text}");
    }

    /// A record of two samples as another writer may store it, which this
    /// one's typed keys would not: floats of any bit pattern but the
    /// reserved ones, and strings holding the bytes that structure a VCF
    /// line, or a NUL.
    struct Crafted<'a> {
        qual: Option<f32>,
        info_floats: &'a [Option<f32>],
        info_string: &'a str,
        sample_floats: [&'a [Option<f32>]; 2],
        sample_strings: [&'a str; 2],
    }

    impl Crafted<'_> {
        fn file(&self) -> VcfFile {
            let header =
                format!("{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n");
            let header = VcfFile::from_bytes(header.into_bytes(), None).unwrap().header().clone();
            let info = |name| header.info_key::<Any>(name).unwrap().0;
            let format = |name| header.format_key::<Any>(name).unwrap().0;
            let mut writer =
                Writer::new(Vec::new(), OutputFormat::Bcf).write_header(&header).unwrap();
            let alleles = Alleles::snv(Base::A, Base::G).unwrap();
            let chr1 = header.contig("chr1").unwrap();
            let mut record = writer
                .begin_record(&chr1, Pos1::new(10).unwrap(), &alleles, self.qual)
                .unwrap()
                .filter_pass();
            record.info_float_opts(&info("FA"), self.info_floats).unwrap();
            record.info_str(&info("S1"), self.info_string.as_bytes(), Escape::Encoded).unwrap();
            let mut record = record.begin_samples();
            record.format_float_opts(&format("FO"), &self.sample_floats).unwrap();
            record.format_str(&format("XS"), &self.sample_strings, Escape::Encoded).unwrap();
            record.emit().unwrap();
            VcfFile::from_bytes(writer.finish().unwrap().0, None).unwrap()
        }
    }

    fn float(tc: &TestCase) -> Option<f32> {
        let bits = tc.draw(hegel::one_of!(
            gs::integers::<u32>(),
            // NaNs of either sign and with a payload, the infinities, the
            // zeros, the smallest and the largest subnormal.
            gs::sampled_from(vec![
                0x7FC0_0000u32,
                0xFFC0_0000,
                0x7FC0_0001,
                0x7FA0_0000,
                0x7F80_0000,
                0xFF80_0000,
                0x8000_0000,
                0,
                1,
                0x007F_FFFF,
                0x8000_0001,
            ]),
        ));
        let value = f32::from_bits(bits);
        // The encoder writes no reserved pattern; a missing element stands in.
        (reserved_float(value).is_none() && tc.draw(gs::integers::<u8>().max_value(7)) > 0)
            .then_some(value)
    }

    fn floats(tc: &TestCase) -> Vec<Option<f32>> {
        (0..tc.draw(gs::integers::<usize>().max_value(3))).map(|_| float(tc)).collect()
    }

    fn string(tc: &TestCase) -> String {
        let n = tc.draw(gs::integers::<usize>().max_value(5));
        let alphabet =
            vec!['a', 'Z', ';', ':', '\t', '\0', '\n', '\r', '%', ',', '=', '.', ' ', 'é'];
        (0..n).map(|_| tc.draw(gs::sampled_from(alphabet.clone()))).collect()
    }

    // r[verify vcf_passthrough.transfer+3]
    // r[verify vcf_passthrough.copy.values+2]
    /// Floats of any bit pattern (NaNs, infinities, negative zero,
    /// subnormals) and strings with `;`, `:`, TAB, NUL and line ends are
    /// transferred, and written as re-encoding writes them.
    #[hegel::test(test_cases = crate::pinned::cases(300))]
    fn floats_of_any_bits_and_structural_strings_are_transferred_alike(tc: TestCase) {
        let (info_floats, a, b) = (floats(&tc), floats(&tc), floats(&tc));
        let (info_string, x, y) = (string(&tc), string(&tc), string(&tc));
        let file = Crafted {
            qual: float(&tc),
            info_floats: &info_floats,
            info_string: &info_string,
            sample_floats: [&a, &b],
            sample_strings: [&x, &y],
        }
        .file();
        let raw = &records(&file)[0];
        for format in FORMATS {
            assert_eq!(
                copied(&file, raw, format, false),
                copied(&file, raw, format, true),
                "{format:?}: {:?}",
                raw.raw_bytes()
            );
        }
    }

    /// The record the pinned test copies.
    fn pinned() -> Crafted<'static> {
        const NAN: f32 = f32::NAN;
        Crafted {
            qual: Some(f32::NEG_INFINITY),
            info_floats: &[Some(NAN), Some(f32::INFINITY), None, Some(-0.0), Some(1e-40)],
            info_string: "a;b\tc:d,e%f=g h\0zz",
            sample_floats: [&[Some(f32::NEG_INFINITY)], &[Some(-NAN), None, Some(3.0e38)]],
            sample_strings: ["x:y;z", "t\tu\nv"],
        }
    }

    // r[verify vcf_passthrough.transfer+3]
    // r[verify vcf_passthrough.copy.encoder+3]
    // r[verify vcf_passthrough.copy.values+2]
    /// The transfer and re-encoding write a record of special floats and
    /// structural strings as `copy_record` wrote it before either path was
    /// touched: the VCF line and the BCF record's bytes are those of
    /// seqair 0.11.0, so a mistake the two paths share cannot pass.
    #[test]
    fn crafted_values_are_written_as_seqair_0_11_wrote_them() {
        let file = pinned().file();
        let raw = &records(&file)[0];
        for reencode in [false, true] {
            let written = |format| copied(&file, raw, format, reencode).unwrap().1;
            let vcf = String::from_utf8(written(OutputFormat::Vcf)).unwrap();
            assert_eq!(
                vcf.lines().last().unwrap(),
                "chr1\t10\t.\tA\tG\t-inf\tPASS\tFA=nan,inf,.,-0,9.99995e-41;S1=a%3Bb%09c:d,e%f=g h\t\
                 FO:XS\t-inf:x%3Ay;z\tnan,.,3e+38:t%09u%0Av",
                "re-encoded: {reencode}"
            );
            let written = VcfFile::from_bytes(written(OutputFormat::Bcf), None).unwrap();
            let written = records(&written);
            let digest = written[0].raw_bytes().iter().fold(0xcbf2_9ce4_8422_2325u64, |h, &b| {
                (h ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3)
            });
            assert_eq!(digest, 0x0bca_4bc5_9adc_1954, "re-encoded: {reencode}");
        }
    }

    // r[verify vcf_passthrough.transfer+3]
    // r[verify vcf_passthrough.copy.encoder+3]
    /// A VCF line whose numbers are spelled every way but the writer's
    /// (`+007`, `0.10`, `1E3`, `.5`, `5.`, `-Inf`, what underflows and
    /// overflows), with a flag given a value, a leading phase and a sample
    /// that drops its trailing fields, is written by the transfer and by
    /// re-encoding as seqair 0.11.0's `copy_record` wrote it: the VCF line
    /// and the BCF record's bytes.
    #[test]
    fn a_text_record_is_reformatted_as_seqair_0_11_wrote_it() {
        let text = format!(
            "{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n\
             chr1\t10\trs7\tA\tG,<DEL>\t0.50\tq10\t\
             DP=+007;AF=0.10,1E3;FA=.5,5.,-Inf,NaN,1e-50,1e50,-0.0;DB=1;S1=a%3Bb,c\t\
             GT:DP:AD:FO:XS\t|0|1:+5:007,-0,.:0.10:x%y\t./.:.:.:.:.\t1\n"
        );
        let file = text_file(&text);
        let raw = &records(&file)[0];
        for reencode in [false, true] {
            let written = |format| copied(&file, raw, format, reencode).unwrap().1;
            let vcf = String::from_utf8(written(OutputFormat::Vcf)).unwrap();
            assert_eq!(
                vcf.lines().last().unwrap(),
                "chr1\t10\trs7\tA\tG,<DEL>\t0.5\tq10\t\
                 DP=7;AF=0.1,1000;FA=0.5,5,-inf,nan,0,inf,-0;DB;S1=a%3Bb,c\t\
                 GT:DP:AD:FO:XS\t0|1:5:7,0,.:0.1:x%y\t./.:.:.:.:.\t1:.:.:.:.",
                "re-encoded: {reencode}"
            );
            let written = VcfFile::from_bytes(written(OutputFormat::Bcf), None).unwrap();
            let written = records(&written);
            let digest = written[0].raw_bytes().iter().fold(0xcbf2_9ce4_8422_2325u64, |h, &b| {
                (h ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3)
            });
            assert_eq!(digest, 0xcf7d_4347_25d1_fe4c, "re-encoded: {reencode}");
        }
    }
}
