//! The transfer (`r[vcf_passthrough.transfer+2]`): a stored record written
//! as VCF text or as BCF in one walk over its bytes, through a [`Plan`]
//! and without a [`DynValue`](crate::vcf::DynValue), a section index or a
//! definition lookup per field.
//!
//! A walk has two halves that meet at one value. The reading half
//! ([`Walk`]) finds a stored record's site columns, INFO fields and FORMAT
//! columns, in BCF or in VCF text, and hands each value on as the reader's
//! own [`Stored`]. The writing half ([`text`], [`binary`]) decodes a value
//! with the reader's decoders (`BcfVec`, `BcfGt`, `parse_numbers`,
//! `TextGt`) and writes it with the encoder's value writers
//! (`super::values`), so neither half knows the other's format.
//!
//! The walk must write what re-encoding writes
//! (`crate::vcf::passthrough::reencode`), and returns `None` for every
//! record it cannot prove that of: the caller re-encodes those, which also
//! reports whatever is wrong with them, and logs what re-encoding logs
//! (a duplicate key, a reserved integer, a key the header does not
//! declare). A walk writes only into the encoder's buffers, which
//! re-encoding starts over, so it may give up at any point.

use super::values::{
    Filters, bcf_float_column, bcf_floats, bcf_genotypes, bcf_ids, bcf_int_column, bcf_ints,
    bcf_str_column, text_floats, text_genotype, text_ids, text_ints as push_ints, text_qual,
    text_str,
};
use super::{Edit, EncoderInner, Escape, RecordEncoder, VcfEncoderFields};
use crate::io::text_scan::{find_byte, for_each_info_entry};
use crate::vcf::bcf_encoding::{
    BCF_BT_NULL, FLOAT_MISSING, encode_type_byte, encode_typed_int_key, encode_typed_string,
    reserved_float, reserved_int,
};
use crate::vcf::encoder::{BcfRecordEncoder, encode_fixed_fields};
use crate::vcf::error::VcfError;
use crate::vcf::field_set::FieldSet;
use crate::vcf::passthrough::{Action, FilterAction, FormatKeys, Pending, Plan, Shape};
use crate::vcf::reader::access::{MAX_PLOIDY, Stored, StoredRepr, text_value};
use crate::vcf::reader::bcf_value::{BcfGt, BcfNumber, BcfVec, TypedValue, read_typed_int};
use crate::vcf::reader::entries::scan_cells;
use crate::vcf::reader::file::FileShared;
use crate::vcf::reader::locus::span_of;
use crate::vcf::reader::raw::Col as TextCol;
use crate::vcf::reader::stored::{Located, StoredBytes};
use crate::vcf::reader::text_value::{
    TextGt, TextNumber, parse_f32, parse_numbers, text_str as utf8,
};
use crate::vcf::reader::values::GtAlleles;
use crate::vcf::record::Genotype;
use crate::vcf::record_encoder::{ContigId, FilterId};
use seqair_types::{SmallVec, SmolStr};
use std::cell::Cell;
use std::ops::{ControlFlow, Range};

// r[impl vcf_passthrough.transfer+2]
/// Write the record `enc` has stored, if the walk takes it; `false` leaves
/// it for re-encoding, with nothing written.
pub(super) fn transfer(enc: &mut RecordEncoder<'_, Edit>) -> Result<bool, VcfError> {
    let record = &mut *enc.record;
    let Pending {
        record: Some(raw),
        map: Some(map),
        seen,
        transferred,
        cells,
        format_keys,
        ints,
        floats,
        ends,
        ..
    } = &mut record.pending
    else {
        return Ok(false);
    };
    let Ok(located) = raw.located() else { return Ok(false) };
    let plan = map.plan();
    // The contig the reader gave the record, as re-encoding maps it.
    let Some(Some(contig)) = plan.contigs.get(located.contig.tid() as usize) else {
        return Ok(false);
    };
    let walk = Walk { plan, contig, located, seen, cells, format_keys, info: &[] };
    let mut parsed = Parsed { ints, floats, ends };
    match &mut enc.inner {
        EncoderInner::Vcf(vcf) => {
            if text(vcf, walk, &mut parsed).is_none() {
                return Ok(false);
            }
            vcf.write_line()?;
        }
        EncoderInner::Bcf(bcf) => {
            if binary(bcf, &mut record.copy.gts, walk, &mut parsed).is_none() {
                return Ok(false);
            }
            bcf.emit_inner()?;
        }
    }
    *transferred = transferred.saturating_add(1);
    Ok(true)
}

/// How many alleles re-encoding the stored record will count: REF even
/// where a BCF record stores no allele, and an ALT that is only `.` is none.
pub(crate) fn stored_allele_count(located: &Located<'_>) -> u16 {
    match located.bytes {
        StoredBytes::Bcf { shared, fixed, .. } => {
            let n_allele = fixed.n_allele;
            let lone_dot = || {
                let mut cur = Cur(shared.get(24..)?);
                cur.value()?;
                cur.value()?;
                Some(cur.value()?.str().ok()? == ".")
            };
            if n_allele == 2 && lone_dot() == Some(true) { 1 } else { n_allele.max(1) }
        }
        StoredBytes::Text { line, cols } => {
            let alts = match cols.col(line, TextCol::Alt) {
                b"." => 0,
                alt => alt.iter().filter(|&&b| b == b',').count().saturating_add(1),
            };
            u16::try_from(alts.saturating_add(1)).unwrap_or(u16::MAX)
        }
    }
}

// ── Reading a stored record ────────────────────────────────────────────

// r[impl vcf_passthrough.transfer.validation+2]
/// The typed values not yet read of one BCF section: every step checks
/// its descriptor and length against the bytes left.
struct Cur<'a>(&'a [u8]);

impl<'a> Cur<'a> {
    fn value(&mut self) -> Option<TypedValue<'a>> {
        self.column(1)
    }

    /// The values of `n` samples under one descriptor.
    fn column(&mut self, n: usize) -> Option<TypedValue<'a>> {
        let (value, len) = TypedValue::parse_column(self.0, n).ok()?;
        self.0 = self.0.get(len..)?;
        Some(value)
    }

    /// The next field's key and what the plan does with it.
    fn field<'p>(&mut self, actions: &'p [Action], seen: &mut FieldSet) -> Option<&'p Action> {
        let (key, len) = read_typed_int(self.0).ok()?;
        self.0 = self.0.get(len..)?;
        known(actions, u32::try_from(key).ok()?, seen)
    }
}

// r[impl io.fuzz.alloc_limits]
/// What the plan does with the field of input id `key`; `None` for a key
/// the plan does not know or the record holds twice. Only a key of the
/// plan enters `seen`, which grows to the largest id it holds: a record
/// cannot size it.
#[inline]
fn known<'p>(actions: &'p [Action], key: u32, seen: &mut FieldSet) -> Option<&'p Action> {
    let action = actions.get(key as usize)?;
    seen.insert(key).then_some(action)
}

/// A record's site columns, read and checked.
struct Site<'a> {
    contig: &'a ContigId,
    /// 0-based.
    pos: i32,
    qual: Option<f32>,
    /// None for `.`.
    ids: SmallVec<&'a str, 1>,
    /// REF, then the ALTs.
    alleles: SmallVec<&'a str, 4>,
    filters: Filters<'a>,
}

impl<'a> Site<'a> {
    /// The reference length of a record no END, SVLEN or LEN lengthens.
    fn reference(&self) -> &'a str {
        self.alleles.first().copied().unwrap_or_default()
    }

    fn n_allele(&self) -> Option<u16> {
        u16::try_from(self.alleles.len()).ok()
    }
}

/// The ID column as the encoder takes it: `None` where it would split,
/// check and join several identifiers, or refuse whitespace (which outside
/// ASCII needs decoding).
fn ids(id: &str) -> Option<SmallVec<&str, 1>> {
    if id.bytes().any(|b| b == b';' || !b.is_ascii_graphic()) {
        return None;
    }
    Some([id].into_iter().filter(|id| !id.is_empty() && *id != ".").collect())
}

/// The FILTER column of a record that names `indices`, input ids in
/// record order.
#[inline]
fn filters<'p>(plan: &'p Plan, indices: impl Iterator<Item = u32> + Clone) -> Option<Filters<'p>> {
    let mut failed: SmallVec<&FilterId, 4> = SmallVec::new();
    let (stored, only_pass) = (indices.clone().count(), indices.clone().eq([0]));
    for index in indices {
        match plan.filters.get(index as usize)? {
            FilterAction::Undeclared => return None,
            FilterAction::Removed => {}
            FilterAction::To(out) => failed.push(out),
        }
    }
    // A record whose failed filters were all removed passes
    // (`r[vcf_passthrough.field_map.removed+2]`).
    match stored {
        0 => Some(Filters::Missing),
        _ if only_pass || failed.is_empty() => Some(Filters::Pass),
        _ => Filters::failed(failed).ok(),
    }
}

/// A FORMAT field the output keeps.
struct Column<'a> {
    out: u32,
    name: &'a SmolStr,
    shape: Shape,
    values: ColumnValues<'a>,
}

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

/// One stored record being walked: where it is, what the plan does with
/// it, and the walk's scratch.
struct Walk<'a> {
    plan: &'a Plan,
    contig: &'a ContigId,
    located: Located<'a>,
    seen: &'a mut FieldSet,
    cells: &'a mut Vec<Range<u32>>,
    format_keys: &'a mut FormatKeys,
    /// A BCF record's INFO fields, where `site` stopped reading.
    info: &'a [u8],
}

impl<'a> Walk<'a> {
    // r[impl vcf_passthrough.transfer.validation+2]
    /// The site columns.
    fn site(&mut self) -> Option<Site<'a>> {
        let (plan, contig) = (self.plan, self.contig);
        // `copy_record` refused the telomere, and re-encoding refuses what
        // has no 1-based position.
        let position = |pos: i64| i32::try_from(pos).ok().filter(|pos| (0..i32::MAX).contains(pos));
        match self.located.bytes {
            StoredBytes::Bcf { shared, fixed, .. } => {
                let qual = (fixed.qual != FLOAT_MISSING).then(|| f32::from_bits(fixed.qual));
                if qual.is_some_and(|q| reserved_float(q).is_some()) {
                    return None;
                }
                let pos = position(i64::from(fixed.pos))?;
                // Re-encoding refuses a record that holds FORMAT fields for
                // another number of samples than the header's, also where
                // it has none.
                if fixed.n_fmt > 0 && fixed.n_sample as usize != plan.n_samples {
                    return None;
                }
                let mut cur = Cur(shared.get(24..)?);
                let ids = ids(cur.value()?.str().ok()?)?;
                let mut alleles = SmallVec::new();
                for _ in 0..fixed.n_allele {
                    alleles.push(cur.value()?.str().ok()?);
                }
                match &*alleles {
                    // A lone `.` is no ALT, which changes `n_allele`.
                    [] | [_, "."] => return None,
                    _ => {}
                }
                // A missing element names no filter.
                let indices = cur.value()?.numbers::<i32>().ok()?.flatten();
                // No table holds a negative index.
                let filters = filters(plan, indices.map(|i| u32::try_from(i).unwrap_or(u32::MAX)))?;
                self.info = cur.0;
                Some(Site { contig, pos, qual, ids, alleles, filters })
            }
            StoredBytes::Text { line, cols } => {
                let file = self.located.file;
                let pos = position(self.located.pos?)?;
                let column = |col| utf8(cols.col(line, col)).ok();
                let qual = parse_f32(cols.col(line, TextCol::Qual)).ok()?;
                let ids = ids(column(TextCol::Id)?)?;
                let mut alleles = SmallVec::new();
                alleles.push(column(TextCol::Ref)?);
                match column(TextCol::Alt)? {
                    "." => {}
                    alt => alleles.extend(alt.split(',')),
                }
                // More alleles than a record counts are refused when decoded.
                u16::try_from(alleles.len()).ok()?;
                // The plan leaves a record with END, SVLEN or LEN to
                // re-encoding, so REF is all of this one's length: the
                // span a reader computes for it, and checks.
                let reference: &str = alleles.first().copied().unwrap_or_default();
                let rlen = i64::try_from(reference.len()).ok()?.max(1);
                span_of(i64::from(pos), rlen).ok()?;
                let filters = match cols.col(line, TextCol::Filter) {
                    b"." | b"" => Filters::Missing,
                    b"PASS" => Filters::Pass,
                    // A name the input does not declare as a FILTER is
                    // resolved by name, and logged.
                    names => {
                        let id = |name| file.fields.get(name).map(|id| id.get());
                        let ids: Option<SmallVec<u32, 4>> =
                            names.split(|&b| b == b';').map(id).collect();
                        filters(plan, ids?.into_iter())?
                    }
                };
                Some(Site { contig, pos, qual, ids, alleles, filters })
            }
        }
    }

    // r[impl vcf_passthrough.transfer.validation+2]
    /// Call `each` with every INFO field in record order: what the plan
    /// does with it, and its value as stored.
    #[inline]
    fn info(&mut self, mut each: impl FnMut(&'a Action, Stored<'a>) -> Option<()>) -> Option<()> {
        let (plan, seen) = (self.plan, &mut *self.seen);
        seen.clear();
        match self.located.bytes {
            StoredBytes::Bcf { fixed, .. } => {
                let mut cur = Cur(self.info);
                for _ in 0..fixed.n_info {
                    let action = cur.field(&plan.info, seen)?;
                    each(action, Stored(StoredRepr::Bcf(cur.value()?)))?;
                }
                cur.0.is_empty().then_some(())
            }
            StoredBytes::Text { line, cols } => {
                let (info, file) = (cols.col(line, TextCol::Info), self.located.file);
                if info == b"." {
                    return Some(());
                }
                let flow = for_each_info_entry(info, |entry| {
                    // An empty key, which re-encoding skips, is left to it.
                    let mut field = || {
                        let id = file.fields.get(info.get(entry.key.clone())?)?;
                        let value = match entry.value.clone() {
                            Some(value) => Some(info.get(value)?),
                            None => None,
                        };
                        each(known(&plan.info, id.get(), seen)?, Stored(StoredRepr::Text(value)))
                    };
                    match field() {
                        Some(()) => ControlFlow::Continue(()),
                        None => ControlFlow::Break(()),
                    }
                });
                flow.is_continue().then_some(())
            }
        }
    }

    // r[impl vcf_passthrough.transfer.validation+2]
    /// Fill `format` with the FORMAT fields the output keeps; none for a
    /// file without samples, whose FORMAT data re-encoding does not read.
    fn format(self, format: &mut Format<'a>) -> Option<()> {
        let Self { plan, located, seen, cells, format_keys, .. } = self;
        if plan.n_samples == 0 {
            return Some(());
        }
        match located.bytes {
            StoredBytes::Bcf { indiv, fixed, .. } => {
                let mut cur = Cur(indiv);
                seen.clear();
                for _ in 0..fixed.n_fmt {
                    let action = cur.field(&plan.format, seen)?;
                    let values = cur.column(plan.n_samples)?;
                    match action {
                        Action::Reencode => return None,
                        // Re-encoding does not read the values of a field it drops.
                        Action::Drop { .. } => {}
                        Action::Copy { out, name, shape } => {
                            if *shape == Shape::Gt {
                                if values.count() > MAX_PLOIDY {
                                    return None;
                                }
                                values.check_gt().ok()?;
                            }
                            let values = ColumnValues::Bcf(values);
                            format.columns.push(Column { out: *out, name, shape: *shape, values });
                        }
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
                    return Some(());
                }
                let slots = format_keys.resolve(keys, plan, located.file, seen)?;
                for (key, slot) in slots.iter().enumerate() {
                    if let Some(Action::Copy { out, name, shape }) = plan.format.get(*slot as usize)
                    {
                        let values = ColumnValues::Text(key);
                        format.columns.push(Column { out: *out, name, shape: *shape, values });
                    }
                }
                scan_cells(cells, samples, plan.n_samples, slots.len()).ok()?;
                (format.samples, format.cells, format.n_keys) = (samples, cells, slots.len());
                Some(())
            }
        }
    }
}

impl FormatKeys {
    /// The plan's slot of every key of the FORMAT column `keys`, in order;
    /// `None` if one of them makes the record one to re-encode. FORMAT
    /// columns repeat from record to record, so the last one's answer is
    /// kept and most records cost one comparison.
    fn resolve(
        &mut self,
        keys: &[u8],
        plan: &Plan,
        file: &FileShared,
        seen: &mut FieldSet,
    ) -> Option<&[u32]> {
        if self.text != keys {
            self.text.clear();
            self.text.extend_from_slice(keys);
            self.slots.clear();
            seen.clear();
            self.usable = keys.split(|&b| b == b':').all(|key| {
                let slot = file.fields.get(key).map(|id| id.get());
                let action = slot.and_then(|slot| known(&plan.format, slot, seen));
                self.slots.extend(slot);
                action.is_some_and(|action| !matches!(action, Action::Reencode))
            });
        }
        self.usable.then_some(&self.slots)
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

// r[impl vcf_passthrough.copy.values]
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

/// Parse the numbers of the VCF text value `text` onto `parsed`; `None`
/// for one that is not a number, or an integer in BCF's reserved band,
/// which re-encoding reads as missing and logs.
#[inline]
fn parse<T: Number>(text: &[u8], parsed: &mut Vec<Option<T>>) -> Option<()> {
    let reserved = parse_numbers(text_value(text), |v| parsed.push(v)).ok()?;
    (!reserved).then_some(())
}

/// Evaluate `$body` with `$numbers` bound to the numbers of the stored
/// `$value` as a [`Whole`], returning `None` from the enclosing function
/// if it holds something else. A macro, so that the stored format is
/// matched once per value and each format's iterator reaches the writer
/// as its own type: a loop over a BCF vector's elements and one over
/// parsed text numbers, not one that asks which per element.
macro_rules! with_numbers {
    ($t:ty, $value:expr, $parsed:expr, $refused:expr, |$numbers:ident| $body:expr) => {
        match $value.0 {
            StoredRepr::Bcf(stored) => {
                let $numbers = Whole::new(stored.numbers::<$t>().ok()?, $refused);
                $body
            }
            StoredRepr::Text(text) => {
                $parsed.clear();
                if let Some(text) = text {
                    parse(text, $parsed)?;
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
    ($t:ty, $format:expr, $column:expr, $n:expr, $values:expr, $ends:expr, $refused:expr,
     |$samples:ident| $body:expr) => {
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
                    parse(text.unwrap_or_default(), $values)?;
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

/// Whether re-encoding reads the INFO `value` as `shape` before it drops
/// the field.
fn readable(value: Stored<'_>, shape: Shape, parsed: &mut Parsed<'_>) -> bool {
    let refused = Refused::default();
    // A number vector as a copy writes it is never empty: reading it is the check.
    let mut read = || {
        match shape {
            Shape::Flag => {}
            Shape::Int => {
                with_numbers!(i32, value, parsed.ints, &refused, |v| debug_assert!(v.len() > 0));
            }
            Shape::Float => {
                with_numbers!(f32, value, parsed.floats, &refused, |v| debug_assert!(v.len() > 0));
            }
            Shape::Str => {
                string(value)?;
            }
            Shape::Gt => return None,
        }
        Some(())
    };
    read().is_some()
}

// ── Writing VCF text ───────────────────────────────────────────────────

/// The record `walk` reads as a VCF line in `vcf.buf`.
fn text(vcf: &mut VcfEncoderFields<'_>, mut walk: Walk<'_>, parsed: &mut Parsed<'_>) -> Option<()> {
    let site = walk.site()?;
    let reference = site.reference();
    let refused = Refused::default();
    let n_samples = walk.plan.n_samples;
    let buf = &mut *vcf.buf;
    buf.clear();
    buf.extend_from_slice(site.contig.name().as_bytes());
    buf.push(b'\t');
    buf.extend_from_slice(itoa::Buffer::new().format(site.pos.saturating_add(1)).as_bytes());
    buf.push(b'\t');
    text_ids(buf, &site.ids);
    buf.push(b'\t');
    buf.extend_from_slice(reference.as_bytes());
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
    site.filters.text(buf);
    buf.push(b'\t');

    let mut written = false;
    walk.info(|action, value| {
        match action {
            Action::Reencode => return None,
            Action::Drop { shape } => return readable(value, *shape, parsed).then_some(()),
            Action::Copy { name, shape, .. } => {
                if written {
                    buf.push(b';');
                }
                written = true;
                buf.extend_from_slice(name.as_bytes());
                if *shape != Shape::Flag {
                    buf.push(b'=');
                    text_value_of(buf, value, *shape, b';', parsed, &refused)?;
                }
            }
        }
        Some(())
    })?;
    if !written {
        buf.push(b'.');
    }

    if n_samples > 0 {
        // Filled in place: it is some hundred bytes a record would move.
        let mut format = Format::default();
        walk.format(&mut format)?;
        buf.push(b'\t');
        for (i, column) in format.columns.iter().enumerate() {
            if i > 0 {
                buf.push(b':');
            }
            buf.extend_from_slice(column.name.as_bytes());
        }
        if format.columns.is_empty() {
            buf.push(b'.');
        }
        for sample in 0..n_samples {
            buf.push(b'\t');
            for (i, column) in format.columns.iter().enumerate() {
                if i > 0 {
                    buf.push(b':');
                }
                let value = format.cell(column, sample)?;
                text_value_of(buf, value, column.shape, b':', parsed, &refused)?;
            }
            if format.columns.is_empty() {
                buf.push(b'.');
            }
        }
    }
    buf.push(b'\n');
    vcf.tid = site.contig.tid();
    vcf.pos_0based = u32::try_from(site.pos).ok()?;
    vcf.rlen = u32::try_from(reference.len()).ok()?;
    (!refused.get()).then_some(())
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
    refused: &Refused,
) -> Option<()> {
    match shape {
        Shape::Int => with_numbers!(i32, value, parsed.ints, refused, |v| push_ints(buf, v)),
        Shape::Float => {
            with_numbers!(f32, value, parsed.floats, refused, |v| text_floats(buf, v).ok()?);
        }
        Shape::Str => text_str(buf, string(value)?.as_bytes(), Escape::Structure(sep)),
        Shape::Gt => text_genotype(buf, genotype(value)?.map(|a| (a.allele, a.phased))),
        Shape::Flag => return None,
    }
    Some(())
}

// ── Writing BCF ────────────────────────────────────────────────────────

/// The record `walk` reads in `enc`'s two buffers, every value encoded by
/// the writer's rules.
fn binary(
    enc: &mut BcfRecordEncoder<'_>,
    gts: &mut Vec<Genotype>,
    mut walk: Walk<'_>,
    parsed: &mut Parsed<'_>,
) -> Option<()> {
    let site = walk.site()?;
    let rlen = i32::try_from(site.reference().len()).ok()?;
    let n_allele = site.n_allele()?;
    let refused = Refused::default();
    let n_samples = walk.plan.n_samples;
    let buf = &mut *enc.shared_buf;
    buf.clear();
    enc.indiv_buf.clear();
    let tid = i32::try_from(site.contig.tid()).ok()?;
    encode_fixed_fields(buf, tid, site.pos, rlen, site.qual.map_or(FLOAT_MISSING, f32::to_bits));
    bcf_ids(buf, &site.ids);
    for allele in &site.alleles {
        encode_typed_string(buf, allele.as_bytes());
    }
    site.filters.bcf(buf);

    let mut n_info = 0u16;
    walk.info(|action, value| {
        match action {
            Action::Reencode => return None,
            Action::Drop { shape } => return readable(value, *shape, parsed).then_some(()),
            Action::Copy { out, shape, .. } => {
                encode_typed_int_key(buf, *out);
                match shape {
                    Shape::Flag => encode_type_byte(buf, 0, BCF_BT_NULL),
                    Shape::Str => match string(value)? {
                        "" => encode_typed_string(buf, b"."),
                        s => encode_typed_string(buf, s.as_bytes()),
                    },
                    Shape::Int => {
                        with_numbers!(i32, value, parsed.ints, &refused, |v| bcf_ints(buf, v))
                    }
                    Shape::Float => {
                        with_numbers!(f32, value, parsed.floats, &refused, |v| bcf_floats(buf, v));
                    }
                    Shape::Gt => return None,
                }
                n_info = n_info.checked_add(1)?;
            }
        }
        Some(())
    })?;

    let mut n_fmt = 0u8;
    if n_samples > 0 {
        // Filled in place: it is some hundred bytes a record would move.
        let mut format = Format::default();
        walk.format(&mut format)?;
        let buf = &mut *enc.indiv_buf;
        for column in &format.columns {
            encode_typed_int_key(buf, column.out);
            binary_column(buf, gts, &format, column, n_samples, parsed, &refused)?;
            n_fmt = n_fmt.checked_add(1)?;
        }
    }
    enc.n_allele = n_allele;
    enc.n_alt = n_allele.saturating_sub(1);
    enc.n_info = n_info;
    enc.n_fmt = n_fmt;
    enc.tid = site.contig.tid();
    enc.pos_0based = site.pos;
    enc.rlen = rlen;
    (!refused.get()).then_some(())
}

/// One FORMAT field's descriptor and every sample's values, after its key.
fn binary_column(
    buf: &mut Vec<u8>,
    gts: &mut Vec<Genotype>,
    format: &Format<'_>,
    column: &Column<'_>,
    n_samples: usize,
    parsed: &mut Parsed<'_>,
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

    use super::{Escape, reserved_float};
    use crate::vcf::reader::bcf_value::{TypedValue, read_typed_int};
    use crate::vcf::record_encoder::FormatEncoder;
    use crate::vcf::record_encoder::{InfoEncoder, InfoInt};
    use crate::vcf::{Alleles, Any, FullRecord, OutputFormat, Pos1, Raw, VcfFile, Writer};
    use hegel::prelude::*;
    use seqair_types::Base;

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

    /// The allele count a copy of `raw` reports before it is emitted and
    /// what it writes after the header, or the error's text; `reencode`:
    /// without the transfer.
    fn copied(
        file: &VcfFile,
        raw: &Raw,
        format: OutputFormat,
        reencode: bool,
    ) -> Result<(usize, Vec<u8>), String> {
        let mut out = Vec::new();
        let mut writer = Writer::new(&mut out, format).write_header(file.header()).unwrap();
        let mut copy = writer.copy_record(raw).map_err(|e| e.to_string())?;
        if reencode {
            copy.reencode().map_err(|e| e.to_string())?;
        }
        let n_allele = InfoEncoder::n_allele(&copy);
        copy.emit().map_err(|e| e.to_string())?;
        let (_, index) = writer.finish().unwrap();
        if let Some(index) = index {
            index.write(&mut out).unwrap();
        }
        Ok((n_allele, out))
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

    // r[verify vcf_passthrough.transfer+2]
    // r[verify vcf_passthrough.transfer.validation+2]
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

    // r[verify vcf_passthrough.transfer+2]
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

    // r[verify vcf_passthrough.transfer+2]
    /// The test file's records are all transferred, so the properties that
    /// compare the two paths compare two paths.
    #[test]
    fn plain_records_are_transferred() {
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
            assert_eq!(writer.transferred_records(), records.len() as u64, "{format:?}");
            writer.finish().unwrap();
        }
    }

    // r[verify vcf_passthrough.transfer+2]
    // r[verify vcf_passthrough.transfer.validation+2]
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

    // r[verify vcf_passthrough.transfer+2]
    // r[verify vcf_passthrough.copy.encoder+2]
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

    // r[verify vcf_passthrough.transfer+2]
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
            let written = [false, true].map(|reencode| {
                let mut out = Vec::new();
                let mut writer = Writer::new(&mut out, format).write_header(one.header()).unwrap();
                for (map, raw) in [(&maps[0], first), (&maps[1], second), (&maps[0], first)] {
                    let mut copy = writer.copy_record_with(map, raw).unwrap();
                    if reencode {
                        copy.reencode().unwrap();
                    }
                    copy.emit().unwrap();
                }
                assert_eq!(writer.transferred_records(), if reencode { 0 } else { 3 });
                writer.finish().unwrap();
                out
            });
            assert_eq!(written[0], written[1], "{format:?}");
        }
    }

    // r[verify vcf_passthrough.edit.lazy+2]
    /// A stored record whose INFO cannot be read fails the first edit and
    /// then `emit`, and nothing of it is written.
    #[test]
    fn a_failed_edit_leaves_a_record_emit_refuses() {
        let file = file();
        let raw = &records(&file)[0];
        let mut bytes = raw.raw_bytes().to_vec();
        // One INFO field more than the shared section holds.
        let n_info = u16::from_le_bytes([bytes[24], bytes[25]]) + 1;
        bytes[24..26].copy_from_slice(&n_info.to_le_bytes());
        let damaged = with_bytes(raw, &bytes);
        let dp: InfoInt = file.header().info_key("DP").unwrap();

        let mut out = Vec::new();
        let mut writer =
            Writer::new(&mut out, OutputFormat::Vcf).write_header(file.header()).unwrap();
        let mut copy = writer.copy_record(&damaged).unwrap();
        let edit = dp.encode(&mut copy, 1).unwrap_err().to_string();
        assert_eq!(copy.emit().unwrap_err().to_string(), edit);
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

    /// Whether the transfer takes `raw`.
    fn is_transferred(file: &VcfFile, raw: &Raw) -> bool {
        let mut writer =
            Writer::new(Vec::new(), OutputFormat::Vcf).write_header(file.header()).unwrap();
        writer.copy_record(raw).unwrap().emit().unwrap();
        writer.transferred_records() == 1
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

    // r[verify vcf_passthrough.transfer+2]
    // r[verify vcf_passthrough.copy.values]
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
        assert!(is_transferred(&file, raw));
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

    // r[verify vcf_passthrough.transfer+2]
    // r[verify vcf_passthrough.copy.encoder+2]
    // r[verify vcf_passthrough.copy.values]
    /// The transfer and re-encoding write a record of special floats and
    /// structural strings as `copy_record` wrote it before either path was
    /// touched: the VCF line and the BCF record's bytes are those of
    /// seqair 0.11.0, so a mistake the two paths share cannot pass.
    #[test]
    fn crafted_values_are_written_as_seqair_0_11_wrote_them() {
        let file = pinned().file();
        let raw = &records(&file)[0];
        assert!(is_transferred(&file, raw));
        for reencode in [false, true] {
            let mut vcf = Vec::new();
            let mut bcf = Vec::new();
            for (out, format) in [(&mut vcf, OutputFormat::Vcf), (&mut bcf, OutputFormat::Bcf)] {
                let mut writer = Writer::new(out, format).write_header(file.header()).unwrap();
                let mut copy = writer.copy_record(raw).unwrap();
                if reencode {
                    copy.reencode().unwrap();
                }
                copy.emit().unwrap();
                writer.finish().unwrap();
            }
            let vcf = String::from_utf8(vcf).unwrap();
            assert_eq!(
                vcf.lines().last().unwrap(),
                "chr1\t10\t.\tA\tG\t-inf\tPASS\tFA=nan,inf,.,-0,9.99995e-41;S1=a%3Bb%09c:d,e%f=g h\t\
                 FO:XS\t-inf:x%3Ay;z\tnan,.,3e+38:t%09u%0Av",
                "re-encoded: {reencode}"
            );
            let written = VcfFile::from_bytes(bcf, None).unwrap();
            let written = records(&written);
            let digest = written[0].raw_bytes().iter().fold(0xcbf2_9ce4_8422_2325u64, |h, &b| {
                (h ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3)
            });
            assert_eq!(digest, 0x0bca_4bc5_9adc_1954, "re-encoded: {reencode}");
        }
    }

    // r[verify vcf_passthrough.transfer+2]
    // r[verify vcf_passthrough.copy.encoder+2]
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
        assert!(is_transferred(&file, raw));
        for reencode in [false, true] {
            let mut vcf = Vec::new();
            let mut bcf = Vec::new();
            for (out, format) in [(&mut vcf, OutputFormat::Vcf), (&mut bcf, OutputFormat::Bcf)] {
                let mut writer = Writer::new(out, format).write_header(file.header()).unwrap();
                let mut copy = writer.copy_record(raw).unwrap();
                if reencode {
                    copy.reencode().unwrap();
                }
                copy.emit().unwrap();
                writer.finish().unwrap();
            }
            let vcf = String::from_utf8(vcf).unwrap();
            assert_eq!(
                vcf.lines().last().unwrap(),
                "chr1\t10\trs7\tA\tG,<DEL>\t0.5\tq10\t\
                 DP=7;AF=0.1,1000;FA=0.5,5,-inf,nan,0,inf,-0;DB;S1=a%3Bb,c\t\
                 GT:DP:AD:FO:XS\t0|1:5:7,0,.:0.1:x%y\t./.:.:.:.:.\t1:.:.:.:.",
                "re-encoded: {reencode}"
            );
            let written = VcfFile::from_bytes(bcf, None).unwrap();
            let written = records(&written);
            let digest = written[0].raw_bytes().iter().fold(0xcbf2_9ce4_8422_2325u64, |h, &b| {
                (h ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3)
            });
            assert_eq!(digest, 0xcf7d_4347_25d1_fe4c, "re-encoded: {reencode}");
        }
    }
}
