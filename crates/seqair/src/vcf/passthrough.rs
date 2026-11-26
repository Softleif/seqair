//! Passthrough writing (`docs/spec/5-vcf-passthrough.md`): the records a
//! reader yields, copied into a [`Writer`] through a [`FieldMap`] and open
//! for edits as a [`RecordEdit`]. The reading guide's last section
//! ([`crate::vcf::reader`], "Writing what you read") shows a conversion and
//! a rewrite of GT and PS.
//!
//! A copy is written by the record encoder's rules, not copied as bytes, so
//! every output follows them (and is what bcftools writes for the same
//! records), and editing a copied field is encoding it again.
//!
//! Two paths write a copy, and they write the same bytes
//! (`r[vcf_passthrough.transfer+2]`). `reencode` decodes every field to a
//! [`DynValue`] and encodes it through the [`RecordEdit`]: it takes every
//! record, and it is what an edit works on. The transfer
//! (`unified/fused.rs`) walks a stored record, BCF or VCF text, once
//! through the map's `Plan` and takes only what it can prove it writes
//! alike; a record it leaves is re-encoded. `copy_record` keeps the
//! record's bytes in the writer and decides nothing: `emit` without an
//! edit transfers, the first edit re-encodes
//! (`r[vcf_passthrough.edit.lazy+2]`).

use super::error::{FieldMapError, KeyKind, VcfError};
use super::field_set::FieldSet;
use super::header::{Number, ValueType, VcfHeader};
use super::reader::locus::span_of;
use super::reader::raw::Fixed;
use super::reader::rlen::RlenKeys;
use super::reader::stored::{Source, StoredBytes, Views};
use super::reader::{
    Any, Column, CopySource, DictId, DynValue, FilterStatus, Raw, RecordError, SiteRef, VcfFile,
};
use super::record::Genotype;
use super::record_encoder::{ContigId, FieldId, FilterId, FormatEncoder, InfoEncoder};
use super::unified::{Edit, Escape, Ready, RecordEdit, RecordEncoder, Writer};
use seqair_types::{SmallVec, SmolStr};
use std::borrow::Cow;
use std::io::Write;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use tracing::warn;

/// Where an input id's field goes in the output.
#[derive(Debug, Clone)]
enum Target {
    /// To this output field. Its `Number` is `.`: copied values are not
    /// counted (`r[vcf_passthrough.copy.values]`).
    Copy(FieldId),
    /// Nowhere: the input header declares it, the output removed it.
    Removed,
    /// Not defined in this section by the input: looked up by name.
    ByName,
}

// r[impl vcf_passthrough.field_map]
/// The translation from an input file's fields, filters and contigs to an
/// output header's, built and checked once ([`FieldMap::new`]) and used by
/// [`Writer::copy_record`] for every record.
///
/// Fields are matched by name in their section: the output header may be the
/// input's ([`VcfFile::header`]), or one derived from it with
/// [`VcfHeader::to_builder`] that removes, adds or replaces definitions.
/// A definition the output removed is left out of every copy.
#[derive(Debug)]
pub struct FieldMap {
    /// Shared with the writer that holds a record of this map until `emit`.
    inner: Arc<Inner>,
    drop_undeclared: bool,
}

#[derive(Debug)]
struct Inner {
    input: VcfFile,
    output: Arc<VcfHeader>,
    /// By input dictionary id (the header's and, for VCF text, the reserved).
    info: Vec<Target>,
    format: Vec<Target>,
    /// By input dictionary id: the output FILTER, `None` where removed.
    filters: Vec<Option<FilterId>>,
    plan: Plan,
    warned: AtomicBool,
}

/// How a field's stored values are read: its `Type`, or FORMAT `GT`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Shape {
    Flag,
    Int,
    Float,
    Str,
    Gt,
}

/// What the transfer does with one input field.
#[derive(Debug, Clone)]
pub(crate) enum Action {
    /// Write it as this output field.
    Copy { out: u32, name: SmolStr, shape: Shape },
    /// Leave it out; an INFO value is still checked as `shape` reads it,
    /// as re-encoding checks it before it drops it.
    Drop { shape: Shape },
    /// Re-encode the record: the field is resolved by name, the record's
    /// length depends on it, or nothing encodes its type.
    Reencode,
}

/// What the transfer does with one input FILTER index.
#[derive(Debug, Clone)]
pub(crate) enum FilterAction {
    To(FilterId),
    Removed,
    /// Not a FILTER of the input: re-encoding reports it.
    Undeclared,
}

// r[impl vcf_passthrough.plan]
/// The map as the transfer reads it: one slot per input id, so a record's
/// walk consults neither header.
#[derive(Debug)]
pub(crate) struct Plan {
    pub(crate) info: Vec<Action>,
    pub(crate) format: Vec<Action>,
    pub(crate) filters: Vec<FilterAction>,
    /// By input contig tid (the header's).
    pub(crate) contigs: Vec<Option<ContigId>>,
    /// The output's sample count, which is the input's.
    pub(crate) n_samples: usize,
}

/// The transfer's action for a field `target` maps, read as `shape`;
/// `reencode`: a copy of it needs more than its value (it takes part in
/// the record's length, or using it is logged).
fn action(target: &Target, shape: Option<Shape>, reencode: bool) -> Action {
    match (target, shape) {
        (Target::Copy(_), _) if reencode => Action::Reencode,
        (Target::Copy(id), Some(shape)) => {
            Action::Copy { out: id.dict_idx(), name: id.name.clone(), shape }
        }
        (Target::Removed, Some(shape)) => Action::Drop { shape },
        _ => Action::Reencode,
    }
}

fn shape(typ: ValueType) -> Shape {
    match typ {
        ValueType::Integer => Shape::Int,
        ValueType::Float => Shape::Float,
        ValueType::Flag => Shape::Flag,
        ValueType::String | ValueType::Character => Shape::Str,
    }
}

impl FieldMap {
    // r[impl vcf_passthrough.field_map]
    // r[impl vcf_passthrough.field_map.compatible]
    // r[impl vcf_passthrough.field_map.contigs]
    // r[impl vcf_passthrough.field_map.samples]
    /// The map from `input`'s fields to `output`'s.
    ///
    /// # Errors
    /// [`FieldMapError::Incompatible`] for a field both define with another
    /// `Type` or `Number`, [`FieldMapError::MissingContig`] for an input
    /// contig the output lacks, and [`FieldMapError::SampleMismatch`] unless
    /// both have the same samples in the same order.
    pub fn new(input: &VcfFile, output: &VcfHeader) -> Result<Self, FieldMapError> {
        Self::build(input, Arc::new(output.clone()))
    }

    fn build(input: &VcfFile, output: Arc<VcfHeader>) -> Result<Self, FieldMapError> {
        let in_header = input.header();
        // r[impl vcf_passthrough.field_map.removed+2]
        // A name removed from a header derived from the input's is a new
        // field if declared again, never the input's.
        let replaced = |kind, name: &str| output.was_removed_since(in_header.id(), kind, name);
        let (ins, outs) = (in_header.samples(), output.samples());
        if ins != outs {
            let index = ins.iter().zip(outs).take_while(|(a, b)| a == b).count();
            return Err(FieldMapError::SampleMismatch {
                index,
                input: ins.get(index).cloned(),
                output: outs.get(index).cloned(),
            });
        }
        // By tid, holes included: a contig dictionary may skip indices (`IDX=`).
        let mut contigs = vec![None; in_header.contig_map().len()];
        for (contig, _) in in_header.contigs() {
            let out = output
                .contig(contig.name())
                .map_err(|_| FieldMapError::MissingContig { name: contig.name().clone() })?;
            if let Some(slot) = contigs.get_mut(contig.tid() as usize) {
                *slot = Some(out);
            }
        }
        let table = &input.0.fields;
        let ids = (0..table.base()).filter_map(|i| DictId::new(u32::try_from(i).ok()?));
        let (mut info, mut format) = (Vec::new(), Vec::new());
        let mut plan = Plan {
            info: Vec::new(),
            format: Vec::new(),
            filters: Vec::new(),
            contigs: Vec::new(),
            n_samples: outs.len(),
        };
        let rlen = RlenKeys::from_header(&output);
        // A VCF text record's own length depends on the input's three, by
        // name: with one of them it is computed, checked and (an END before
        // POS) logged as re-encoding does it.
        let text = input.0.is_text();
        let own = input.0.rlen_keys;
        let rlen = RlenKeys {
            end: rlen.end || (text && own.end),
            svlen: rlen.svlen || (text && own.svlen),
            len: rlen.len || (text && own.len),
        };
        // A key VCF reserves and the input header does not declare is
        // logged when a record uses it: the record is re-encoded for that.
        let declared = in_header.string_map().len();
        for id in ids {
            let reserved = id.get() as usize >= declared;
            let declared = |kind| table.declared(kind, id).is_some();
            info.push(match table.info_def(in_header, id) {
                Some((name, def)) if declared(KeyKind::Info) => {
                    let declared = in_header.infos().contains_key(name);
                    if replaced(KeyKind::Info, name) {
                        Target::Removed
                    } else {
                        target(&output, KeyKind::Info, name, def.typ, def.number, declared)?
                    }
                }
                _ => Target::ByName,
            });
            if let (Some(target), Some((name, def))) = (info.last(), table.info_def(in_header, id))
            {
                let rlen = (rlen.end && name == "END") || (rlen.svlen && name == "SVLEN");
                plan.info.push(action(target, Some(shape(def.typ)), rlen || reserved));
            } else {
                plan.info.push(Action::Reencode);
            }
            format.push(match table.format_def(in_header, id) {
                Some((name, def)) if declared(KeyKind::Format) => {
                    let declared = in_header.formats().contains_key(name);
                    if replaced(KeyKind::Format, name) {
                        Target::Removed
                    } else {
                        target(&output, KeyKind::Format, name, def.typ, def.number, declared)?
                    }
                }
                _ => Target::ByName,
            });
            if let (Some(target), Some((name, def))) =
                (format.last(), table.format_def(in_header, id))
            {
                // No header declares a FORMAT flag, and re-encoding skips one.
                let shape = match def.typ {
                    _ if table.is_genotype(id) => Some(Shape::Gt),
                    ValueType::Flag => None,
                    typ => Some(shape(typ)),
                };
                plan.format.push(action(target, shape, (rlen.len && name == "LEN") || reserved));
            } else {
                plan.format.push(Action::Reencode);
            }
        }
        let mut filters = vec![None; in_header.string_map().len()];
        for name in in_header.filters().keys() {
            if let (Ok(input_id), Ok(out)) = (in_header.filter(name), output.filter(name))
                && !replaced(KeyKind::Filter, name)
                && let Some(slot) = filters.get_mut(input_id.dict_idx() as usize)
            {
                *slot = Some(out);
            }
        }
        plan.filters = (0..filters.len())
            .map(|i| match (input.0.filters.get(i), filters.get(i)) {
                (Some(Some(_)), Some(Some(out))) => FilterAction::To(out.clone()),
                (Some(Some(_)), _) => FilterAction::Removed,
                _ => FilterAction::Undeclared,
            })
            .collect();
        plan.contigs = contigs;
        let inner = Inner {
            input: input.clone(),
            output,
            info,
            format,
            filters,
            plan,
            warned: AtomicBool::new(false),
        };
        Ok(Self { inner: Arc::new(inner), drop_undeclared: false })
    }

    /// The same map, sharing its tables.
    fn share(&self) -> Self {
        Self { inner: Arc::clone(&self.inner), drop_undeclared: self.drop_undeclared }
    }

    fn is(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.inner, &other.inner) && self.drop_undeclared == other.drop_undeclared
    }

    pub(crate) fn plan(&self) -> &Plan {
        &self.inner.plan
    }

    // r[impl vcf_passthrough.undeclared+2]
    /// Leave the keys and filters neither the input header nor the output
    /// header declares out of every copy, with one `warn!` naming the first,
    /// instead of failing the copy with [`VcfError::UndeclaredField`]. A
    /// record that would then fail no filter still fails the copy so: it
    /// must not pass for filters nobody declared.
    #[must_use]
    pub fn drop_undeclared(mut self) -> Self {
        self.drop_undeclared = true;
        self
    }

    /// The input file's header.
    pub fn input(&self) -> &VcfHeader {
        self.inner.input.header()
    }

    /// The output header the map writes for.
    pub fn output(&self) -> &VcfHeader {
        &self.inner.output
    }

    // r[impl vcf_passthrough.undeclared+2]
    /// What to do with a field or filter no header declares: `Ok(None)` drops it.
    fn undeclared<T>(&self, kind: KeyKind, name: &str) -> Result<Option<T>, VcfError> {
        if !self.drop_undeclared {
            return Err(VcfError::UndeclaredField { kind, name: SmolStr::from(name) });
        }
        if !self.inner.warned.swap(true, Ordering::Relaxed) {
            warn!(
                %kind,
                name,
                "dropping a field neither header declares from the copies (further ones are not \
                 reported)"
            );
        }
        Ok(None)
    }

    /// The output field input field `id` (named `name`) of `kind` goes to,
    /// `None` if it is left out.
    fn field(
        &self,
        kind: KeyKind,
        id: DictId,
        name: &str,
    ) -> Result<Option<Cow<'_, FieldId>>, VcfError> {
        let table = if kind == KeyKind::Info { &self.inner.info } else { &self.inner.format };
        match table.get(id.get() as usize) {
            Some(Target::Copy(out)) => return Ok(Some(Cow::Borrowed(out))),
            Some(Target::Removed) => return Ok(None),
            Some(Target::ByName) | None => {}
        }
        // r[impl vcf_passthrough.undeclared+2]
        // Neither header defines it here: the reader read it as a String.
        let def = match kind {
            KeyKind::Info => self.output().infos().get(name).map(|d| (d.typ, d.number)),
            _ => self.output().formats().get(name).map(|d| (d.typ, d.number)),
        };
        let Some((typ, number)) = def else { return self.undeclared(kind, name) };
        if !matches!(typ, ValueType::String | ValueType::Character) {
            return Err(FieldMapError::Incompatible {
                kind,
                name: SmolStr::from(name),
                input_type: ValueType::String,
                input_number: Number::Unknown,
                output_type: typ,
                output_number: number,
            }
            .into());
        }
        Ok(output_id(self.output(), kind, name).map(Cow::Owned))
    }

    // r[impl vcf_passthrough.field_map.contigs]
    fn contig(&self, contig: &ContigId) -> Result<ContigId, VcfError> {
        if let Some(Some(out)) = self.inner.plan.contigs.get(contig.tid() as usize) {
            return Ok(out.clone());
        }
        self.output()
            .contig(contig.name())
            .map_err(|_| VcfError::UndeclaredContig { name: contig.name().clone() })
    }

    // r[impl vcf_passthrough.field_map.removed+2]
    // r[impl vcf_passthrough.undeclared+2]
    /// The output filters a record failing `failed` fails.
    fn failed_filters(
        &self,
        site: SiteRef<'_>,
        failed: super::reader::FailedFilters<'_>,
    ) -> Result<SmallVec<FilterId, 4>, VcfError> {
        let mut out = SmallVec::new();
        // `FailedFilters` leaves out the names the header does not declare:
        // then read the column as written.
        let filters = site.filters();
        let Some(names) = filters.names_with_undeclared() else {
            out.extend(
                failed.filter_map(|f| self.inner.filters.get(f.dict_idx() as usize)?.clone()),
            );
            return Ok(out);
        };
        let mut dropped = None;
        for name in names {
            let utf8 = std::str::from_utf8(name).ok();
            let mapped = match utf8.map(|n| (n, self.input().filter(n))) {
                Some((_, Ok(id))) => {
                    self.inner.filters.get(id.dict_idx() as usize).cloned().flatten()
                }
                Some((n, Err(_))) if let Ok(id) = self.output().filter(n) => Some(id),
                _ => {
                    let name = utf8.map_or_else(
                        || SmolStr::from(name.escape_ascii().to_string()),
                        SmolStr::from,
                    );
                    let mapped = self.undeclared(KeyKind::Filter, &name)?;
                    dropped.get_or_insert(name);
                    mapped
                }
            };
            out.extend(mapped);
        }
        // r[impl vcf_passthrough.undeclared+2]
        // Dropping every filter it failed would make it pass for filters
        // nobody declared.
        match dropped {
            Some(name) if out.is_empty() => {
                Err(VcfError::UndeclaredField { kind: KeyKind::Filter, name })
            }
            _ => Ok(out),
        }
    }
}

/// The output field `name` of `kind`, with `Number=.` so a copy is not counted.
fn output_id(output: &VcfHeader, kind: KeyKind, name: &str) -> Option<FieldId> {
    let id = match kind {
        KeyKind::Info => output.info_key::<super::reader::Any>(name).ok()?.0,
        _ => output.format_key::<super::reader::Any>(name).ok()?.0,
    };
    Some(FieldId { number: Number::Unknown, ..id })
}

/// Where the input field `name` of `kind`, defined with `typ` and `number`,
/// goes; `declared`: the input header declares it (else VCF reserves it).
fn target(
    output: &VcfHeader,
    kind: KeyKind,
    name: &str,
    typ: ValueType,
    number: Number,
    declared: bool,
) -> Result<Target, FieldMapError> {
    let def = match kind {
        KeyKind::Info => output.infos().get(name).map(|d| (d.typ, d.number)),
        _ => output.formats().get(name).map(|d| (d.typ, d.number)),
    };
    let Some((output_type, output_number)) = def else {
        return Ok(if declared { Target::Removed } else { Target::ByName });
    };
    if (output_type, output_number) != (typ, number) {
        return Err(FieldMapError::Incompatible {
            kind,
            name: SmolStr::from(name),
            input_type: typ,
            input_number: number,
            output_type,
            output_number,
        });
    }
    Ok(output_id(output, kind, name).map_or(Target::Removed, Target::Copy))
}

/// Buffers a copy gathers a field's values in, kept by the writer and
/// reused across records.
#[derive(Debug, Default)]
pub(crate) struct CopyScratch {
    ints: Vec<Option<i32>>,
    floats: Vec<Option<f32>>,
    /// Where each sample's values end in `ints` or `floats`.
    ends: Vec<usize>,
    pub(crate) gts: Vec<Genotype>,
}

/// The header a writer wrote, and the map its last implicit copy used.
#[derive(Debug, Default)]
pub(crate) struct ImplicitMap {
    output: Option<Arc<VcfHeader>>,
    map: Option<FieldMap>,
}

impl ImplicitMap {
    pub(crate) fn new(output: &VcfHeader) -> Self {
        Self { output: Some(Arc::new(output.clone())), map: None }
    }
}

/// How far the record a [`RecordEdit`] copies has got.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(crate) enum Stage {
    /// In the encoder's buffers: edits apply, `emit` writes them.
    #[default]
    Encoded,
    /// Only in [`Pending::record`]: `emit` may transfer it.
    Stored,
    /// Only in [`Pending::record`], and an edit's re-encoding failed:
    /// `emit` re-encodes, to fail the same way.
    Refused,
}

// r[impl vcf_passthrough.edit.lazy+2]
/// The record a copy has not encoded yet, kept by the writer so that a
/// [`RecordEdit`] borrows nothing else.
#[derive(Debug, Default)]
pub(crate) struct Pending {
    pub(crate) stage: Stage,
    /// The record and its map, set whenever `stage` is not `Encoded`.
    pub(crate) record: Option<Raw>,
    pub(crate) map: Option<FieldMap>,
    /// The input ids the transfer met in the section it is walking.
    pub(crate) seen: FieldSet,
    /// How many records the transfer wrote.
    pub(crate) transferred: u64,
    /// The transfer's scratch for a VCF text record: where its samples hold
    /// each FORMAT value, the last FORMAT column resolved, and the numbers
    /// of the value or column being written.
    pub(crate) cells: Vec<std::ops::Range<u32>>,
    pub(crate) format_keys: FormatKeys,
    pub(crate) ints: Vec<Option<i32>>,
    pub(crate) floats: Vec<Option<f32>>,
    pub(crate) ends: Vec<usize>,
}

/// A VCF text FORMAT column and what the map's plan makes of its keys.
#[derive(Debug, Default)]
pub(crate) struct FormatKeys {
    /// The column, as written; empty before the first, and after the map changed.
    pub(crate) text: Vec<u8>,
    /// Each key's slot in the plan's FORMAT table, in order.
    pub(crate) slots: Vec<u32>,
    /// Whether every key is one the transfer takes.
    pub(crate) usable: bool,
}

impl<W: Write> Writer<W, Ready> {
    // r[impl vcf_passthrough.implicit_map+3]
    // r[impl vcf_passthrough.raw]
    /// Begin a copy of `record` into this writer, whose header is the
    /// record's (a conversion) or was derived from it with
    /// [`VcfHeader::to_builder`]: the [`FieldMap`] is built from the two on
    /// the first record and kept. See [`copy_record_with`](Self::copy_record_with)
    /// for what a copy writes and how to edit it.
    ///
    /// # Errors
    /// [`VcfError::ForeignRecord`] for a record of an unrelated header (build
    /// a [`FieldMap`] for those), [`VcfError::FieldMap`] if the map cannot be
    /// built, and what [`copy_record_with`](Self::copy_record_with) fails
    /// with; like it, what the record's fields fail with is reported by
    /// the first edit or by [`RecordEdit::emit`].
    pub fn copy_record(&mut self, record: &impl CopySource) -> Result<RecordEdit<'_>, VcfError> {
        let (id, file) = match record.source() {
            Source::Full(full) => (full.header_id(), full.origin().0),
            Source::Raw(raw) => (raw.header_id(), raw.file()),
        };
        let copy = &mut self.record;
        if !copy.implicit.map.as_ref().is_some_and(|map| map.input().id() == id) {
            let output = copy.implicit.output.clone().ok_or(VcfError::HeaderNotWritten)?;
            if output.id() != id && !output.derives_from(id) {
                return Err(VcfError::ForeignRecord);
            }
            copy.implicit.map = Some(FieldMap::build(&VcfFile(Arc::clone(file)), output)?);
        }
        if let Some(map) = &copy.implicit.map {
            copy.pending.keep_map(map);
        }
        self.copy_through_kept_map(record)
    }

    // r[impl vcf_passthrough.copy+2]
    // r[impl vcf_passthrough.copy.equivalence]
    // r[impl vcf_passthrough.raw]
    // r[impl vcf_passthrough.edit.lazy+2]
    /// Begin a copy of `record`, read from `map`'s input, translated to this
    /// writer's header, `map`'s output: every column, INFO and FORMAT field,
    /// written as the writer encodes any record. The returned
    /// [`RecordEdit`] takes edits — `key.encode(&mut edit, value)` replaces a
    /// field where it stands or appends it, `remove_info`/`remove_format`
    /// drop one — and writes the record on `emit()`.
    ///
    /// The record's fields are read when they are needed: by `emit()`, or
    /// by the first edit.
    ///
    /// # Errors
    /// [`VcfError::ForeignFieldMap`] unless this writer wrote `map`'s output
    /// header, [`VcfError::ForeignRecord`] unless `record` was read with
    /// `map`'s input header, [`VcfError::UndeclaredContig`] for a contig the
    /// output does not declare, [`VcfError::TelomereRecord`] for a record at
    /// POS 0, and [`VcfError::Read`] for a BCF record cut short or with a
    /// span outside VCF's range.
    ///
    /// What the fields fail with — [`VcfError::Read`] for a malformed value,
    /// [`VcfError::UndeclaredField`] for a key or filter no header declares,
    /// and what encoding the values can fail with — is reported by the
    /// first edit (`key.encode`, `remove_info`, `remove_format`) or by
    /// [`RecordEdit::emit`], whichever reads the fields first.
    pub fn copy_record_with(
        &mut self,
        map: &FieldMap,
        record: &impl CopySource,
    ) -> Result<RecordEdit<'_>, VcfError> {
        self.record.pending.keep_map(map);
        self.copy_through_kept_map(record)
    }

    /// [`copy_record_with`](Self::copy_record_with) the map `pending` keeps.
    fn copy_through_kept_map(
        &mut self,
        record: &impl CopySource,
    ) -> Result<RecordEdit<'_>, VcfError> {
        // Taken, not borrowed: the edit borrows the whole writer.
        let Some(map) = self.record.pending.map.take() else {
            return Err(VcfError::ForeignFieldMap);
        };
        let result = self.copy_through(&map, record);
        // On the edit's side now; a failed copy shares the map again.
        result.map(|edit| {
            edit.record.pending.map = Some(map);
            edit
        })
    }

    fn copy_through(
        &mut self,
        map: &FieldMap,
        record: &impl CopySource,
    ) -> Result<RecordEdit<'_>, VcfError> {
        if self.header != Some(map.output().id()) {
            return Err(VcfError::ForeignFieldMap);
        }
        let source = record.source();
        let (id, file, at) = match source {
            Source::Full(full) => (full.header_id(), full.origin().0, full.origin().1),
            Source::Raw(raw) => (raw.header_id(), raw.file(), raw.at()),
        };
        if id != map.input().id() {
            return Err(VcfError::ForeignRecord);
        }
        let mut edit = self.edit(map.output().id());
        let (contig, bytes) = match source {
            Source::Full(full) => (full.locus().contig(), full.raw_bytes()),
            Source::Raw(raw) => (raw.contig(), raw.raw_bytes()),
        };
        let pending = &mut edit.record.pending;
        let kept = match &mut pending.record {
            Some(kept) => {
                kept.assign(bytes, file, contig, at);
                kept
            }
            None => pending.record.insert(Raw::of(bytes, file, contig, at)),
        };
        pending.stage = Stage::Stored;
        // What needs none of the record's fields is checked here; the rest
        // waits for `emit` or the first edit.
        let located =
            kept.located().ok_or_else(|| VcfError::from(at.error(file, RecordError::Truncated)))?;
        // A BCF record stores its span; a VCF text record's is computed
        // from its fields, and checked with them.
        let telomere = match located.bytes {
            StoredBytes::Bcf { shared, .. } => {
                let malformed = |e| VcfError::from(at.error(file, e));
                let fixed = Fixed::parse(shared)
                    .ok_or_else(|| malformed(RecordError::SharedTooShort { len: 0 }))?;
                let (start, _) =
                    span_of(i64::from(fixed.pos), i64::from(fixed.rlen)).map_err(malformed)?;
                start.pos1().is_none()
            }
            StoredBytes::Text { .. } => located.pos == Some(-1),
        };
        let contig = map.contig(contig)?;
        if telomere {
            return Err(VcfError::TelomereRecord { contig: contig.name().clone() });
        }
        let n_allele = super::unified::stored_allele_count(&located);
        edit.expect_alleles(n_allele);
        Ok(edit)
    }
}

impl Pending {
    /// Keep `map` for the record about to be copied, sharing it only when
    /// it is not the one kept.
    fn keep_map(&mut self, map: &FieldMap) {
        if !self.map.as_ref().is_some_and(|kept| kept.is(map)) {
            self.map = Some(map.share());
            // Resolved against the other map's plan.
            self.format_keys.text.clear();
        }
    }
}

// r[impl vcf_passthrough.edit.lazy+2]
/// Encode the record `enc` copies, if it is still only stored, so that
/// edits apply to it. A failure leaves it stored and refused.
pub(crate) fn reencode(enc: &mut RecordEncoder<'_, Edit>) -> Result<(), VcfError> {
    let pending = &mut enc.record.pending;
    if pending.stage == Stage::Encoded {
        return Ok(());
    }
    // The encodes below come back here.
    pending.stage = Stage::Encoded;
    let Some(map) = pending.map.take() else { return Ok(()) };
    let result = reencode_stored(enc, &map);
    let pending = &mut enc.record.pending;
    pending.map = Some(map);
    if result.is_err() {
        pending.stage = Stage::Refused;
    }
    result
}

/// Encode the record `enc`'s writer has stored, through `map`.
#[inline]
fn reencode_stored(enc: &mut RecordEncoder<'_, Edit>, map: &FieldMap) -> Result<(), VcfError> {
    let Some(mut raw) = enc.record.pending.record.take() else { return Ok(()) };
    let result = raw.views().map_err(VcfError::from).and_then(|v| copy_views(enc, map, v));
    enc.record.pending.record = Some(raw);
    result
}

// r[impl vcf_passthrough.copy+2]
/// Encode the record of `v` into `enc`, translated through `map`.
#[inline]
fn copy_views(enc: &mut RecordEdit<'_>, map: &FieldMap, v: Views<'_>) -> Result<(), VcfError> {
    let contig = map.contig(v.contig)?;
    let pos =
        v.start.pos1().ok_or_else(|| VcfError::TelomereRecord { contig: contig.name().clone() })?;
    let alleles = v.site.to_alleles()?;
    enc.begin(&contig, pos, &alleles, v.site.qual())?;
    enc.put_ids(v.site.ids())?;
    match v.site.filters().status() {
        FilterStatus::Pass => enc.put_filter_pass(),
        FilterStatus::Missing => enc.put_no_filter(),
        FilterStatus::Failed(failed) => {
            let failed = map.failed_filters(v.site, failed)?;
            // r[impl vcf_passthrough.field_map.removed+2]
            if failed.is_empty() { enc.put_filter_pass() } else { enc.put_filter_fail(&failed)? }
        }
    }
    enc.open_samples();
    for field in v.info.iter_ids() {
        let (id, name, _, value) = field?;
        if let Some(out) = map.field(KeyKind::Info, id, name)? {
            copy_info(enc, &out, value)?;
        }
    }
    if !map.output().samples().is_empty() {
        for column in v.samples.columns()? {
            let column = column?;
            if let Some(out) = map.field(KeyKind::Format, column.id, column.name)? {
                copy_format(enc, &out, &column)?;
            }
        }
    }
    Ok(())
}

// r[impl vcf_passthrough.copy.encoder+2]
// r[impl vcf_passthrough.copy.values]
#[inline]
fn copy_info(enc: &mut RecordEdit<'_>, id: &FieldId, value: DynValue<'_>) -> Result<(), VcfError> {
    let mut scratch = std::mem::take(&mut enc.record.copy);
    let result = match value {
        DynValue::Flag => enc.info_flag(id),
        DynValue::Str(s) => enc.info_str(id, s.unwrap_or(".").as_bytes(), Escape::Structure(b';')),
        DynValue::Int(values) => {
            scratch.ints.clear();
            scratch.ints.extend(values);
            if scratch.ints.is_empty() {
                scratch.ints.push(None);
            }
            enc.info_int_opts(id, &scratch.ints)
        }
        DynValue::Float(values) => {
            scratch.floats.clear();
            scratch.floats.extend(values);
            if scratch.floats.is_empty() {
                scratch.floats.push(None);
            }
            enc.info_float_opts(id, &scratch.floats)
        }
        // INFO is never decoded as a genotype.
        DynValue::Gt(_) => Ok(()),
    };
    enc.record.copy = scratch;
    result
}

// r[impl vcf_passthrough.copy.encoder+2]
// r[impl vcf_passthrough.copy.values]
#[inline]
fn copy_format(
    enc: &mut RecordEdit<'_>,
    id: &FieldId,
    column: &super::reader::DynColumn<'_>,
) -> Result<(), VcfError> {
    let mut s = std::mem::take(&mut enc.record.copy);
    let result = copy_format_with(enc, id, column, &mut s);
    enc.record.copy = s;
    result
}

#[inline]
fn copy_format_with(
    enc: &mut RecordEdit<'_>,
    id: &FieldId,
    column: &super::reader::DynColumn<'_>,
    s: &mut CopyScratch,
) -> Result<(), VcfError> {
    let values = column.values()?;
    if column.genotype {
        s.gts.clear();
        s.gts.extend(values.map(|v| match v {
            Some(DynValue::Gt(Some(gt))) => gt.to_genotype(),
            _ => Genotype { alleles: SmallVec::new(), phased: SmallVec::new() },
        }));
        return enc.format_gt(id, &s.gts);
    }
    match column.def.typ {
        ValueType::Integer => {
            gather(values, &mut s.ints, &mut s.ends, |v, out| {
                if let DynValue::Int(v) = v {
                    out.extend(v);
                }
            });
            enc.format_int_opts(id, &slices(&s.ints, &s.ends))
        }
        ValueType::Float => {
            gather(values, &mut s.floats, &mut s.ends, |v, out| {
                if let DynValue::Float(v) = v {
                    out.extend(v);
                }
            });
            enc.format_float_opts(id, &slices(&s.floats, &s.ends))
        }
        ValueType::String | ValueType::Character => {
            let strings: SmallVec<&str, 8> = values
                .map(|v| match v {
                    Some(DynValue::Str(Some(v))) => v,
                    _ => "",
                })
                .collect();
            enc.format_str(id, &strings, Escape::Structure(b':'))
        }
        // A header declares no FORMAT Flag.
        ValueType::Flag => Ok(()),
    }
}

/// Every sample's elements into `values`, each sample's end into `ends`; a
/// sample without any is one missing element.
#[inline]
fn gather<'a, T: Copy>(
    column: Column<'a, Any>,
    values: &mut Vec<Option<T>>,
    ends: &mut Vec<usize>,
    elements: impl Fn(DynValue<'a>, &mut Vec<Option<T>>),
) {
    values.clear();
    ends.clear();
    for v in column {
        let start = values.len();
        if let Some(v) = v {
            elements(v, values);
        }
        if values.len() == start {
            values.push(None);
        }
        ends.push(values.len());
    }
}

/// The per-sample slices of `values` that `ends` delimits.
#[inline]
fn slices<'v, T>(values: &'v [T], ends: &[usize]) -> SmallVec<&'v [T], 8> {
    let starts = std::iter::once(0).chain(ends.iter().copied());
    starts.zip(ends).map(|(start, &end)| values.get(start..end).unwrap_or_default()).collect()
}
