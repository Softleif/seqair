//! Passthrough writing (`docs/spec/5-vcf-passthrough.md`): the records a
//! reader yields, copied into a [`Writer`] through a [`FieldMap`] and open
//! for edits as a [`RecordEdit`]. The reading guide's last section
//! ([`crate::vcf::reader`], "Writing what you read") shows a conversion and
//! a rewrite of GT and PS.
//!
//! A copy is written by the record encoder's rules, not copied as bytes, so
//! every output follows them (and is what bcftools writes for the same
//! records), and editing a copied field is encoding it.
//!
//! `copy_record` keeps the record's bytes in the writer and reads none of
//! its fields. `emit` writes it in one walk over those bytes
//! (`unified/fused.rs`, `r[vcf_passthrough.transfer+3]`), through the
//! map's `Plan` and with the fields the caller encoded spliced in. A
//! record the walk cannot write is handed to `explain`, which decodes it
//! as a reader does, part by part (`reencode_views`), to name what is
//! wrong with it. The copy as it was made before the walk, every field a
//! [`DynValue`] encoded through the record encoder, is the test oracle
//! (`passthrough/oracle.rs`), fed by the same `reencode_views`.

use super::alleles::Alleles;
use super::bcf_encoding::{reject_reserved_floats, reject_reserved_ints};
use super::error::{FieldMapError, KeyKind, VcfError};
use super::field_set::FieldSet;
use super::header::{HeaderId, Number, ValueType, VcfHeader};
use super::reader::file::FileShared;
use super::reader::locus::span_of;
use super::reader::rlen::RlenKeys;
use super::reader::stored::{Kept, Source, StoredBytes, Views};
use super::reader::{CopySource, DictId, DynColumn, DynValue, FilterStatus, Raw, SiteRef, VcfFile};
use super::record::Genotype;
use super::record_encoder::{ContigId, FieldId, FilterId};
use super::unified::{Encoding, Ready, RecordEdit, RecordOut, Writer, check_ids};
use seqair_types::{Pos1, SmallVec, SmolStr};
use std::borrow::Cow;
use std::io::Write;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use tracing::warn;

#[cfg(test)]
pub(crate) mod oracle;

/// Where an input id's field goes in the output, while the map is built.
enum Target {
    /// To this output field.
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
    /// What becomes of every input field, FILTER and contig, by its id.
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

/// What a copy does with one input field.
#[derive(Debug, Clone)]
pub(crate) enum Action {
    /// Write it as this output field. Its `Number` is `.`: copied values
    /// are not counted (`r[vcf_passthrough.copy.values+2]`).
    Copy { id: FieldId, shape: Shape },
    /// Leave it out; an INFO value is still read as `shape` reads it, as
    /// every INFO field of a record is, and logged of by the input's `name`.
    Drop { name: SmolStr, shape: Shape },
    /// Not a field of its section by the input's definitions: resolved by
    /// its name, per record ([`FieldMap::field`]).
    ByName,
}

/// What the transfer does with one input FILTER index.
#[derive(Debug, Clone)]
pub(crate) enum FilterAction {
    To(FilterId),
    Removed,
    /// Not a FILTER of the input: the record is malformed.
    Undeclared,
}

// r[impl vcf_passthrough.plan+2]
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
    /// A VCF text input's INFO END and SVLEN and its FORMAT LEN, where a
    /// reader computes a record's span from them: with one of them the
    /// transfer computes it too, to check and log what a reader does.
    pub(crate) span_info: FieldSet,
    pub(crate) span_format: FieldSet,
}

/// What a copy does with input field `name`, which `target` maps, read as
/// `shape` (`None`: a FORMAT flag, which no header declares and no copy
/// holds).
fn action(target: Target, name: &str, shape: Option<Shape>) -> Action {
    match (target, shape) {
        (Target::Copy(id), Some(shape)) => Action::Copy { id, shape },
        (Target::Copy(_) | Target::Removed, shape) => {
            Action::Drop { name: SmolStr::from(name), shape: shape.unwrap_or(Shape::Flag) }
        }
        (Target::ByName, _) => Action::ByName,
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
        let mut plan = Plan {
            info: Vec::new(),
            format: Vec::new(),
            filters: Vec::new(),
            contigs: Vec::new(),
            n_samples: outs.len(),
            span_info: FieldSet::default(),
            span_format: FieldSet::default(),
        };
        // Only a VCF text record's span is computed from its fields.
        let own = if input.0.is_text() { input.0.rlen_keys } else { RlenKeys::default() };
        for id in ids {
            let declared = |kind| table.declared(kind, id).is_some();
            plan.info.push(match table.info_def(in_header, id) {
                Some((name, def)) if declared(KeyKind::Info) => {
                    if (own.end && name == "END") || (own.svlen && name == "SVLEN") {
                        plan.span_info.insert(id.get());
                    }
                    let declared = in_header.infos().contains_key(name);
                    let target = if replaced(KeyKind::Info, name) {
                        Target::Removed
                    } else {
                        target(&output, KeyKind::Info, name, def.typ, def.number, declared)?
                    };
                    action(target, name, Some(shape(def.typ)))
                }
                _ => Action::ByName,
            });
            plan.format.push(match table.format_def(in_header, id) {
                Some((name, def)) if declared(KeyKind::Format) => {
                    if own.len && name == "LEN" {
                        plan.span_format.insert(id.get());
                    }
                    let declared = in_header.formats().contains_key(name);
                    let target = if replaced(KeyKind::Format, name) {
                        Target::Removed
                    } else {
                        target(&output, KeyKind::Format, name, def.typ, def.number, declared)?
                    };
                    let shape = match def.typ {
                        _ if table.is_genotype(id) => Some(Shape::Gt),
                        ValueType::Flag => None,
                        typ => Some(shape(typ)),
                    };
                    action(target, name, shape)
                }
                _ => Action::ByName,
            });
        }
        plan.filters = (0..in_header.string_map().len())
            .map(|i| {
                let Some(Some(filter)) = input.0.filters.get(i) else {
                    return FilterAction::Undeclared;
                };
                match output.filter(filter.name()) {
                    Ok(out) if !replaced(KeyKind::Filter, filter.name()) => FilterAction::To(out),
                    _ => FilterAction::Removed,
                }
            })
            .collect();
        plan.contigs = contigs;
        let inner = Inner { input: input.clone(), output, plan, warned: AtomicBool::new(false) };
        Ok(Self { inner: Arc::new(inner), drop_undeclared: false })
    }

    /// The same map, sharing its tables.
    pub(crate) fn share(&self) -> Self {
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
    pub(crate) fn field(
        &self,
        kind: KeyKind,
        id: DictId,
        name: &str,
    ) -> Result<Option<Cow<'_, FieldId>>, VcfError> {
        let plan = &self.inner.plan;
        let table = if kind == KeyKind::Info { &plan.info } else { &plan.format };
        match table.get(id.get() as usize) {
            Some(Action::Copy { id, .. }) => return Ok(Some(Cow::Borrowed(id))),
            Some(Action::Drop { .. }) => return Ok(None),
            Some(Action::ByName) | None => {}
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
        self.translated(contig).map(Cow::into_owned)
    }

    /// The output contig of the input's `contig`: the plan's, or for one a
    /// VCF text record names without a declaration, the output's of that name.
    pub(crate) fn translated(&self, contig: &ContigId) -> Result<Cow<'_, ContigId>, VcfError> {
        if let Some(Some(out)) = self.inner.plan.contigs.get(contig.tid() as usize) {
            return Ok(Cow::Borrowed(out));
        }
        self.output()
            .contig(contig.name())
            .map(Cow::Owned)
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
            out.extend(failed.filter_map(|f| self.filter(f.dict_idx())));
            return Ok(out);
        };
        self.filters_named(names)
    }

    /// The output filter of the input FILTER `index`, unless it is removed.
    fn filter(&self, index: u32) -> Option<FilterId> {
        match self.inner.plan.filters.get(index as usize)? {
            FilterAction::To(out) => Some(out.clone()),
            FilterAction::Removed | FilterAction::Undeclared => None,
        }
    }

    // r[impl vcf_passthrough.undeclared+2]
    /// The output filters of a record whose FILTER column names `names`,
    /// one of which the input header does not declare.
    pub(crate) fn filters_named<'n>(
        &self,
        names: impl Iterator<Item = &'n [u8]>,
    ) -> Result<SmallVec<FilterId, 4>, VcfError> {
        let mut out = SmallVec::new();
        let mut dropped = None;
        for name in names {
            let utf8 = std::str::from_utf8(name).ok();
            let mapped = match utf8.map(|n| (n, self.input().filter(n))) {
                Some((_, Ok(id))) => self.filter(id.dict_idx()),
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

    /// The written header, and no map yet: for a writer of the same output.
    pub(crate) fn same_output(&self) -> Self {
        Self { output: self.output.clone(), map: None }
    }

    pub(crate) fn output(&self) -> Option<&Arc<VcfHeader>> {
        self.output.as_ref()
    }

    // r[impl vcf_passthrough.implicit_map+3]
    /// The map a record of header `id`, read from `file`, is copied
    /// through: the one built for that file, else one built now.
    pub(crate) fn map_for(
        &mut self,
        id: HeaderId,
        file: &Arc<FileShared>,
    ) -> Result<&FieldMap, VcfError> {
        let map = match self.map.take() {
            Some(map) if map.input().id() == id => map,
            _ => {
                let output = self.output.clone().ok_or(VcfError::HeaderNotWritten)?;
                if output.id() != id && !output.derives_from(id) {
                    return Err(VcfError::ForeignRecord);
                }
                FieldMap::build(&VcfFile(Arc::clone(file)), output)?
            }
        };
        Ok(self.map.insert(map))
    }
}

// r[impl vcf_passthrough.edit.lazy+3]
/// The record a copy has stored, kept by the writer so that a
/// [`RecordEdit`] borrows nothing else, what the caller removed from it,
/// and the transfer's buffers.
#[derive(Debug, Default)]
pub(crate) struct Pending {
    /// The record and its map, set by `copy_record`.
    pub(crate) record: Option<Kept>,
    pub(crate) map: Option<FieldMap>,
    /// Whether the caller edited the copy: the encoder's buffers then hold
    /// the fields it encoded, and the sets below what it removed.
    pub(crate) edited: bool,
    /// The output ids of the INFO and FORMAT fields removed.
    pub(crate) removed_info: FieldSet,
    pub(crate) removed_format: FieldSet,
    /// Whether the GT ploidies `Number=G` counts are checked against are
    /// decided: read from the stored record, or gone with a removed GT.
    pub(crate) ploidies_settled: bool,
    /// The input ids the transfer met in the section it is walking.
    pub(crate) seen: FieldSet,
    /// The encoded fields the transfer wrote where the stored ones stood.
    pub(crate) placed: FieldSet,
    /// The record being written: a VCF line, or a BCF record's shared
    /// section, and its individual section.
    pub(crate) out: Vec<u8>,
    pub(crate) out_indiv: Vec<u8>,
    /// Where the value of a stored field that is not written is written,
    /// to be checked as one that is.
    pub(crate) unwritten: Vec<u8>,
    /// The transfer's scratch for a VCF text record: where its samples hold
    /// each FORMAT value, the last FORMAT column resolved, and the numbers
    /// of the value or column being written.
    pub(crate) cells: Vec<std::ops::Range<u32>>,
    pub(crate) format_keys: FormatKeys,
    pub(crate) ints: Vec<Option<i32>>,
    pub(crate) floats: Vec<Option<f32>>,
    pub(crate) ends: Vec<usize>,
    pub(crate) gts: Vec<Genotype>,
}

impl Pending {
    /// The first edit of the record stored.
    pub(crate) fn begin_edits(&mut self) {
        self.edited = true;
        self.removed_info.clear();
        self.removed_format.clear();
        self.ploidies_settled = false;
    }
}

/// What the transfer does with one key of a VCF text FORMAT column.
#[derive(Debug)]
pub(crate) enum KeySlot {
    /// Not written: dropped, held twice, or no key at all.
    Skip,
    /// The plan's FORMAT slot of this index.
    Plan(u32),
    /// A key resolved by name to this output field, read as a string.
    Named(FieldId),
}

/// A VCF text FORMAT column and what the map makes of its keys.
#[derive(Debug, Default)]
pub(crate) struct FormatKeys {
    /// The column, as written; empty before the first, and after the map changed.
    pub(crate) text: Vec<u8>,
    pub(crate) slots: Vec<KeySlot>,
    /// Whether every key resolved; else the record is one to explain.
    pub(crate) usable: bool,
    /// Whether one of the keys is the input's FORMAT LEN, by which a reader
    /// computes the record's span.
    pub(crate) span: bool,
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
    /// [`RecordEdit::emit`].
    pub fn copy_record(&mut self, record: &impl CopySource) -> Result<RecordEdit<'_>, VcfError> {
        let (id, file) = match record.source() {
            Source::Full(full) => (full.header_id(), full.origin().0),
            Source::Raw(raw) => (raw.header_id(), raw.file()),
        };
        let copy = &mut self.record;
        copy.pending.keep_map(copy.implicit.map_for(id, file)?);
        self.encoding().copy_through_kept_map(record)
    }

    // r[impl vcf_passthrough.copy+2]
    // r[impl vcf_passthrough.copy.equivalence]
    // r[impl vcf_passthrough.raw]
    // r[impl vcf_passthrough.edit.lazy+3]
    /// Begin a copy of `record`, read from `map`'s input, translated to this
    /// writer's header, `map`'s output: every column, INFO and FORMAT field,
    /// written as the writer encodes any record. The returned
    /// [`RecordEdit`] takes edits — `key.encode(&mut edit, value)` replaces a
    /// field where it stands or appends it, `remove_info`/`remove_format`
    /// drop one — and writes the record on `emit()`.
    ///
    /// The record's fields are read when it is written, by `emit()`.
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
    /// a reserved number or an identifier the encoder refuses — is reported
    /// by [`RecordEdit::emit`]. An edit reads none of them, but for a
    /// removal, a `Number=G` count without an encoded GT, and a new FORMAT
    /// field in a record that may reach 255 of them. These read the site
    /// columns (POS and the REF span, ID, alleles, QUAL, FILTER, a BCF
    /// record's sample count) and the keys and layout of their section: for
    /// FORMAT each sample's cells of a VCF line, every GT's syntax in a BCF
    /// record (a VCF line's GT is checked by `emit`), and END, SVLEN and
    /// the LEN values of a VCF line whose FORMAT holds LEN; a `Number=G`
    /// count reads the GT values. Each fails
    /// with what it cannot read; one that succeeds says nothing of the
    /// rest of the record, which `emit` may still refuse.
    ///
    /// Every error raised for the record (all but building the map, a map,
    /// writer or record of another header, and the output's I/O) names it,
    /// wrapped in
    /// [`VcfError::AtRecord`]: [`VcfError::record_at`] says where it is,
    /// and [`VcfError::without_record`] is the error to match on.
    pub fn copy_record_with(
        &mut self,
        map: &FieldMap,
        record: &impl CopySource,
    ) -> Result<RecordEdit<'_>, VcfError> {
        self.encoding().copy_record_with(map, record)
    }
}

impl<'a, O: RecordOut> Encoding<'a, O> {
    /// [`Writer::copy_record_with`], for any output.
    pub(crate) fn copy_record_with(
        self,
        map: &FieldMap,
        record: &impl CopySource,
    ) -> Result<RecordEdit<'a>, VcfError> {
        self.record.pending.keep_map(map);
        self.copy_through_kept_map(record)
    }

    /// [`Writer::copy_record_with`] the map `pending` keeps.
    pub(crate) fn copy_through_kept_map(
        self,
        record: &impl CopySource,
    ) -> Result<RecordEdit<'a>, VcfError> {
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
        self,
        map: &FieldMap,
        record: &impl CopySource,
    ) -> Result<RecordEdit<'a>, VcfError> {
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
            None => pending.record.insert(Kept::of(bytes, file, contig, at)),
        };
        // What needs none of the record's fields is checked here; the rest
        // waits for `emit` or the first edit.
        let malformed = |e| VcfError::from(at.error(file, e));
        let located = kept.located().map_err(malformed)?;
        // A BCF record stores its span; a VCF text record's is computed
        // from its fields, and checked with them.
        let telomere = match located.bytes {
            StoredBytes::Bcf { fixed, .. } => {
                let (start, _) =
                    span_of(i64::from(fixed.pos), i64::from(fixed.rlen)).map_err(malformed)?;
                start.pos1().is_none()
            }
            StoredBytes::Text { .. } => located.pos == Some(-1),
        };
        // r[impl vcf_passthrough.error_position]
        let named = |e: VcfError| e.at_record(|| at.place(file));
        let contig = map.contig(contig).map_err(named)?;
        if telomere {
            return Err(named(VcfError::TelomereRecord { contig: contig.name().clone() }));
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

// r[impl vcf_passthrough.transfer+3]
/// What a record's parts are handed to, part by part in the order a copy
/// was encoded in before the transfer. The order is what an error's
/// identity hangs on: a record with two things wrong reports the first.
pub(crate) trait Reencoder {
    fn site(
        &mut self,
        contig: &ContigId,
        pos: Pos1,
        alleles: &Alleles,
        qual: Option<f32>,
    ) -> Result<(), VcfError>;

    fn identifiers(&mut self, ids: &[&str]) -> Result<(), VcfError>;

    /// `None`: no filters applied; else the filters failed, none for PASS.
    fn filters(&mut self, failed: Option<&[FilterId]>) -> Result<(), VcfError>;

    fn info(&mut self, id: &FieldId, value: DynValue<'_>) -> Result<(), VcfError>;

    fn format(&mut self, id: &FieldId, column: &DynColumn<'_>) -> Result<(), VcfError>;
}

// r[impl vcf_passthrough.copy+2]
/// Hand the record of `v` to `to`, translated through `map`.
pub(crate) fn reencode_views<R: Reencoder>(
    to: &mut R,
    map: &FieldMap,
    v: Views<'_>,
) -> Result<(), VcfError> {
    let contig = map.contig(v.contig)?;
    let pos =
        v.start.pos1().ok_or_else(|| VcfError::TelomereRecord { contig: contig.name().clone() })?;
    let alleles = v.site.to_alleles()?;
    to.site(&contig, pos, &alleles, v.site.qual())?;
    let ids: SmallVec<&str, 4> = v.site.ids().collect();
    to.identifiers(&ids)?;
    match v.site.filters().status() {
        FilterStatus::Pass => to.filters(Some(&[]))?,
        FilterStatus::Missing => to.filters(None)?,
        // r[impl vcf_passthrough.field_map.removed+2]
        FilterStatus::Failed(failed) => to.filters(Some(&map.failed_filters(v.site, failed)?))?,
    }
    for field in v.info.iter_ids() {
        let (id, name, _, value) = field?;
        if let Some(out) = map.field(KeyKind::Info, id, name)? {
            to.info(&out, value)?;
        }
    }
    if !map.output().samples().is_empty() {
        for column in v.samples.columns()? {
            let column = column?;
            if let Some(out) = map.field(KeyKind::Format, column.id, column.name)? {
                to.format(&out, &column)?;
            }
        }
    }
    Ok(())
}

/// The checks the record encoder made of a copied record's values, with
/// nothing encoded: with the reader's own checks, which decoding each part
/// runs, what tells why a record cannot be written.
#[derive(Default)]
struct Checks {
    formats: usize,
}

impl Reencoder for Checks {
    fn site(
        &mut self,
        _: &ContigId,
        _: Pos1,
        _: &Alleles,
        qual: Option<f32>,
    ) -> Result<(), VcfError> {
        Ok(reject_reserved_floats("QUAL", qual)?)
    }

    fn identifiers(&mut self, ids: &[&str]) -> Result<(), VcfError> {
        check_ids(ids)
    }

    fn filters(&mut self, _: Option<&[FilterId]>) -> Result<(), VcfError> {
        Ok(())
    }

    fn info(&mut self, id: &FieldId, value: DynValue<'_>) -> Result<(), VcfError> {
        match value {
            DynValue::Int(values) => reject_reserved_ints(id.name(), values.flatten())?,
            DynValue::Float(values) => reject_reserved_floats(id.name(), values.flatten())?,
            DynValue::Flag | DynValue::Str(_) | DynValue::Gt(_) => {}
        }
        Ok(())
    }

    fn format(&mut self, id: &FieldId, column: &DynColumn<'_>) -> Result<(), VcfError> {
        let values = column.values()?;
        // A header declares no FORMAT Flag, and a copy held none.
        if column.def.typ == ValueType::Flag && !column.genotype {
            return Ok(());
        }
        // r[impl record_encoder.format_count_limit]
        super::unified::format_room(self.formats, false)?;
        self.formats = self.formats.saturating_add(1);
        for value in values.flatten() {
            self.info(id, value)?;
        }
        Ok(())
    }
}

// r[impl vcf_passthrough.transfer+3]
/// Why the transfer could not write `kept`: the error the reader's
/// decoding or the encoder's checks find in it, the first in the order of
/// its parts. Only a record the transfer refused comes here, so it is
/// copied into a [`Raw`] for the reader's views.
pub(crate) fn explain(kept: &Kept, map: &FieldMap) -> VcfError {
    let mut raw = Raw::from_kept(kept.clone());
    let found = raw
        .views()
        .map_err(VcfError::from)
        .and_then(|views| reencode_views(&mut Checks::default(), map, views));
    match found {
        Err(error) => error,
        // The transfer and these checks disagree about the record.
        Ok(()) => VcfError::NotTransferred { contig: raw.contig().name().clone() },
    }
}
