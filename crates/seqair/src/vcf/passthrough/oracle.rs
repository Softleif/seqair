//! The copy as seqair 0.11.0 made it and as every copy was made before
//! the transfer: each field decoded to a [`DynValue`] and encoded through
//! the record encoder, edits applied to the encoded record. Test-only: it
//! is what the tests hold the transfer and its edits to, byte for byte.

use super::{FieldMap, Reencoder, reencode_views};
use crate::vcf::alleles::Alleles;
use crate::vcf::error::VcfError;
use crate::vcf::header::ValueType;
use crate::vcf::reader::{Any, Column, DynColumn, DynValue, Raw};
use crate::vcf::record::Genotype;
use crate::vcf::record_encoder::{ContigId, FieldId, FilterId, FormatEncoder, InfoEncoder};
use crate::vcf::unified::{Escape, Ready, RecordEncoder, Reencoded, Writer};
use seqair_types::{Pos1, SmallVec};
use std::io::Write;

/// Buffers a copy gathers a field's values in, kept by the writer and
/// reused across records.
#[derive(Debug, Default)]
pub(crate) struct CopyScratch {
    ints: Vec<Option<i32>>,
    floats: Vec<Option<f32>>,
    /// Where each sample's values end in `ints` or `floats`.
    ends: Vec<usize>,
    gts: Vec<Genotype>,
}

/// Encode `raw`, read from `map`'s input, into `writer`: the whole record,
/// open for edits.
pub(crate) fn copy<'w, W: Write>(
    writer: &'w mut Writer<W, Ready>,
    map: &FieldMap,
    raw: &Raw,
) -> Result<RecordEncoder<'w, Reencoded>, VcfError> {
    let mut enc = writer.reencoded(map.output().id());
    let mut raw = raw.clone();
    reencode_views(&mut enc, map, raw.views()?)?;
    Ok(enc)
}

impl Reencoder for RecordEncoder<'_, Reencoded> {
    fn site(
        &mut self,
        contig: &ContigId,
        pos: Pos1,
        alleles: &Alleles,
        qual: Option<f32>,
    ) -> Result<(), VcfError> {
        RecordEncoder::begin(self, contig, pos, alleles, qual)
    }

    fn identifiers(&mut self, ids: &[&str]) -> Result<(), VcfError> {
        self.put_ids(ids.iter().copied())
    }

    fn filters(&mut self, failed: Option<&[FilterId]>) -> Result<(), VcfError> {
        match failed {
            None => self.put_no_filter(),
            Some([]) => self.put_filter_pass(),
            Some(failed) => self.put_filter_fail(failed)?,
        }
        self.open_samples();
        Ok(())
    }

    fn info(&mut self, id: &FieldId, value: DynValue<'_>) -> Result<(), VcfError> {
        copy_info(self, id, value)
    }

    fn format(&mut self, id: &FieldId, column: &DynColumn<'_>) -> Result<(), VcfError> {
        copy_format(self, id, column)
    }
}

#[inline]
fn copy_info(
    enc: &mut RecordEncoder<'_, Reencoded>,
    id: &FieldId,
    value: DynValue<'_>,
) -> Result<(), VcfError> {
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

#[inline]
fn copy_format(
    enc: &mut RecordEncoder<'_, Reencoded>,
    id: &FieldId,
    column: &DynColumn<'_>,
) -> Result<(), VcfError> {
    let mut s = std::mem::take(&mut enc.record.copy);
    let result = copy_format_with(enc, id, column, &mut s);
    enc.record.copy = s;
    result
}

#[inline]
fn copy_format_with(
    enc: &mut RecordEncoder<'_, Reencoded>,
    id: &FieldId,
    column: &DynColumn<'_>,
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
