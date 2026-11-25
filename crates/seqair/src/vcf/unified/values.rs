//! How one value is written, as BCF and as VCF text: the integer type a
//! vector takes, missing and end-of-vector values, the width and `.` of a
//! string column, genotypes, the ID, QUAL and FILTER columns.
//!
//! The record encoder (`super`) and the transfer (`super::fused`) both
//! write through these, each from its own source of values (slices the
//! caller passed, or a stored record's decoders), so that the two cannot
//! drift apart. They take iterators for that reason, and write nothing
//! around the value: keys, separators and the bookkeeping of a record
//! stay with the caller.

use super::Escape;
use crate::vcf::bcf_encoding::{
    BCF_BT_CHAR, BCF_BT_FLOAT, BCF_BT_INT8, BCF_BT_NULL, encode_int_as, encode_int_eov,
    encode_int_missing, encode_int_value_or_missing, encode_type_byte, encode_typed_int_vec,
    smallest_int_type, smallest_int_type_iter,
};
use crate::vcf::encoder::BcfValue;
use crate::vcf::error::VcfError;
use crate::vcf::record::Genotype;
use crate::vcf::record_encoder::FilterId;
use crate::vcf::writer::write_float_g;
use seqair_types::SmallVec;

// ── BCF ────────────────────────────────────────────────────────────────

// r[impl bcf_writer.smallest_int_type]
// r[impl bcf_writer.missing_sentinels]
/// An integer vector's descriptor and elements, in the smallest type that
/// holds every concrete one.
#[inline]
pub(super) fn bcf_ints(
    buf: &mut Vec<u8>,
    values: impl ExactSizeIterator<Item = Option<i32>> + Clone,
) {
    let typ = int_type(values.clone());
    encode_type_byte(buf, values.len(), typ);
    for v in values {
        encode_int_value_or_missing(buf, v, typ);
    }
}

// r[impl bcf_writer.smallest_int_type]
/// The smallest integer type that holds every concrete one of `values`: a
/// missing element is written in whichever type the others take.
#[inline]
fn int_type(values: impl Iterator<Item = Option<i32>>) -> u8 {
    smallest_int_type_iter(values.map(|v| v.unwrap_or(0)))
}

// r[impl bcf_writer.missing_sentinels]
/// A float vector's descriptor and elements.
#[inline]
pub(super) fn bcf_floats(buf: &mut Vec<u8>, values: impl ExactSizeIterator<Item = Option<f32>>) {
    encode_type_byte(buf, values.len(), BCF_BT_FLOAT);
    for v in values {
        bcf_float(buf, v);
    }
}

#[inline]
fn bcf_float(buf: &mut Vec<u8>, value: Option<f32>) {
    match value {
        Some(v) => v.encode_bcf_as(buf, BCF_BT_FLOAT),
        None => f32::encode_missing(buf),
    }
}

// r[impl bcf_writer.smallest_int_type]
// r[impl bcf_writer.missing_sentinels]
// r[impl bcf_writer.end_of_vector]
/// A FORMAT integer column's descriptor and every sample's elements:
/// as wide as the longest sample, one type for all, a sample without
/// elements missing, shorter ones padded with end-of-vector.
#[inline]
pub(super) fn bcf_int_column<S, V>(buf: &mut Vec<u8>, samples: impl Fn() -> S)
where
    S: Iterator<Item = V>,
    V: ExactSizeIterator<Item = Option<i32>>,
{
    let width = samples().map(|s| s.len()).max().unwrap_or(0);
    // The type codes ascend with their width.
    let typ = samples().map(int_type).max().unwrap_or(BCF_BT_INT8);
    encode_type_byte(buf, width, typ);
    for sample in samples() {
        let len = sample.len();
        if len == 0 && width > 0 {
            encode_int_missing(buf, typ);
        }
        for v in sample {
            encode_int_value_or_missing(buf, v, typ);
        }
        for _ in len.max(1)..width {
            encode_int_eov(buf, typ);
        }
    }
}

// r[impl bcf_writer.missing_sentinels]
// r[impl bcf_writer.end_of_vector]
/// A FORMAT float column, laid out as [`bcf_int_column`] lays out integers.
#[inline]
pub(super) fn bcf_float_column<S, V>(buf: &mut Vec<u8>, samples: impl Fn() -> S)
where
    S: Iterator<Item = V>,
    V: ExactSizeIterator<Item = Option<f32>>,
{
    let width = samples().map(|s| s.len()).max().unwrap_or(0);
    encode_type_byte(buf, width, BCF_BT_FLOAT);
    for sample in samples() {
        let len = sample.len();
        if len == 0 && width > 0 {
            f32::encode_missing(buf);
        }
        for v in sample {
            bcf_float(buf, v);
        }
        for _ in len.max(1)..width {
            f32::encode_end_of_vector(buf);
        }
    }
}

// r[impl bcf_writer.string_encoding]
/// A FORMAT string column's descriptor and every sample's bytes. BCF char
/// vectors are fixed-width (htslib's `bcf_enc_vchar`): as wide as the
/// longest string, shorter ones NUL-padded. An empty string is stored as
/// `.`, htslib's missing string, which bcftools and noodles read as
/// missing; a string that is `.` cannot be told from it on read-back.
#[inline]
pub(super) fn bcf_str_column<'s>(
    buf: &mut Vec<u8>,
    strings: impl Iterator<Item = &'s [u8]> + Clone,
) {
    let stored = |s: &'s [u8]| if s.is_empty() { b"." } else { s };
    let width = strings.clone().map(|s| stored(s).len()).max().unwrap_or(0);
    encode_type_byte(buf, width, BCF_BT_CHAR);
    for s in strings {
        let s = stored(s);
        buf.extend_from_slice(s);
        buf.resize(buf.len().saturating_add(width.saturating_sub(s.len())), 0);
    }
}

// r[impl bcf_writer.gt_encoding]
/// A GT column's descriptor and every sample's alleles, after its key.
pub(super) fn bcf_genotypes(buf: &mut Vec<u8>, gts: &[Genotype]) {
    let max_allele: i32 = gts
        .iter()
        .flat_map(|g| g.alleles.iter())
        .flatten()
        .map(|idx| i32::from(*idx))
        .max()
        .unwrap_or(0);
    let max_val = (max_allele.saturating_add(1)).saturating_mul(2).saturating_add(1);
    let typ = smallest_int_type(&[max_val]);
    // The column is as wide as the largest ploidy; a genotype with
    // no alleles still takes one slot, its missing call.
    let width = gts.iter().map(|g| g.alleles.len()).max().unwrap_or(0).max(1);
    encode_type_byte(buf, width, typ);
    for gt in gts {
        let ploidy = gt.alleles.len();
        for (i, allele_opt) in gt.alleles.iter().enumerate() {
            // r[impl vcf_record.gt_first_phase+3]
            // The first allele carries a phase bit too, and from
            // VCF 4.4 it is read rather than ignored: the spec
            // makes the leading indicator "`/` if any phasing
            // indicators are `/` and `|` otherwise". A haploid call
            // has no separator, so it is phased.
            let phased = if i == 0 {
                gt.phased.iter().all(|p| *p)
            } else {
                gt.phased.get(i.saturating_sub(1)).copied().unwrap_or(false)
            };
            let encoded: i32 = match allele_opt {
                Some(idx) => (i32::from(*idx).saturating_add(1) << 1) | i32::from(phased),
                // A missing allele keeps its phase bit, as htslib
                // encodes `.|.`; a missing haploid call is `0x00`.
                None => i32::from(phased && ploidy > 1),
            };
            encode_int_as(buf, encoded, typ);
        }
        if ploidy == 0 {
            encode_int_as(buf, 0, typ);
        }
        // r[impl bcf_writer.end_of_vector]
        for _ in ploidy.max(1)..width {
            encode_int_eov(buf, typ);
        }
    }
}

// r[impl bcf_writer.shared_variable+2]
/// The ID column: the identifiers joined by `;` as one string, empty for none.
pub(super) fn bcf_ids(buf: &mut Vec<u8>, ids: &[&str]) {
    let len = ids.iter().map(|id| id.len().saturating_add(1)).sum::<usize>();
    encode_type_byte(buf, len.saturating_sub(1), BCF_BT_CHAR);
    if !ids.is_empty() {
        text_ids(buf, ids);
    }
}

// ── VCF text ───────────────────────────────────────────────────────────

// r[impl vcf_writer.integer_format]
// r[impl vcf_writer.missing_dot]
/// Integers as VCF text writes them, comma-separated, `.` for a missing one.
#[inline]
pub(super) fn text_ints(buf: &mut Vec<u8>, values: impl IntoIterator<Item = Option<i32>>) {
    let mut itoa = itoa::Buffer::new();
    for (i, v) in values.into_iter().enumerate() {
        if i > 0 {
            buf.push(b',');
        }
        match v {
            Some(v) => buf.extend_from_slice(itoa.format(v).as_bytes()),
            None => buf.push(b'.'),
        }
    }
}

// r[impl vcf_writer.float_precision]
// r[impl vcf_writer.missing_dot]
/// Floats as VCF text writes them, comma-separated, `.` for a missing one.
#[inline]
pub(super) fn text_floats(
    buf: &mut Vec<u8>,
    values: impl IntoIterator<Item = Option<f32>>,
) -> Result<(), VcfError> {
    for (i, v) in values.into_iter().enumerate() {
        if i > 0 {
            buf.push(b',');
        }
        match v {
            Some(v) => write_float_g(buf, v)
                .map_err(|source| VcfError::FailedToWriteFormattedString { source })?,
            None => buf.push(b'.'),
        }
    }
    Ok(())
}

// r[impl vcf_writer.missing_dot]
/// One sample's string of a FORMAT field: `.` for an empty one.
#[inline]
pub(super) fn text_str(buf: &mut Vec<u8>, value: &[u8], escape: Escape) {
    if value.is_empty() {
        buf.push(b'.');
    } else {
        escape.write(buf, value);
    }
}

// r[impl vcf_writer.genotype_serialization+2]
/// One genotype: each allele (`.` for a missing one) with, from the second
/// on, whether the separator before it is `|`; `.` for no alleles.
#[inline]
pub(super) fn text_genotype(buf: &mut Vec<u8>, alleles: impl Iterator<Item = (Option<u16>, bool)>) {
    let mut itoa = itoa::Buffer::new();
    let mut empty = true;
    for (allele, phased) in alleles {
        if !empty {
            buf.push(if phased { b'|' } else { b'/' });
        }
        empty = false;
        match allele {
            Some(allele) => buf.extend_from_slice(itoa.format(allele).as_bytes()),
            None => buf.push(b'.'),
        }
    }
    if empty {
        buf.push(b'.');
    }
}

/// The ID column: the identifiers joined by `;`, `.` for none.
pub(super) fn text_ids(buf: &mut Vec<u8>, ids: &[&str]) {
    for (i, id) in ids.iter().enumerate() {
        if i > 0 {
            buf.push(b';');
        }
        buf.extend_from_slice(id.as_bytes());
    }
    if ids.is_empty() {
        buf.push(b'.');
    }
}

// r[impl vcf_writer.float_precision]
// r[impl vcf_writer.missing_dot]
/// The QUAL column.
pub(super) fn text_qual(buf: &mut Vec<u8>, qual: Option<f32>) -> Result<(), VcfError> {
    match qual {
        Some(q) => write_float_g(buf, q)
            .map_err(|source| VcfError::FailedToWriteFormattedString { source }),
        None => {
            buf.push(b'.');
            Ok(())
        }
    }
}

// ── FILTER ─────────────────────────────────────────────────────────────

// r[impl record_encoder.filters+3]
/// A record's FILTER column.
pub(super) enum Filters<'a> {
    /// `.`: no filters applied.
    Missing,
    Pass,
    /// The filters it failed, at least one: each one's dictionary index and name.
    Failed(SmallVec<(i32, &'a str), 4>),
}

impl<'a> Filters<'a> {
    /// A record that failed `filters`.
    pub(super) fn failed(
        filters: impl IntoIterator<Item = &'a FilterId>,
    ) -> Result<Self, VcfError> {
        let index = |f: &FilterId| {
            i32::try_from(f.dict_idx()).map_err(|_| VcfError::ValueOverflow {
                field: "FILTER",
                value: u64::from(f.dict_idx()),
                target_type: "i32",
            })
        };
        filters
            .into_iter()
            .map(|f| Ok((index(f)?, f.name())))
            .collect::<Result<_, _>>()
            .map(Self::Failed)
    }

    /// The column as VCF text.
    pub(super) fn text(&self, buf: &mut Vec<u8>) {
        match self {
            Self::Missing => buf.push(b'.'),
            Self::Pass => buf.extend_from_slice(b"PASS"),
            Self::Failed(filters) => {
                for (i, (_, name)) in filters.iter().enumerate() {
                    if i > 0 {
                        buf.push(b';');
                    }
                    buf.extend_from_slice(name.as_bytes());
                }
            }
        }
    }

    // r[impl bcf_writer.filter_pass]
    /// The column as a BCF vector of dictionary indices.
    pub(super) fn bcf(&self, buf: &mut Vec<u8>) {
        match self {
            Self::Missing => encode_type_byte(buf, 0, BCF_BT_NULL),
            Self::Pass => encode_typed_int_vec(buf, &[0]),
            Self::Failed(filters) => {
                let indices: SmallVec<i32, 4> = filters.iter().map(|(index, _)| *index).collect();
                encode_typed_int_vec(buf, &indices);
            }
        }
    }
}
