//! The transfer (`r[vcf_passthrough.transfer]`): a stored BCF record
//! written as VCF text or as BCF in one walk over its bytes, through a
//! [`Plan`] and without a [`DynValue`](crate::vcf::DynValue), a section
//! index or a definition lookup per field.
//!
//! It must write what re-encoding writes
//! (`crate::vcf::passthrough::reencode`), so it reads values with the
//! reader's own decoders (`TypedValue`, `BcfVec`, `BcfGt`) and writes them
//! with the encoder's own primitives, and it returns `None` for every
//! record it cannot prove that of: the caller re-encodes those, which also
//! reports whatever is wrong with them. A walk writes only into the
//! encoder's buffers, which re-encoding starts over, so it may give up at
//! any point.

use super::{Edit, EncoderInner, Escape, RecordEncoder, VcfEncoderFields, encode_genotypes};
use crate::vcf::bcf_encoding::{
    BCF_BT_CHAR, BCF_BT_FLOAT, BCF_BT_INT8, BCF_BT_INT32, BCF_BT_NULL, FLOAT_MISSING, INT8_MISSING,
    encode_int_eov, encode_int_missing, encode_int_value_or_missing, encode_type_byte,
    encode_typed_int_key, encode_typed_int_vec, encode_typed_string, reserved_float, reserved_int,
    smallest_int_type_iter,
};
use crate::vcf::encoder::{BcfRecordEncoder, BcfValue};
use crate::vcf::error::VcfError;
use crate::vcf::field_set::FieldSet;
use crate::vcf::passthrough::{Action, FilterAction, Pending, Plan, Shape};
use crate::vcf::reader::access::MAX_PLOIDY;
use crate::vcf::reader::bcf_value::{BcfGt, BcfVec, TypedValue, read_typed_int};
use crate::vcf::reader::raw::Fixed;
use crate::vcf::reader::stored::bcf_sections;
use crate::vcf::record::Genotype;
use crate::vcf::record_encoder::{ContigId, FilterId};
use crate::vcf::writer::write_float_g;
use seqair_types::{SmallVec, SmolStr};

// r[impl vcf_passthrough.transfer]
/// Write the record `enc` has stored, if the walk takes it; `false` leaves
/// it for re-encoding, with nothing written.
pub(super) fn transfer(enc: &mut RecordEncoder<'_, Edit>) -> Result<bool, VcfError> {
    let record = &mut *enc.record;
    let Pending { record: Some(raw), map: Some(map), seen, transferred, .. } = &mut record.pending
    else {
        return Ok(false);
    };
    let Some((shared, indiv)) = bcf_sections(raw.raw_bytes()) else { return Ok(false) };
    let plan = map.plan();
    // The contig the reader gave the record, as re-encoding maps it.
    let Some(Some(contig)) = plan.contigs.get(raw.contig().tid() as usize) else {
        return Ok(false);
    };
    match &mut enc.inner {
        EncoderInner::Vcf(vcf) => {
            if text(vcf, plan, contig, shared, indiv, seen).is_none() {
                return Ok(false);
            }
            vcf.write_line()?;
        }
        EncoderInner::Bcf(bcf) => {
            if binary(bcf, &mut record.copy.gts, plan, contig, shared, indiv, seen).is_none() {
                return Ok(false);
            }
            bcf.emit_inner()?;
        }
    }
    *transferred = transferred.saturating_add(1);
    Ok(true)
}

/// How many alleles re-encoding the record of `shared` will count: the
/// stored `n_allele`, less an ALT that is only `.`, and REF even where
/// the record stores no allele.
pub(crate) fn stored_allele_count(shared: &[u8], n_allele: u16) -> u16 {
    let lone_dot = || {
        let mut cur = Cur(shared.get(24..)?);
        cur.value()?;
        cur.value()?;
        Some(cur.value()?.str().ok()? == ".")
    };
    if n_allele == 2 && lone_dot() == Some(true) { 1 } else { n_allele.max(1) }
}

// r[impl vcf_passthrough.transfer.validation]
/// The typed values not yet read of one section: every step checks its
/// descriptor and length against the bytes left.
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

    // r[impl io.fuzz.alloc_limits]
    /// The next field's key and what the plan does with it; `None` for a
    /// key the plan does not know or the record holds twice. Only a key of
    /// the plan enters `seen`, which grows to the largest id it holds: a
    /// record cannot size it.
    fn field<'p>(&mut self, actions: &'p [Action], seen: &mut FieldSet) -> Option<&'p Action> {
        let (key, len) = read_typed_int(self.0).ok()?;
        self.0 = self.0.get(len..)?;
        let key = u32::try_from(key).ok()?;
        let action = actions.get(key as usize)?;
        seen.insert(key).then_some(action)
    }
}

enum Filter {
    Missing,
    Pass,
    Failed,
}

/// A record's site columns, read and checked, and its INFO fields unread.
struct Site<'a> {
    fixed: Fixed,
    contig: &'a ContigId,
    /// 0-based.
    pos: i32,
    /// Empty for `.`.
    id: &'a str,
    /// REF, then the ALTs.
    alleles: SmallVec<&'a str, 4>,
    filter: Filter,
    /// The output filters of a `Failed` record, in record order.
    failed: SmallVec<&'a FilterId, 4>,
    info: Cur<'a>,
}

impl<'a> Site<'a> {
    fn read(plan: &'a Plan, contig: &'a ContigId, shared: &'a [u8]) -> Option<Self> {
        let fixed = Fixed::parse(shared)?;
        // `copy_record` refused the telomere, and re-encoding refuses what
        // has no 1-based position.
        if !(0..i32::MAX).contains(&fixed.pos) {
            return None;
        }
        if fixed.qual != FLOAT_MISSING && reserved_float(f32::from_bits(fixed.qual)).is_some() {
            return None;
        }
        let mut cur = Cur(shared.get(24..)?);
        let id = cur.value()?.str().ok()?;
        let id = if id == "." { "" } else { id };
        // Several identifiers are split, checked and joined again, and
        // whitespace (which outside ASCII needs decoding) is refused.
        if id.bytes().any(|b| b == b';' || !b.is_ascii_graphic()) {
            return None;
        }
        let mut alleles = SmallVec::new();
        for _ in 0..fixed.n_allele {
            alleles.push(cur.value()?.str().ok()?);
        }
        match &*alleles {
            // A lone `.` is no ALT, which changes `n_allele`.
            [] | [_, "."] => return None,
            _ => {}
        }
        // Re-encoding refuses a record that holds FORMAT fields for another
        // number of samples than the header's, also where it has none.
        if fixed.n_fmt > 0 && fixed.n_sample as usize != plan.n_samples {
            return None;
        }
        let mut failed = SmallVec::new();
        // A missing element names no filter.
        let indices = cur.value()?.numbers::<i32>().ok()?.flatten();
        let (stored, only_pass) = (indices.clone().count(), indices.clone().eq([0]));
        for index in indices {
            match plan.filters.get(usize::try_from(index).ok()?)? {
                FilterAction::Undeclared => return None,
                FilterAction::Removed => {}
                FilterAction::To(out) => failed.push(out),
            }
        }
        // A record whose failed filters were all removed passes
        // (`r[vcf_passthrough.field_map.removed+2]`).
        let filter = match stored {
            0 => Filter::Missing,
            _ if only_pass || failed.is_empty() => Filter::Pass,
            _ => Filter::Failed,
        };
        Some(Self { fixed, contig, pos: fixed.pos, id, alleles, filter, failed, info: cur })
    }

    /// The reference length of a record no END, SVLEN or LEN lengthens.
    fn reference(&self) -> &'a str {
        self.alleles.first().copied().unwrap_or_default()
    }
}

/// A FORMAT field the output keeps: every sample's values.
struct Col<'a> {
    out: u32,
    name: &'a SmolStr,
    shape: Shape,
    values: TypedValue<'a>,
}

// r[impl vcf_passthrough.transfer.validation]
/// The FORMAT fields of `indiv` that the output keeps, in record order.
fn columns<'a>(
    plan: &'a Plan,
    fixed: &Fixed,
    indiv: &'a [u8],
    seen: &mut FieldSet,
) -> Option<SmallVec<Col<'a>, 8>> {
    let mut cols = SmallVec::new();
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
                cols.push(Col { out: *out, name, shape: *shape, values });
            }
        }
    }
    cur.0.is_empty().then_some(cols)
}

/// Whether re-encoding reads `value` as `shape` before it drops the field.
fn readable(value: TypedValue<'_>, shape: Shape) -> bool {
    match shape {
        Shape::Flag => true,
        Shape::Int => value.numbers::<i32>().is_ok(),
        Shape::Float => value.numbers::<f32>().is_ok(),
        Shape::Str => value.str().is_ok(),
        Shape::Gt => false,
    }
}

// ── BCF to VCF text ────────────────────────────────────────────────────

/// The record of `shared` and `indiv` as a VCF line in `vcf.buf`.
fn text(
    vcf: &mut VcfEncoderFields<'_>,
    plan: &Plan,
    contig: &ContigId,
    shared: &[u8],
    indiv: &[u8],
    seen: &mut FieldSet,
) -> Option<()> {
    let mut site = Site::read(plan, contig, shared)?;
    let reference = site.reference();
    let buf = &mut *vcf.buf;
    let mut itoa = itoa::Buffer::new();
    buf.clear();
    buf.extend_from_slice(site.contig.name().as_bytes());
    buf.push(b'\t');
    buf.extend_from_slice(itoa.format(site.pos.saturating_add(1)).as_bytes());
    buf.push(b'\t');
    buf.extend_from_slice(if site.id.is_empty() { "." } else { site.id }.as_bytes());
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
    if site.fixed.qual == FLOAT_MISSING {
        buf.push(b'.');
    } else {
        write_float_g(buf, f32::from_bits(site.fixed.qual)).ok()?;
    }
    buf.push(b'\t');
    match site.filter {
        Filter::Missing => buf.push(b'.'),
        Filter::Pass => buf.extend_from_slice(b"PASS"),
        Filter::Failed => {
            for (i, filter) in site.failed.iter().enumerate() {
                if i > 0 {
                    buf.push(b';');
                }
                buf.extend_from_slice(filter.name().as_bytes());
            }
        }
    }
    buf.push(b'\t');

    seen.clear();
    let mut written = false;
    for _ in 0..site.fixed.n_info {
        let action = site.info.field(&plan.info, seen)?;
        let value = site.info.value()?;
        match action {
            Action::Reencode => return None,
            Action::Drop { shape } if readable(value, *shape) => {}
            Action::Drop { .. } => return None,
            Action::Copy { name, shape, .. } => {
                if written {
                    buf.push(b';');
                }
                written = true;
                buf.extend_from_slice(name.as_bytes());
                if *shape != Shape::Flag {
                    buf.push(b'=');
                    text_value(buf, value, *shape, b';')?;
                }
            }
        }
    }
    if !site.info.0.is_empty() {
        return None;
    }
    if !written {
        buf.push(b'.');
    }

    if plan.n_samples > 0 {
        let cols = columns(plan, &site.fixed, indiv, seen)?;
        buf.push(b'\t');
        for (i, col) in cols.iter().enumerate() {
            if i > 0 {
                buf.push(b':');
            }
            buf.extend_from_slice(col.name.as_bytes());
        }
        if cols.is_empty() {
            buf.push(b'.');
        }
        for sample in 0..plan.n_samples {
            buf.push(b'\t');
            for (i, col) in cols.iter().enumerate() {
                if i > 0 {
                    buf.push(b':');
                }
                text_value(buf, col.values.sample(sample)?, col.shape, b':')?;
            }
            if cols.is_empty() {
                buf.push(b'.');
            }
        }
    }
    buf.push(b'\n');
    vcf.tid = site.contig.tid();
    vcf.pos_0based = u32::try_from(site.pos).ok()?;
    vcf.rlen = u32::try_from(reference.len()).ok()?;
    Some(())
}

/// One value as VCF text: one INFO field's, or one sample's of a FORMAT
/// field, whose section separates fields with `sep`.
#[inline]
fn text_value(buf: &mut Vec<u8>, value: TypedValue<'_>, shape: Shape, sep: u8) -> Option<()> {
    let mut itoa = itoa::Buffer::new();
    match shape {
        Shape::Int => {
            let values = value.numbers::<i32>().ok()?;
            if values.len() == 0 {
                buf.push(b'.');
            }
            for (i, v) in values.enumerate() {
                if i > 0 {
                    buf.push(b',');
                }
                match v {
                    Some(v) if reserved_int(v).is_some() => return None,
                    Some(v) => buf.extend_from_slice(itoa.format(v).as_bytes()),
                    None => buf.push(b'.'),
                }
            }
        }
        Shape::Float => {
            let values = value.numbers::<f32>().ok()?;
            if values.len() == 0 {
                buf.push(b'.');
            }
            for (i, v) in values.enumerate() {
                if i > 0 {
                    buf.push(b',');
                }
                match v {
                    Some(v) if reserved_float(v).is_some() => return None,
                    Some(v) => write_float_g(buf, v).ok()?,
                    None => buf.push(b'.'),
                }
            }
        }
        Shape::Str => match value.str().ok()? {
            "" => buf.push(b'.'),
            s => Escape::Structure(sep).write(buf, s.as_bytes()),
        },
        // `columns` checked the elements: each is an allele and a phase bit.
        Shape::Gt => {
            let alleles = BcfVec::<i32>::new(value);
            if alleles.len() == 0 {
                buf.push(b'.');
            }
            for (i, v) in alleles.enumerate() {
                if i > 0 {
                    buf.push(if v.is_some_and(|v| v & 1 == 1) { b'|' } else { b'/' });
                }
                match v.and_then(|v| u16::try_from((v >> 1).saturating_sub(1)).ok()) {
                    Some(allele) => buf.extend_from_slice(itoa.format(allele).as_bytes()),
                    None => buf.push(b'.'),
                }
            }
        }
        Shape::Flag => return None,
    }
    Some(())
}

// ── BCF to BCF ─────────────────────────────────────────────────────────

/// The record of `shared` and `indiv` in `enc`'s two buffers, every value
/// encoded again by the writer's rules.
fn binary(
    enc: &mut BcfRecordEncoder<'_>,
    gts: &mut Vec<Genotype>,
    plan: &Plan,
    contig: &ContigId,
    shared: &[u8],
    indiv: &[u8],
    seen: &mut FieldSet,
) -> Option<()> {
    let mut site = Site::read(plan, contig, shared)?;
    let rlen = i32::try_from(site.reference().len()).ok()?;
    let buf = &mut *enc.shared_buf;
    buf.clear();
    enc.indiv_buf.clear();
    buf.extend_from_slice(&i32::try_from(site.contig.tid()).ok()?.to_le_bytes());
    buf.extend_from_slice(&site.pos.to_le_bytes());
    buf.extend_from_slice(&rlen.to_le_bytes());
    buf.extend_from_slice(&site.fixed.qual.to_le_bytes());
    // n_info, n_allele, n_fmt and n_sample: `emit_inner` writes them.
    buf.extend_from_slice(&[0; 8]);
    if site.id.is_empty() {
        encode_type_byte(buf, 0, BCF_BT_CHAR);
    } else {
        encode_typed_string(buf, site.id.as_bytes());
    }
    for allele in &site.alleles {
        encode_typed_string(buf, allele.as_bytes());
    }
    match site.filter {
        Filter::Missing => encode_type_byte(buf, 0, BCF_BT_NULL),
        Filter::Pass => encode_typed_int_vec(buf, &[0]),
        Filter::Failed => {
            let indices: Option<SmallVec<i32, 4>> =
                site.failed.iter().map(|f| i32::try_from(f.dict_idx()).ok()).collect();
            encode_typed_int_vec(buf, &indices?);
        }
    }

    seen.clear();
    let mut n_info = 0u16;
    for _ in 0..site.fixed.n_info {
        let action = site.info.field(&plan.info, seen)?;
        let value = site.info.value()?;
        match action {
            Action::Reencode => return None,
            Action::Drop { shape } if readable(value, *shape) => {}
            Action::Drop { .. } => return None,
            Action::Copy { out, shape, .. } => {
                encode_typed_int_key(buf, *out);
                binary_value(buf, value, *shape)?;
                n_info = n_info.checked_add(1)?;
            }
        }
    }
    if !site.info.0.is_empty() {
        return None;
    }

    let mut n_fmt = 0u8;
    if plan.n_samples > 0 {
        let buf = &mut *enc.indiv_buf;
        for col in columns(plan, &site.fixed, indiv, seen)? {
            encode_typed_int_key(buf, col.out);
            binary_column(buf, gts, &col)?;
            n_fmt = n_fmt.checked_add(1)?;
        }
    }
    enc.n_allele = site.fixed.n_allele;
    enc.n_alt = site.fixed.n_allele.saturating_sub(1);
    enc.n_info = n_info;
    enc.n_fmt = n_fmt;
    enc.tid = site.contig.tid();
    enc.pos_0based = site.pos;
    enc.rlen = rlen;
    Some(())
}

/// One INFO value after its key.
fn binary_value(buf: &mut Vec<u8>, value: TypedValue<'_>, shape: Shape) -> Option<()> {
    match shape {
        Shape::Flag => encode_type_byte(buf, 0, BCF_BT_NULL),
        Shape::Str => match value.str().ok()? {
            "" => encode_typed_string(buf, b"."),
            s => encode_typed_string(buf, s.as_bytes()),
        },
        Shape::Int => {
            let values = value.numbers::<i32>().ok()?;
            if values.len() == 0 {
                // A vector missing as a whole is one missing element.
                encode_type_byte(buf, 1, BCF_BT_INT8);
                buf.push(INT8_MISSING);
                return Some(());
            }
            let typ = int_type(|| values.clone().flatten())?;
            encode_type_byte(buf, values.len(), typ);
            for v in values {
                encode_int_value_or_missing(buf, v, typ);
            }
        }
        Shape::Float => {
            let values = value.numbers::<f32>().ok()?;
            encode_type_byte(buf, values.len().max(1), BCF_BT_FLOAT);
            if values.len() == 0 {
                f32::encode_missing(buf);
            }
            for v in values {
                float(buf, v)?;
            }
        }
        Shape::Gt => return None,
    }
    Some(())
}

/// The smallest type that holds every one of `values`; `None` for a
/// reserved value, which the encoder refuses.
fn int_type<I: Iterator<Item = i32>>(values: impl Fn() -> I) -> Option<u8> {
    let typ = smallest_int_type_iter(values());
    // Only an `int32` holds the reserved values.
    if typ == BCF_BT_INT32 && values().any(|v| reserved_int(v).is_some()) {
        return None;
    }
    Some(typ)
}

fn float(buf: &mut Vec<u8>, value: Option<f32>) -> Option<()> {
    match value {
        Some(v) if reserved_float(v).is_some() => return None,
        Some(v) => v.encode_bcf_as(buf, BCF_BT_FLOAT),
        None => f32::encode_missing(buf),
    }
    Some(())
}

/// A sample's string as a FORMAT column stores it: `.` for none.
fn stored_str(sample: TypedValue<'_>) -> Option<&str> {
    match sample.str().ok()? {
        "" => Some("."),
        s => Some(s),
    }
}

/// One FORMAT field's descriptor and every sample's values, after its key.
fn binary_column(buf: &mut Vec<u8>, gts: &mut Vec<Genotype>, col: &Col<'_>) -> Option<()> {
    let samples = || col.values.samples();
    match col.shape {
        Shape::Gt => {
            gts.clear();
            for sample in samples() {
                let alleles = BcfGt::new(sample, true);
                let mut gt = Genotype { alleles: SmallVec::new(), phased: SmallVec::new() };
                if !alleles.is_missing() {
                    for (i, a) in alleles.enumerate() {
                        if i > 0 {
                            gt.phased.push(a.phased);
                        }
                        gt.alleles.push(a.allele);
                    }
                }
                gts.push(gt);
            }
            encode_genotypes(buf, gts);
        }
        Shape::Int => {
            col.values.numbers::<i32>().ok()?;
            let ints = || samples().map(BcfVec::<i32>::new);
            // A sample without values holds one missing element.
            let width = ints().map(|v| v.len().max(1)).max()?;
            let typ = int_type(|| ints().flat_map(Iterator::flatten))?;
            encode_type_byte(buf, width, typ);
            for values in ints() {
                let len = values.len();
                if len == 0 {
                    encode_int_missing(buf, typ);
                }
                for v in values {
                    encode_int_value_or_missing(buf, v, typ);
                }
                for _ in len.max(1)..width {
                    encode_int_eov(buf, typ);
                }
            }
        }
        Shape::Float => {
            col.values.numbers::<f32>().ok()?;
            let floats = || samples().map(BcfVec::<f32>::new);
            let width = floats().map(|v| v.len().max(1)).max()?;
            encode_type_byte(buf, width, BCF_BT_FLOAT);
            for values in floats() {
                let len = values.len();
                if len == 0 {
                    f32::encode_missing(buf);
                }
                for v in values {
                    float(buf, v)?;
                }
                for _ in len.max(1)..width {
                    f32::encode_end_of_vector(buf);
                }
            }
        }
        Shape::Str => {
            // A sample without a string holds `.`, and the rest is NUL padding.
            let mut width = 0usize;
            for sample in samples() {
                width = width.max(stored_str(sample)?.len());
            }
            encode_type_byte(buf, width, BCF_BT_CHAR);
            for sample in samples() {
                let s = stored_str(sample)?;
                buf.extend_from_slice(s.as_bytes());
                buf.resize(buf.len().saturating_add(width.saturating_sub(s.len())), 0);
            }
        }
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

    use crate::vcf::reader::bcf_value::{TypedValue, read_typed_int};
    use crate::vcf::record_encoder::{InfoEncoder, InfoInt};
    use crate::vcf::{FullRecord, OutputFormat, Raw, VcfFile, Writer};
    use hegel::prelude::*;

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
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"a\">
##FORMAT=<ID=FO,Number=.,Type=Float,Description=\"f\">
##FORMAT=<ID=XS,Number=1,Type=String,Description=\"x\">
##contig=<ID=chr1,length=100000>
";

    /// A file without samples.
    fn sites_only() -> VcfFile {
        bcf_of(&format!(
            "{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t10\trs1\tA\tG\t30\tPASS\tDP=3;AF=0.5;DB;S1=a,b
chr1\t20\t.\tAC\tA,<DEL>\t.\tq10\tS1=x;DP=70000
chr1\t30\t.\tT\t.\t1.5\t.\t.
"
        ))
    }

    /// A file of three samples: mixed ploidy, vectors of several lengths,
    /// missing values and dropped trailing fields.
    fn three_samples() -> VcfFile {
        bcf_of(&format!(
            "{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC
chr1\t10\t.\tA\tG\t30\tPASS\tDP=3\tGT:DP:AD:FO:XS\t0/1:3:1,2:0.5,1.5:ab\t1|1:.:.:.:.\t.:300:0,70000:2:c
chr1\t20\t.\tAC\tA,<DEL>\t.\tq10\tAF=0.25,.\tGT:XS\t0/2\t1:long\t./.
chr1\t30\t.\tT\t.\t1.5\t.\t.\tDP\t1\t.\t-5
"
        ))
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

    // r[verify vcf_passthrough.transfer]
    // r[verify vcf_passthrough.transfer.validation]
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

    // r[verify vcf_passthrough.transfer]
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
        let ids = plan.info.len().max(plan.format.len());
        assert!(pending.seen.capacity() < ids + 64, "{} for {ids} ids", pending.seen.capacity());
    }

    // r[verify vcf_passthrough.transfer]
    /// The test file's records are all transferred, so the properties that
    /// compare the two paths compare two paths.
    #[test]
    fn plain_records_are_transferred() {
        let file = file();
        let records = records(&file);
        for format in FORMATS {
            let mut out = Vec::new();
            let mut writer = Writer::new(&mut out, format).write_header(file.header()).unwrap();
            for raw in &records {
                writer.copy_record(raw).unwrap().emit().unwrap();
            }
            assert_eq!(writer.transferred_records(), records.len() as u64, "{format:?}");
            writer.finish().unwrap();
        }
    }

    // r[verify vcf_passthrough.edit.lazy]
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
}
