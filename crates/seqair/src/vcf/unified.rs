//! Unified VCF/BCF writer with typestate enforcement.

use super::alleles::Alleles;
use super::bcf_encoding::*;
use super::encoder::{BcfRecordEncoder, BcfValue, ContigHandle, FieldTracker, Out};
use super::error::KeyKind;
use super::error::{RecordIdProblem, VcfError};
use super::field_set::FieldSet;
use super::header::{HeaderId, Number, VcfHeader};
use super::reader::rlen::{RlenColumns, RlenKeys, rlen};
use super::record::Genotype;
use super::record_encoder::{
    ContigId, FieldId, FilterId, FormatEncoder, FormatKey, InfoEncoder, InfoKey,
};
use super::writer::{needs_percent, percent_encode_into, push_percent, write_float_g};
use super::{IndexKind, OutputFormat};
use crate::bam::bgzf_writer::{BgzfSink, Compressors};
use crate::io::IndexBuilder;
use crate::io::{BgzfWriter, CompressionLevel};
use seqair_types::{Pos1, SmallVec, SmolStr};
use std::io::Write;
use std::marker::PhantomData;

// ── Writer state types ─────────────────────────────────────────────────

/// Writer state: header has not been written yet.
pub struct Unstarted;

/// Writer state: header has been written, ready to encode records.
pub struct Ready;

// ── Record encoder state types ─────────────────────────────────────────

// r[impl record_encoder.typestate_states+2]
/// Record state: fixed fields written, awaiting filter.
pub struct Begun;

/// Record state: filter written, INFO fields may be encoded.
pub struct Filtered;

/// Record state: sample count declared, FORMAT fields may be encoded.
pub struct WithSamples;

// r[impl vcf_passthrough.edit+4]
// r[impl vcf_passthrough.edit.alleles]
/// Record state: a copied record ([`Writer::copy_record`]), whose INFO and
/// FORMAT fields may be encoded, replaced or removed in any order.
pub struct Edit;

// r[verify vcf_passthrough.edit.alleles]
/// A copied record open for edits: see [`Writer::copy_record`]. Its alleles
/// are the input's: every `Number=A`, `R` and `G` field and every GT names
/// them, so nothing changes REF or ALT.
///
/// ```compile_fail,E0599
/// use seqair::vcf::{Alleles, RecordEdit};
///
/// fn realign(edit: &mut RecordEdit<'_>, alleles: &Alleles) {
///     // ERROR: a copy's alleles cannot be replaced
///     edit.set_alleles(alleles);
/// }
/// ```
pub type RecordEdit<'a> = RecordEncoder<'a, Edit>;

mod copy_all;
mod fused;
mod values;

pub(crate) use copy_all::Chunk;
pub use copy_all::{Copied, CopyAll, Keep};

use values::{
    Filters, bcf_float_column, bcf_floats, bcf_genotypes, bcf_ids, bcf_int_column, bcf_ints,
    bcf_str_column, text_floats, text_genotype, text_ids, text_ints as push_ints, text_qual,
    text_str,
};

mod phase {
    use super::{FieldId, RecordEncoder, VcfError};

    /// What makes [`InfoPhase`](super::InfoPhase) and
    /// [`FormatPhase`](super::FormatPhase) sealed, and brings the hooks
    /// along, so a bound on either is all the encoder's impls need.
    pub trait Sealed: Hooks {}
    impl Sealed for super::Filtered {}
    impl Sealed for super::WithSamples {}
    impl Sealed for super::Edit {}
    #[cfg(test)]
    impl Sealed for super::Reencoded {}

    /// What a record state does around the fields it takes. Each hook is
    /// `where Self: Sized`, so the traits above it stay dyn-compatible.
    pub trait Hooks {
        /// Called before a field is encoded or removed.
        fn before_field(_: &mut RecordEncoder<'_, Self>) -> Result<(), VcfError>
        where
            Self: Sized,
        {
            Ok(())
        }

        /// Called before a `Number=G` count is checked in a record that has
        /// encoded no GT: a state that knows the ploidies some other way
        /// sets them.
        fn ploidies(_: &mut RecordEncoder<'_, Self>) -> Result<(), VcfError>
        where
            Self: Sized,
        {
            Ok(())
        }

        /// What an encode's error becomes: a copy names its record.
        fn located(_: &RecordEncoder<'_, Self>, error: VcfError) -> VcfError
        where
            Self: Sized,
        {
            error
        }

        /// Whether the record takes FORMAT field `id`: a state whose record
        /// holds fields besides the encoded ones counts them too.
        fn format_room(enc: &mut RecordEncoder<'_, Self>, id: &FieldId) -> Result<(), VcfError>
        where
            Self: Sized,
        {
            let (count, present) = enc.inner.format_fields(id.dict_idx());
            super::format_room(count, present)
        }
    }
    impl Hooks for super::Filtered {}
    impl Hooks for super::WithSamples {}
    #[cfg(test)]
    impl Hooks for super::Reencoded {}
    // r[impl vcf_passthrough.edit+4]
    impl Hooks for super::Edit {
        /// The first edit of a copy clears the encoder's buffers: they hold
        /// the fields the caller encodes, and nothing of the stored record.
        #[inline]
        fn before_field(enc: &mut RecordEncoder<'_, Self>) -> Result<(), VcfError> {
            if !enc.record.pending.edited {
                enc.record.pending.begin_edits();
                enc.inner.begin_fields();
            }
            Ok(())
        }

        /// The stored record's GT ploidies, unless the caller removed GT.
        fn ploidies(enc: &mut RecordEncoder<'_, Self>) -> Result<(), VcfError> {
            super::fused::stored_ploidies(enc)
        }

        // r[impl vcf_passthrough.error_position]
        fn located(enc: &RecordEncoder<'_, Self>, error: VcfError) -> VcfError {
            enc.located(error)
        }

        /// The stored FORMAT fields the edits keep count with the encoded.
        fn format_room(enc: &mut RecordEncoder<'_, Self>, id: &FieldId) -> Result<(), VcfError> {
            super::fused::format_room(enc, id)
        }
    }
}

/// The record states that take INFO fields: [`Filtered`] and [`Edit`].
///
/// Code generic over the state needs no bound but this one (or
/// [`FormatPhase`]) to encode a field, and both traits are dyn-compatible:
///
/// ```
/// use seqair::vcf::{FormatInt, FormatPhase, InfoInt, InfoPhase, RecordEncoder, VcfError};
///
/// fn depth<S: InfoPhase>(enc: &mut RecordEncoder<'_, S>, dp: &InfoInt) -> Result<(), VcfError> {
///     dp.encode(enc, 1)
/// }
///
/// fn depths<S: FormatPhase>(
///     enc: &mut RecordEncoder<'_, S>,
///     dp: &FormatInt,
/// ) -> Result<(), VcfError> {
///     dp.encode(enc, &[1])
/// }
///
/// fn phases(_: &dyn InfoPhase, _: &dyn FormatPhase) {}
/// ```
pub trait InfoPhase: phase::Sealed {}
impl InfoPhase for Filtered {}
impl InfoPhase for Edit {}

/// The record states that take FORMAT fields: [`WithSamples`] and [`Edit`].
pub trait FormatPhase: phase::Sealed {}
impl FormatPhase for WithSamples {}
impl FormatPhase for Edit {}

/// A copy encoded field by field from the reader's values and then edited
/// in place: how every copy was written before the transfer, kept as what
/// the tests hold the transfer to (`passthrough/oracle.rs`).
#[cfg(test)]
pub struct Reencoded;
#[cfg(test)]
impl InfoPhase for Reencoded {}
#[cfg(test)]
impl FormatPhase for Reencoded {}

// ── Writer ─────────────────────────────────────────────────────────────

// r[impl record_encoder.writer]
// r[impl record_encoder.writer_typestate]
/// Unified VCF/BCF writer. Output format is selected at construction time.
///
/// See the [module documentation](self) for complete usage examples.
///
/// The legal order — and the guard for the two rejections below. Every name
/// they mention appears here in a use that has to compile, so renaming one
/// fails *this* example instead of quietly making them free:
///
/// ```
/// use seqair::vcf::{Alleles, ContigDef, OutputFormat, VcfHeader, Writer};
/// use seqair_types::{Base, Pos1};
/// use std::sync::Arc;
///
/// # fn main() -> Result<(), Box<dyn std::error::Error>> {
/// let mut builder = VcfHeader::builder();
/// let chr1 = builder.register_contig("chr1", ContigDef::new(Some(1_000)))?;
/// let header = Arc::new(builder.build()?);
///
/// let mut buf = Vec::new();
/// let writer = Writer::new(&mut buf, OutputFormat::Vcf);
/// let mut writer = writer.write_header(&header)?;
///
/// let alleles = Alleles::snv(Base::A, Base::T)?;
/// let pos = Pos1::new(100).expect("100 is a valid 1-based position");
/// let enc = writer.begin_record(&chr1, pos, &alleles, None)?;
/// enc.filter_pass().begin_samples().emit()?;
/// # Ok(())
/// # }
/// ```
///
/// `begin_record` is only available after the header has been written:
///
/// ```compile_fail,E0599
/// use seqair::vcf::{Alleles, ContigDef, OutputFormat, VcfHeader, Writer};
/// use seqair_types::{Base, Pos1};
///
/// # fn main() -> Result<(), Box<dyn std::error::Error>> {
/// let mut builder = VcfHeader::builder();
/// let chr1 = builder.register_contig("chr1", ContigDef::new(Some(1_000)))?;
/// let alleles = Alleles::snv(Base::A, Base::T)?;
/// let pos = Pos1::new(100).expect("100 is a valid 1-based position");
///
/// let mut buf = Vec::new();
/// let mut writer = Writer::new(&mut buf, OutputFormat::Vcf);
/// // ERROR: begin_record requires Writer<_, Ready>, not Unstarted
/// writer.begin_record(&chr1, pos, &alleles, None)?;
/// # Ok(())
/// # }
/// ```
///
/// `write_header` cannot be called twice:
///
/// ```compile_fail,E0599
/// use seqair::vcf::{OutputFormat, VcfHeader, Writer};
/// use std::sync::Arc;
///
/// # fn main() -> Result<(), Box<dyn std::error::Error>> {
/// let header = Arc::new(VcfHeader::builder().build()?);
/// let mut buf = Vec::new();
/// let writer = Writer::new(&mut buf, OutputFormat::Vcf);
/// let writer = writer.write_header(&header)?;
/// // ERROR: write_header is on Unstarted, not Ready
/// writer.write_header(&header)?;
/// # Ok(())
/// # }
/// ```
pub struct Writer<W: Write, S = Unstarted> {
    inner: WriterInner<Output<W>>,
    /// Contig names in rid order, captured from the header. Empty for plain
    /// VCF; used to label the coordinate index returned by [`Writer::finish`].
    contig_names: Vec<SmolStr>,
    /// The written header's id, set by `write_header`: `begin_record` refuses
    /// a contig resolved from another header.
    pub(crate) header: Option<HeaderId>,
    /// BGZF settings for `VcfGz` and `Bcf`, applied by `write_header`.
    compression: Compression,
    /// The index `VcfGz` co-produces; `Bcf` takes only CSI.
    index_kind: IndexKind,
    /// Per-record state outside the format's encoder, reused across records.
    pub(crate) record: RecordState,
    _state: PhantomData<S>,
}

/// What a record carries besides its bytes, for checks and for its length.
#[derive(Default)]
pub(crate) struct RecordState {
    rlen: RlenState,
    /// Each sample's GT ploidy once GT is encoded, for `Number=G` counts
    /// (`r[record_encoder.count_check+3]`); empty before GT.
    pub(crate) ploidies: Vec<usize>,
    /// Buffers the test oracle gathers values in.
    #[cfg(test)]
    pub(crate) copy: super::passthrough::oracle::CopyScratch,
    /// The written header and the field map `copy_record` built from it.
    pub(crate) implicit: super::passthrough::ImplicitMap,
    /// The record a copy has stored and not encoded yet.
    pub(crate) pending: super::passthrough::Pending,
}

impl RecordState {
    /// The state of a fresh writer of the same header.
    fn detached(&self) -> Self {
        let implicit = self.implicit.same_output();
        let rlen = implicit.output().map(|header| RlenState::new(header)).unwrap_or_default();
        Self { rlen, implicit, ..Self::default() }
    }

    fn begin(&mut self, alleles: &Alleles) {
        self.ploidies.clear();
        self.rlen.begin(alleles);
    }
}

// r[impl record_encoder.rlen]
/// The record's INFO END/SVLEN and FORMAT LEN as VCF text, the only fields
/// besides REF that change its length, kept for [`rlen`] at `emit`.
#[derive(Default)]
struct RlenState {
    keys: RlenKeys,
    /// Dictionary indices of the three, where the header declares them
    /// `Type=Integer` (`None` otherwise: they cannot change the length).
    end: Option<u32>,
    svlen: Option<u32>,
    len: Option<u32>,
    /// The record's REF and ALT columns, written only when one of the three is declared.
    reference: Vec<u8>,
    alt: Vec<u8>,
    /// `END=…`, `SVLEN=…` and `LEN\t…\t…` as encoded; empty if not encoded.
    end_text: Vec<u8>,
    svlen_text: Vec<u8>,
    len_text: Vec<u8>,
    info: Vec<u8>,
}

impl RlenState {
    fn new(header: &VcfHeader) -> Self {
        let keys = RlenKeys::from_header(header);
        let idx = |declared: bool, name: &str| {
            let i = header.string_map().get(name).filter(|_| declared)?;
            u32::try_from(i).ok()
        };
        Self {
            end: idx(keys.end, "END"),
            svlen: idx(keys.svlen, "SVLEN"),
            len: idx(keys.len, "LEN"),
            keys,
            ..Self::default()
        }
    }

    fn declared(&self) -> bool {
        self.end.is_some() || self.svlen.is_some() || self.len.is_some()
    }

    /// Forget the three fields of the record before, for a record whose
    /// alleles are not known yet ([`Self::set_alleles`]).
    fn clear_fields(&mut self) {
        self.end_text.clear();
        self.svlen_text.clear();
        self.len_text.clear();
    }

    /// The REF and ALT columns of the record, as [`Self::begin`] takes
    /// them from its alleles.
    fn set_alleles<'s>(&mut self, reference: &str, alts: impl Iterator<Item = &'s str>) {
        if self.declared() {
            self.reference.clear();
            self.reference.extend_from_slice(reference.as_bytes());
            self.alt.clear();
            for (i, alt) in alts.enumerate() {
                if i > 0 {
                    self.alt.push(b',');
                }
                self.alt.extend_from_slice(alt.as_bytes());
            }
            if self.alt.is_empty() {
                self.alt.push(b'.');
            }
        }
    }

    /// One more sample's values of FORMAT LEN, as VCF text writes them.
    fn len_sample(&mut self, values: &[u8]) {
        self.len_text.push(b'\t');
        self.len_text.extend_from_slice(values);
    }

    fn begin(&mut self, alleles: &Alleles) {
        self.clear_fields();
        if self.declared() {
            self.reference.clear();
            alleles.write_ref_into(&mut self.reference);
            self.alt.clear();
            if alleles.write_alts_into(&mut self.alt) == 0 {
                self.alt.push(b'.');
            }
        }
    }

    /// The buffer an INFO field's values go into, `END=`/`SVLEN=` written,
    /// if it is one the length depends on.
    fn info_target(&mut self, dict_idx: u32) -> Option<&mut Vec<u8>> {
        let (buf, key): (&mut Vec<u8>, &[u8]) = if self.end == Some(dict_idx) {
            (&mut self.end_text, b"END=")
        } else if self.svlen == Some(dict_idx) {
            (&mut self.svlen_text, b"SVLEN=")
        } else {
            return None;
        };
        buf.clear();
        buf.extend_from_slice(key);
        Some(buf)
    }

    // r[impl vcf_passthrough.edit.remove+2]
    /// Forget INFO field `dict_idx` if the length depends on it.
    fn forget_info(&mut self, dict_idx: u32) {
        if self.end == Some(dict_idx) {
            self.end_text.clear();
        }
        if self.svlen == Some(dict_idx) {
            self.svlen_text.clear();
        }
    }

    // r[impl vcf_passthrough.edit.remove+2]
    /// Forget FORMAT field `dict_idx` if it is LEN.
    fn forget_format(&mut self, dict_idx: u32) {
        if self.len == Some(dict_idx) {
            self.len_text.clear();
        }
    }

    /// The buffer FORMAT LEN's samples go into, each after a TAB.
    fn format_target(&mut self, dict_idx: u32) -> Option<&mut Vec<u8>> {
        if self.len != Some(dict_idx) {
            return None;
        }
        self.len_text.clear();
        self.len_text.extend_from_slice(b"LEN");
        Some(&mut self.len_text)
    }

    /// The record's reference length: `ref_len` (REF's) unless it encoded one
    /// of the three, else what a reader computes from the record's text.
    fn compute(&mut self, pos_0based: i64, ref_len: i64) -> i64 {
        if self.end_text.is_empty() && self.svlen_text.is_empty() && self.len_text.is_empty() {
            return ref_len;
        }
        self.info.clear();
        self.info.extend_from_slice(&self.end_text);
        if !self.end_text.is_empty() && !self.svlen_text.is_empty() {
            self.info.push(b';');
        }
        self.info.extend_from_slice(&self.svlen_text);
        if self.info.is_empty() {
            self.info.push(b'.');
        }
        let cols = RlenColumns {
            reference: &self.reference,
            alt: &self.alt,
            info: &self.info,
            format: &self.len_text,
        };
        rlen(&cols, self.keys, pos_0based)
    }
}

#[derive(Debug, Clone, Default)]
struct Compression {
    level: CompressionLevel,
    workers: Compressors,
}

// r[impl vcf_writer.buffered_output]
/// Capacity of the plain-VCF output buffer.
const PLAIN_OUTPUT_BUFFER: usize = 128 * 1024;

// r[impl vcf_writer.buffered_output]
/// Plain VCF's buffered sink. Dropped without [`into_inner`](Self::into_inner),
/// it flushes and logs a failure — `BufWriter`'s own drop would discard the
/// error, and with it up to a buffer's worth of records, without a word.
pub(crate) struct PlainOutput<W: Write>(Option<std::io::BufWriter<W>>);

impl<W: Write> PlainOutput<W> {
    fn new(inner: W) -> Self {
        Self(Some(std::io::BufWriter::with_capacity(PLAIN_OUTPUT_BUFFER, inner)))
    }

    /// Flush the buffer and then the sink, and hand the sink back.
    fn into_inner(mut self) -> Result<W, VcfError> {
        let Some(buffered) = self.0.take() else {
            return Err(VcfError::Io(std::io::ErrorKind::NotConnected.into()));
        };
        let mut inner = buffered.into_inner().map_err(|e| VcfError::Io(e.into_error()))?;
        inner.flush().map_err(VcfError::Io)?;
        Ok(inner)
    }
}

// The `None` arms are unreachable: only `into_inner` empties the option, and it
// consumes `self`.
impl<W: Write> Write for PlainOutput<W> {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        match &mut self.0 {
            Some(w) => w.write(buf),
            None => Err(std::io::ErrorKind::NotConnected.into()),
        }
    }

    fn write_all(&mut self, buf: &[u8]) -> std::io::Result<()> {
        match &mut self.0 {
            Some(w) => w.write_all(buf),
            None => Err(std::io::ErrorKind::NotConnected.into()),
        }
    }

    fn flush(&mut self) -> std::io::Result<()> {
        match &mut self.0 {
            Some(w) => w.flush(),
            None => Ok(()),
        }
    }
}

impl<W: Write> Drop for PlainOutput<W> {
    fn drop(&mut self) {
        if let Some(w) = &mut self.0
            && let Err(e) = w.flush()
        {
            tracing::warn!("vcf::Writer dropped without finish(): flushing VCF output failed: {e}");
        }
    }
}

/// Where a writer's records go.
#[expect(clippy::large_enum_variant, reason = "one per writer, never moved per record")]
pub(crate) enum Output<W: Write> {
    Plain(PlainOutput<W>),
    Bgzf { bgzf: BgzfSink<W>, index: Option<IndexBuilder> },
}

/// What a writer's encoders write their records to: a [`Writer`]'s
/// output, or the [`Chunk`] a `copy_all` job writes into.
pub(crate) trait RecordOut {
    fn out(&mut self) -> Out<'_>;
}

impl<W: Write> RecordOut for Output<W> {
    fn out(&mut self) -> Out<'_> {
        match self {
            Self::Plain(output) => Out::Plain(output),
            Self::Bgzf { bgzf, index } => Out::Bgzf { bgzf, index: index.as_mut() },
        }
    }
}

/// A format's record buffers, and where its records go.
pub(crate) enum WriterInner<O> {
    /// VCF text, plain or BGZF-compressed.
    Vcf {
        output: O,
        buf: Vec<u8>,
        fmt_keys: Vec<SmolStr>,
        sample_bufs: Vec<Vec<u8>>,
        n_samples: u32,
        info_tracker: FieldTracker,
        fmt_seen: FieldSet,
    },
    Bcf {
        output: O,
        shared_buf: Vec<u8>,
        indiv_buf: Vec<u8>,
        n_samples: u32,
        info_tracker: FieldTracker,
        fmt_tracker: FieldTracker,
    },
}

impl<O: RecordOut> WriterInner<O> {
    fn vcf(output: O, n_samples: u32) -> Self {
        Self::Vcf {
            output,
            buf: Vec::with_capacity(4096),
            fmt_keys: Vec::with_capacity(8),
            sample_bufs: Vec::new(),
            n_samples,
            info_tracker: FieldTracker::default(),
            fmt_seen: FieldSet::default(),
        }
    }

    fn bcf(output: O, n_samples: u32) -> Self {
        Self::Bcf {
            output,
            shared_buf: Vec::with_capacity(4096),
            indiv_buf: Vec::with_capacity(4096),
            n_samples,
            info_tracker: FieldTracker::default(),
            fmt_tracker: FieldTracker::default(),
        }
    }

    /// The same format's buffers, empty, writing to `output`.
    fn like<P: RecordOut>(&self, output: P) -> WriterInner<P> {
        match self {
            Self::Vcf { n_samples, .. } => WriterInner::vcf(output, *n_samples),
            Self::Bcf { n_samples, .. } => WriterInner::bcf(output, *n_samples),
        }
    }

    /// These buffers, writing to what `f` makes of the output.
    fn map_output<P, E>(self, f: impl FnOnce(O) -> Result<P, E>) -> Result<WriterInner<P>, E> {
        Ok(match self {
            Self::Vcf { output, buf, fmt_keys, sample_bufs, n_samples, info_tracker, fmt_seen } => {
                WriterInner::Vcf {
                    output: f(output)?,
                    buf,
                    fmt_keys,
                    sample_bufs,
                    n_samples,
                    info_tracker,
                    fmt_seen,
                }
            }
            Self::Bcf { output, shared_buf, indiv_buf, n_samples, info_tracker, fmt_tracker } => {
                WriterInner::Bcf {
                    output: f(output)?,
                    shared_buf,
                    indiv_buf,
                    n_samples,
                    info_tracker,
                    fmt_tracker,
                }
            }
        })
    }

    fn output(&mut self) -> &mut O {
        match self {
            Self::Vcf { output, .. } | Self::Bcf { output, .. } => output,
        }
    }

    // r[impl record_encoder.buffer_reuse]
    // r[impl bcf_writer.buffer_reuse]
    /// An encoder over the writer's buffers, holding no record yet:
    /// [`EncoderInner::begin`] starts one.
    fn encoder(&mut self) -> EncoderInner<'_> {
        match self {
            Self::Bcf { output, shared_buf, indiv_buf, n_samples, info_tracker, fmt_tracker } => {
                EncoderInner::Bcf(BcfRecordEncoder {
                    shared_buf,
                    indiv_buf,
                    out: output.out(),
                    n_allele: 0,
                    n_alt: 0,
                    n_info: 0,
                    n_fmt: 0,
                    n_sample: *n_samples,
                    tid: 0,
                    pos_0based: 0,
                    rlen: 0,
                    alleles_start: 0,
                    editing: false,
                    info_tracker,
                    fmt_tracker,
                })
            }
            Self::Vcf { output, buf, fmt_keys, sample_bufs, n_samples, info_tracker, fmt_seen } => {
                EncoderInner::Vcf(VcfEncoderFields::new(
                    buf,
                    fmt_keys,
                    sample_bufs,
                    output.out(),
                    *n_samples,
                    info_tracker,
                    fmt_seen,
                ))
            }
        }
    }
}

// r[impl record_encoder.writer_new+2]
impl<W: Write> Writer<W> {
    /// Create a writer for the given output format. No header is needed at this point.
    pub fn new(inner: W, format: OutputFormat) -> Self {
        let bgzf =
            |inner| Output::Bgzf { bgzf: BgzfSink::Serial(BgzfWriter::new(inner)), index: None };
        let inner = match format {
            OutputFormat::Vcf => WriterInner::vcf(Output::Plain(PlainOutput::new(inner)), 0),
            OutputFormat::VcfGz => WriterInner::vcf(bgzf(inner), 0),
            OutputFormat::Bcf => WriterInner::bcf(bgzf(inner), 0),
        };
        Writer {
            inner,
            contig_names: Vec::new(),
            header: None,
            compression: Compression::default(),
            index_kind: IndexKind::default(),
            record: RecordState::default(),
            _state: PhantomData,
        }
    }

    // r[impl record_encoder.index_kind]
    /// The coordinate index a `VcfGz` writer co-produces: [`IndexKind::Csi`]
    /// (the default) or [`IndexKind::Tbi`]. BCF is indexed by CSI only:
    /// [`write_header`](Self::write_header) refuses `Tbi` for it with
    /// [`VcfError::TbiForBcf`]. Plain VCF is not indexed and ignores this.
    ///
    /// A TBI addresses positions below 2^29 only; a record that ends past it
    /// fails its `emit` with [`IndexError::BeyondIndexRange`](crate::io::IndexError::BeyondIndexRange).
    #[must_use]
    pub fn index_kind(mut self, kind: IndexKind) -> Self {
        self.index_kind = kind;
        self
    }

    // r[impl record_encoder.compression_level]
    /// BGZF compression level for `VcfGz` and `Bcf`. Defaults to
    /// [`CompressionLevel::Level6`], htslib's default. Plain VCF is not
    /// compressed and ignores this.
    #[must_use]
    pub fn compression_level(mut self, level: CompressionLevel) -> Self {
        self.compression.level = level;
        self
    }

    // r[impl record_encoder.compression_threads+3]
    /// Compress BGZF blocks (`VcfGz`, `Bcf`) on `threads` threads of the
    /// writer's own (a rayon pool it starts in
    /// [`write_header`](Self::write_header), which reports a failure to start
    /// it, before writing anything, and drops `W`). Defaults to `0`:
    /// compress on the calling thread. Plain VCF is not compressed and
    /// ignores this.
    ///
    /// The calling thread keeps encoding records and writes the compressed
    /// blocks in order, so the output — and the coordinate index — is
    /// byte-identical to the single-threaded writer's.
    #[must_use]
    pub fn compression_threads(mut self, threads: usize) -> Self {
        self.compression.workers = Compressors::threads(threads);
        self
    }

    // r[impl record_encoder.compression_threads+3]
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
        self.compression.workers = Compressors::threads_in(threads, pool.into());
        self
    }

    /// Rebuild the BGZF sink, still unwritten, with the configured settings.
    fn apply_compression(self) -> Result<Self, VcfError> {
        let Compression { level, workers } = &self.compression;
        if *level == CompressionLevel::default() && matches!(workers, Compressors::Inline) {
            return Ok(self);
        }
        let (level, workers) = (*level, workers.clone());
        let Writer { inner, contig_names, header, compression, index_kind, record, _state } = self;
        let inner = inner.map_output(|output| match output {
            Output::Bgzf { bgzf, index } => {
                Ok(Output::Bgzf { bgzf: bgzf.with_compression(level, workers)?, index })
            }
            plain => Ok::<_, VcfError>(plain),
        })?;
        Ok(Writer { inner, contig_names, header, compression, index_kind, record, _state })
    }

    // r[impl record_encoder.write_header+2]
    /// Write the file header. Consumes the `Unstarted` writer and returns `Ready`.
    pub fn write_header(self, header: &VcfHeader) -> Result<Writer<W, Ready>, VcfError> {
        // r[impl record_encoder.index_kind]
        if self.index_kind == IndexKind::Tbi && matches!(self.inner, WriterInner::Bcf { .. }) {
            return Err(VcfError::TbiForBcf);
        }
        let mut writer = self.apply_compression()?;
        // r[impl vcf_header.serialization+2]
        let header_text = match writer.inner {
            WriterInner::Bcf { .. } => header.to_bcf_text(),
            _ => header.to_vcf_text(),
        };
        // Indexed by rid: a parsed header's contig dictionary may have holes.
        let n_refs = header.contig_map().len();
        // Only compressed output is indexed; plain VCF needs no contig names.
        let contig_names: Vec<SmolStr> = match writer.inner.output() {
            Output::Plain(_) => Vec::new(),
            // A hole names no contig and no record can use its rid; the index
            // needs a name per rid, so it gets an empty one.
            Output::Bgzf { .. } => (0..n_refs)
                .map(|rid| header.contig_map().name(rid).map(SmolStr::from).unwrap_or_default())
                .collect(),
        };
        #[expect(
            clippy::cast_possible_truncation,
            reason = "sample count bounded by VcfHeader builder; realistic files have <100 samples"
        )]
        let header_n_samples = header.samples().len() as u32;
        // The longest reference decides how deep the CSI has to bin. A header
        // with contigs but no declared lengths is `None`, which takes htslib's
        // assumption rather than a guess of ours; an empty header indexes
        // nothing, so its depth is immaterial and stays at the BAI default.
        let max_ref_len: Option<u64> = if header.contig_defs().is_empty() {
            Some(0)
        } else {
            header.contig_defs().values().filter_map(|contig| contig.length).max()
        };

        let is_bcf = matches!(writer.inner, WriterInner::Bcf { .. });
        match &mut writer.inner {
            WriterInner::Vcf { n_samples, .. } | WriterInner::Bcf { n_samples, .. } => {
                *n_samples = header_n_samples;
            }
        }
        match writer.inner.output() {
            Output::Plain(output) => {
                output.write_all(header_text.as_bytes()).map_err(VcfError::Io)?;
            }
            Output::Bgzf { bgzf, index } if is_bcf => {
                // r[impl bcf_writer.magic]
                bgzf.write_all(b"BCF\x02\x02")?;
                let l_text = header_text.len().checked_add(1).ok_or(VcfError::HeaderTooLarge)?;
                let l_text_u32 = u32::try_from(l_text).map_err(|_| VcfError::HeaderTooLarge)?;
                bgzf.write_all(&l_text_u32.to_le_bytes())?;
                bgzf.write_all(header_text.as_bytes())?;
                bgzf.write_all(&[0u8])?;
                *index = Some(IndexBuilder::csi(n_refs, 14, max_ref_len, bgzf.index_offset()));
            }
            Output::Bgzf { bgzf, index } => {
                bgzf.write_all(header_text.as_bytes())?;
                *index = Some(match writer.index_kind {
                    IndexKind::Csi => {
                        IndexBuilder::csi(n_refs, 14, max_ref_len, bgzf.index_offset())
                    }
                    IndexKind::Tbi => IndexBuilder::tbi(n_refs, bgzf.index_offset()),
                });
            }
        }

        Ok(Writer {
            inner: writer.inner,
            contig_names,
            header: Some(header.id()),
            compression: writer.compression,
            index_kind: writer.index_kind,
            record: RecordState {
                rlen: RlenState::new(header),
                implicit: super::passthrough::ImplicitMap::new(header),
                ..RecordState::default()
            },
            _state: PhantomData,
        })
    }
}

/// What copies are encoded with: a format's buffers and output, the
/// record's state, and the written header's id. A [`Writer`]'s, or a
/// `copy_all` job's.
pub(crate) struct Encoding<'a, O> {
    pub(crate) inner: &'a mut WriterInner<O>,
    pub(crate) record: &'a mut RecordState,
    pub(crate) header: Option<HeaderId>,
}

impl<'a, O: RecordOut> Encoding<'a, O> {
    // r[impl vcf_passthrough.edit.lazy+3]
    /// An edit of a copy, the record it copies stored in `pending`;
    /// `header` is the written one.
    pub(crate) fn edit(self, header: HeaderId) -> RecordEdit<'a> {
        self.editing(header)
    }

    /// An encoder in a state whose replacements are not warned of, with no
    /// record begun.
    fn editing<S>(self, header: HeaderId) -> RecordEncoder<'a, S> {
        let mut inner = self.inner.encoder();
        match &mut inner {
            EncoderInner::Bcf(e) => e.editing = true,
            EncoderInner::Vcf(v) => v.editing = true,
        }
        self.record.ploidies.clear();
        self.record.rlen.clear_fields();
        self.record.pending.edited = false;
        RecordEncoder { inner, header, record: self.record, _state: PhantomData }
    }
}

impl<W: Write> Writer<W, Ready> {
    // r[impl record_encoder.begin_record]
    /// Begin encoding a new record. Returns an encoder in the `Begun` state.
    pub fn begin_record(
        &mut self,
        contig: &ContigId,
        pos: Pos1,
        alleles: &Alleles,
        qual: Option<f32>,
    ) -> Result<RecordEncoder<'_, Begun>, VcfError> {
        // r[impl vcf_values.header_brand+2]
        if self.header != Some(contig.header) {
            return Err(VcfError::ForeignKey { name: contig.name.clone() });
        }
        // r[impl record_encoder.reserved_rejection+2]
        // A QUAL whose bits are the float MISSING marker would read back as an
        // absent QUAL — indistinguishable from `None`.
        reject_reserved_floats("QUAL", qual)?;
        self.record.begin(alleles);
        let mut inner = self.inner.encoder();
        inner.begin(contig, pos, alleles, qual)?;

        Ok(RecordEncoder {
            inner,
            header: contig.header,
            record: &mut self.record,
            _state: PhantomData,
        })
    }

    /// The parts of the writer a copy encodes with.
    pub(crate) fn encoding(&mut self) -> Encoding<'_, Output<W>> {
        Encoding { inner: &mut self.inner, record: &mut self.record, header: self.header }
    }

    /// The oracle's encoder (`passthrough/oracle.rs`).
    #[cfg(test)]
    pub(crate) fn reencoded(&mut self, header: HeaderId) -> RecordEncoder<'_, Reencoded> {
        self.encoding().editing(header)
    }

    // r[impl record_encoder.finish+2]
    /// Finalize the writer, returning the inner writer and an optional
    /// [`CoordinateIndex`].
    ///
    /// For VCF.gz and BCF, all buffered data is flushed and the BGZF EOF marker
    /// is written before this returns — the caller does not need to flush `W`.
    /// The index is `Some` for `VcfGz`/`Bcf` and `None` for plain VCF; it is
    /// self-describing, so callers write it with [`CoordinateIndex::write`]
    /// without choosing a serializer or re-supplying contig names.
    pub fn finish(self) -> Result<(W, Option<CoordinateIndex>), VcfError> {
        let contig_names = self.contig_names;
        let (output, format, kind) = match self.inner {
            WriterInner::Vcf { output, .. } => (output, OutputFormat::VcfGz, self.index_kind),
            WriterInner::Bcf { output, .. } => (output, OutputFormat::Bcf, IndexKind::Csi),
        };
        match output {
            // r[impl vcf_writer.buffered_output]
            Output::Plain(output) => Ok((output.into_inner()?, None)),
            Output::Bgzf { mut bgzf, mut index } => {
                // r[impl vcf_writer.finish+2]
                // r[impl bcf_writer.finish]
                // r[impl vcf_writer.index_amend_last]
                // End the last block first, so the index ends at the next
                // block's start, as htslib's `sam_idx_save` does.
                if let Some(ref mut idx) = index {
                    bgzf.flush_if_needed(usize::MAX)?;
                    let voff = bgzf.index_offset();
                    idx.amend_last(voff);
                    idx.finish(voff)?;
                }
                let inner = bgzf.finish(index.as_mut())?;
                let index =
                    index.map(|builder| CoordinateIndex { builder, format, kind, contig_names });
                Ok((inner, index))
            }
        }
    }
}

/// A finalized coordinate index for a VCF.gz or BCF file, ready to serialize.
///
/// Returned by [`Writer::finish`] for compressed output. It bundles the
/// [`IndexBuilder`], the [`OutputFormat`], and the contig names in rid order, so
/// callers serialize with one [`write`](Self::write) call instead of selecting
/// the right `IndexBuilder` method and re-supplying names and ref counts.
///
/// Convention: the index lives next to the data file with [`suffix`](Self::suffix)
/// appended (e.g. `calls.bcf` → `calls.bcf.csi`, `calls.vcf.gz` → `calls.vcf.gz.tbi`
/// for a writer set to [`IndexKind::Tbi`]).
///
/// ```
/// use seqair_types::{Base, Pos1};
/// use seqair::vcf::{Alleles, ContigDef, CoordinateIndex, OutputFormat, VcfHeader, Writer};
/// use std::sync::Arc;
///
/// # fn main() -> Result<(), Box<dyn std::error::Error>> {
/// let mut builder = VcfHeader::builder();
/// let chr1 = builder.register_contig("chr1", ContigDef::new(Some(1000)))?;
/// let header = Arc::new(builder.build()?);
///
/// let mut bcf = Vec::new();
/// let mut writer = Writer::new(&mut bcf, OutputFormat::Bcf).write_header(&header)?;
/// let alleles = Alleles::snv(Base::A, Base::T)?;
/// writer
///     .begin_record(&chr1, Pos1::new(100).unwrap(), &alleles, Some(30.0))?
///     .filter_pass()
///     .emit()?;
///
/// // Compressed output yields an index from finish(); plain VCF yields `None`.
/// let (_, index) = writer.finish()?;
/// let index = index.expect("BCF output is indexed");
///
/// // Write it next to the data file, e.g. `calls.bcf.{suffix}`:
/// assert_eq!(index.suffix(), "csi");
/// let mut csi = Vec::new();
/// index.write(&mut csi)?;
/// assert!(!csi.is_empty());
/// # Ok(()) }
/// ```
pub struct CoordinateIndex {
    builder: IndexBuilder,
    format: OutputFormat,
    kind: IndexKind,
    contig_names: Vec<SmolStr>,
}

impl CoordinateIndex {
    /// Which index this is: what the writer was set to for VCF.gz, CSI for BCF.
    pub fn kind(&self) -> IndexKind {
        self.kind
    }

    /// The index file's suffix, without the dot: it lives at
    /// `<data path>.<suffix>` ([`IndexKind::suffix`] of [`kind`](Self::kind)).
    pub fn suffix(&self) -> &'static str {
        self.kind.suffix()
    }

    // r[impl record_encoder.finish+2]
    /// Serialize the index (BGZF-compressed) to `writer`, choosing the correct
    /// on-disk format: TBI, or CSI with tabix metadata, for VCF.gz; plain CSI
    /// for BCF.
    pub fn write<W: Write>(&self, writer: W) -> Result<(), VcfError> {
        match (self.format, self.kind) {
            (OutputFormat::VcfGz, IndexKind::Tbi) => {
                self.builder.write_tbi(writer, &self.contig_names)?;
            }
            (OutputFormat::VcfGz, IndexKind::Csi) => {
                self.builder.write_csi_tabix(writer, &self.contig_names)?;
            }
            (OutputFormat::Bcf, _) => {
                self.builder.write_csi(writer, self.contig_names.len(), &[])?;
            }
            // finish() never builds a CoordinateIndex for plain VCF.
            (OutputFormat::Vcf, _) => {}
        }
        Ok(())
    }

    /// Serialize the index to `path`, creating or truncating the file.
    pub fn write_to_path(&self, path: impl AsRef<std::path::Path>) -> Result<(), VcfError> {
        let file = std::fs::File::create(path).map_err(VcfError::Io)?;
        self.write(std::io::BufWriter::new(file))
    }

    /// Borrow the underlying [`IndexBuilder`] for direct serialization (e.g. to
    /// compare formats in tests).
    pub fn builder(&self) -> &IndexBuilder {
        &self.builder
    }

    /// Consume the index, returning the underlying [`IndexBuilder`].
    pub fn into_builder(self) -> IndexBuilder {
        self.builder
    }
}

// ── VCF text encoder fields ────────────────────────────────────────────

struct VcfEncoderFields<'a> {
    buf: &'a mut Vec<u8>,
    fmt_keys: &'a mut Vec<SmolStr>,
    sample_bufs: &'a mut Vec<Vec<u8>>,
    output: Out<'a>,
    n_allele: u16,
    n_alt: u16,
    info_count: u16,
    tid: u32,
    pos_0based: u32,
    rlen: u32,
    /// The ID column's bytes in `buf`, which `RecordEncoder::ids` replaces.
    id_range: (usize, usize),
    n_samples: u32,
    filter_written: bool,
    /// A passthrough edit (`r[vcf_passthrough.edit+4]`): replacing a field
    /// is the point, so a duplicate is not warned of.
    editing: bool,
    info_tracker: &'a mut FieldTracker,
    /// The `dict_idx` of every FORMAT field in `fmt_keys`, so the common
    /// first-write path needs no name comparison.
    fmt_seen: &'a mut FieldSet,
}

impl<'a> VcfEncoderFields<'a> {
    fn new(
        buf: &'a mut Vec<u8>,
        fmt_keys: &'a mut Vec<SmolStr>,
        sample_bufs: &'a mut Vec<Vec<u8>>,
        output: Out<'a>,
        n_samples: u32,
        info_tracker: &'a mut FieldTracker,
        fmt_seen: &'a mut FieldSet,
    ) -> Self {
        Self {
            buf,
            fmt_keys,
            sample_bufs,
            output,
            n_allele: 0,
            n_alt: 0,
            info_count: 0,
            tid: 0,
            pos_0based: 0,
            rlen: 0,
            id_range: (0, 0),
            n_samples,
            filter_written: false,
            editing: false,
            info_tracker,
            fmt_seen,
        }
    }

    // r[impl record_encoder.buffer_reuse]
    // r[impl vcf_writer.buffer_reuse]
    /// Start a record over whatever the buffers hold: the columns up to QUAL.
    fn begin(
        &mut self,
        contig: &ContigId,
        pos: Pos1,
        alleles: &Alleles,
        qual: Option<f32>,
    ) -> Result<(), VcfError> {
        let buf = &mut *self.buf;
        buf.clear();
        self.fmt_keys.clear();
        self.fmt_seen.clear();
        self.info_tracker.clear();
        // Retain existing Vec allocations for buffer reuse across records (r[record_encoder.buffer_reuse]).
        // Only clear contents; begin_samples will resize if needed.
        for sb in self.sample_bufs.iter_mut() {
            sb.clear();
        }

        let n_allele = u16::try_from(alleles.n_allele()).map_err(|_| VcfError::ValueOverflow {
            field: "n_allele",
            value: alleles.n_allele() as u64,
            target_type: "u16",
        })?;
        let rlen = u32::try_from(alleles.rlen()).map_err(|_| VcfError::ValueOverflow {
            field: "rlen",
            value: alleles.rlen() as u64,
            target_type: "u32",
        })?;

        // r[impl vcf_writer.tab_delimited]
        buf.extend_from_slice(contig.name().as_bytes());
        buf.push(b'\t');
        // r[impl vcf_writer.integer_format]
        let mut itoa_buf = itoa::Buffer::new();
        buf.extend_from_slice(itoa_buf.format(pos.as_u32()).as_bytes());
        buf.push(b'\t');
        let id_start = buf.len();
        buf.push(b'.');
        let id_range = (id_start, buf.len());
        buf.push(b'\t');
        alleles.write_ref_into(buf);
        buf.push(b'\t');
        let n_alts = alleles.write_alts_into(buf);
        if n_alts == 0 {
            buf.push(b'.');
        }
        buf.push(b'\t');
        text_qual(buf, qual)?;
        buf.push(b'\t');

        self.n_allele = n_allele;
        self.n_alt = n_allele.saturating_sub(1);
        self.info_count = 0;
        self.tid = contig.tid();
        self.pos_0based = pos.to_zero_based().as_u32();
        self.rlen = rlen;
        self.id_range = id_range;
        self.filter_written = false;
        Ok(())
    }
}

// ── RecordEncoder ──────────────────────────────────────────────────────

// r[impl record_encoder.typestate]
// r[impl record_encoder.typestate_must_use]
/// Record encoder with typestate enforcement of the
/// `Begun` → `Filtered` → `WithSamples` → `emit()` chain.
///
/// The three rejections below are written against the handles a caller
/// actually holds — `InfoKey::encode` and `FormatKey::encode` — rather than
/// the `InfoEncoder`/`FormatEncoder` methods, whose [`FieldId`] argument has
/// no public constructor. This example is their guard: it uses every name
/// they use, legally, so a rename breaks it loudly instead of leaving three
/// tests that pass because their `use` no longer resolves.
///
/// [`FieldId`]: super::record_encoder::FieldId
///
/// ```
/// use seqair::vcf::{Begun, Filtered, FormatInt, InfoInt, RecordEncoder, VcfError, WithSamples};
///
/// fn filter_comes_first<'a>(enc: RecordEncoder<'a, Begun>) -> RecordEncoder<'a, Filtered> {
///     enc.filter_pass()
/// }
///
/// fn info_belongs_to_filtered(enc: &mut RecordEncoder<'_, Filtered>, dp: &InfoInt) {
///     dp.encode(enc, 42);
/// }
///
/// fn samples_come_next<'a>(enc: RecordEncoder<'a, Filtered>) -> RecordEncoder<'a, WithSamples> {
///     enc.begin_samples()
/// }
///
/// fn format_belongs_to_with_samples(
///     enc: &mut RecordEncoder<'_, WithSamples>,
///     dp: &FormatInt,
/// ) -> Result<(), VcfError> {
///     dp.encode(enc, &[42])
/// }
/// ```
///
/// INFO fields cannot be encoded before the filter is set:
///
/// ```compile_fail,E0277
/// use seqair::vcf::{Begun, InfoInt, RecordEncoder};
///
/// fn check(enc: &mut RecordEncoder<'_, Begun>, dp: &InfoInt) {
///     // ERROR: InfoEncoder is not implemented for RecordEncoder<Begun>
///     dp.encode(enc, 42);
/// }
/// ```
///
/// FORMAT fields cannot be encoded before `begin_samples`:
///
/// ```compile_fail,E0277
/// use seqair::vcf::{Filtered, FormatInt, RecordEncoder, VcfError};
///
/// fn check(enc: &mut RecordEncoder<'_, Filtered>, dp: &FormatInt) -> Result<(), VcfError> {
///     // ERROR: FormatEncoder is not implemented for RecordEncoder<Filtered>
///     dp.encode(enc, &[42])
/// }
/// ```
///
/// INFO fields cannot be encoded after `begin_samples`:
///
/// ```compile_fail,E0277
/// use seqair::vcf::{InfoInt, RecordEncoder, WithSamples};
///
/// fn check(enc: &mut RecordEncoder<'_, WithSamples>, dp: &InfoInt) {
///     // ERROR: InfoEncoder is not implemented for RecordEncoder<WithSamples>
///     dp.encode(enc, 42);
/// }
/// ```
#[must_use = "record is silently discarded if emit() is not called"]
pub struct RecordEncoder<'a, S> {
    // r[impl record_encoder.typestate_w_erased]
    inner: EncoderInner<'a>,
    /// The written header's id, which every key must carry
    /// (`r[record_encoder.foreign_keys]`).
    header: HeaderId,
    /// GT ploidies and what the record's length depends on.
    pub(crate) record: &'a mut RecordState,
    _state: PhantomData<S>,
}

impl<'a, S> RecordEncoder<'a, S> {
    pub(crate) fn into_state<T>(self) -> RecordEncoder<'a, T> {
        RecordEncoder {
            inner: self.inner,
            header: self.header,
            record: self.record,
            _state: PhantomData,
        }
    }

    fn n_allele_count(&self) -> usize {
        match &self.inner {
            EncoderInner::Bcf(e) => usize::from(e.n_allele),
            EncoderInner::Vcf(v) => usize::from(v.n_allele),
        }
    }
}

impl<S: phase::Hooks> RecordEncoder<'_, S> {
    // r[impl record_encoder.count_check+3]
    /// Check every non-empty sample's count; an empty sample is missing (`.`).
    fn check_sample_counts<T>(
        &mut self,
        id: &FieldId,
        per_sample: &[&[T]],
    ) -> Result<(), VcfError> {
        if id.number == Number::Genotypes && self.record.ploidies.is_empty() {
            S::ploidies(self)?;
        }
        let n_allele = self.n_allele_count();
        per_sample.iter().enumerate().filter(|(_, s)| !s.is_empty()).try_for_each(|(i, s)| {
            let ploidy = self.record.ploidies.get(i).copied().filter(|&p| p > 0);
            id.check_count(n_allele, ploidy, s.len())
        })
    }
}

impl<S: phase::Hooks> RecordEncoder<'_, S> {
    // r[impl record_encoder.foreign_keys]
    /// Check that `id` is the written header's, then let the state prepare
    /// for a field.
    #[inline]
    fn begin_field(&mut self, id: &FieldId) -> Result<(), VcfError> {
        if id.header != self.header {
            return Err(VcfError::ForeignKey { name: id.name.clone() });
        }
        S::before_field(self)
    }
}

// r[impl record_encoder.typestate_w_erased]
enum EncoderInner<'a> {
    Bcf(BcfRecordEncoder<'a>),
    Vcf(VcfEncoderFields<'a>),
}

/// BCF's `n_fmt` is a `u8`; htslib's `MAX_N_FMT` holds VCF text to the same.
pub(crate) const MAX_FORMAT_FIELDS: u8 = u8::MAX;

impl EncoderInner<'_> {
    /// Start the INFO and FORMAT fields of a record that has no columns
    /// before them: the fields an edit of a copy encodes.
    fn begin_fields(&mut self) {
        match self {
            Self::Bcf(enc) => {
                enc.shared_buf.clear();
                enc.indiv_buf.clear();
                enc.info_tracker.clear();
                enc.fmt_tracker.clear();
                (enc.n_info, enc.n_fmt) = (0, 0);
            }
            Self::Vcf(vcf) => {
                vcf.buf.clear();
                vcf.fmt_keys.clear();
                vcf.fmt_seen.clear();
                vcf.info_tracker.clear();
                vcf.info_count = 0;
                // There is no FILTER column for the first field to close.
                vcf.filter_written = true;
                vcf.sample_bufs.resize_with(vcf.n_samples as usize, Vec::new);
                for buf in vcf.sample_bufs.iter_mut() {
                    buf.clear();
                }
            }
        }
    }

    /// Start a record, dropping whatever the buffers held.
    fn begin(
        &mut self,
        contig: &ContigId,
        pos: Pos1,
        alleles: &Alleles,
        qual: Option<f32>,
    ) -> Result<(), VcfError> {
        match self {
            Self::Bcf(enc) => {
                enc.info_tracker.clear();
                enc.fmt_tracker.clear();
                alleles.begin_record(enc, ContigHandle(contig.tid()), pos, qual)
            }
            Self::Vcf(vcf) => vcf.begin(contig, pos, alleles, qual),
        }
    }

    /// How many FORMAT fields are encoded, and whether FORMAT field `out`
    /// (its dictionary index) is one of them.
    fn format_fields(&self, out: u32) -> (usize, bool) {
        match self {
            Self::Bcf(enc) => (usize::from(enc.n_fmt), enc.fmt_tracker.contains(out)),
            Self::Vcf(vcf) => (vcf.fmt_keys.len(), vcf.fmt_seen.contains(out)),
        }
    }
}

// r[impl record_encoder.format_count_limit]
/// Whether a record of `count` FORMAT fields takes one more: a field it
/// holds (`present`) always fits, a new one only below
/// [`MAX_FORMAT_FIELDS`].
pub(crate) fn format_room(count: usize, present: bool) -> Result<(), VcfError> {
    if count < usize::from(MAX_FORMAT_FIELDS) || present {
        return Ok(());
    }
    Err(VcfError::ValueOverflow {
        field: "n_fmt",
        value: u64::from(MAX_FORMAT_FIELDS).saturating_add(1),
        target_type: "u8",
    })
}

// ── Begun → Filtered ───────────────────────────────────────────────────

// r[impl record_encoder.typestate_transitions+5]
// r[impl record_encoder.filters+3]
impl<'a> RecordEncoder<'a, Begun> {
    pub fn filter_pass(mut self) -> RecordEncoder<'a, Filtered> {
        self.put_filter_pass();
        self.into_state()
    }

    /// Mark the record as failing the given filters. Accepts any iterator of
    /// `&FilterId` (e.g. a slice's `.iter().copied()`, or a `map` over a
    /// caller's lookup table) so callers need not materialize a `&[&FilterId]`.
    ///
    /// # Errors
    /// [`VcfError::EmptyFilterList`] for no filters, [`VcfError::ForeignKey`]
    /// for a filter of another header.
    pub fn filter_fail<'f>(
        mut self,
        filters: impl IntoIterator<Item = &'f FilterId>,
    ) -> Result<RecordEncoder<'a, Filtered>, VcfError> {
        self.put_filter_fail(filters)?;
        Ok(self.into_state())
    }

    // r[impl record_encoder.record_id]
    /// Set the record's ID column: `ids` written `;`-separated, or `.` if there
    /// are none. Calling it again replaces the column.
    ///
    /// # Errors
    /// [`VcfError::InvalidRecordId`] for an identifier that is empty, `.`, or
    /// holds whitespace or `;`, and [`VcfError::DuplicateRecordId`] for one
    /// given twice, before anything is written; the record is not emitted.
    pub fn ids<'i>(mut self, ids: impl IntoIterator<Item = &'i str>) -> Result<Self, VcfError> {
        self.put_ids(ids)?;
        Ok(self)
    }

    pub fn no_filter(mut self) -> RecordEncoder<'a, Filtered> {
        self.put_no_filter();
        self.into_state()
    }
}

/// The steps from `begin_record` to the first field, on a borrowed encoder:
/// what the typestate methods do, and what the test oracle does to an
/// encoder it was handed (`passthrough/oracle.rs`).
impl<S> RecordEncoder<'_, S> {
    /// Start a record over whatever the encoder holds.
    #[cfg(test)]
    pub(crate) fn begin(
        &mut self,
        contig: &ContigId,
        pos: Pos1,
        alleles: &Alleles,
        qual: Option<f32>,
    ) -> Result<(), VcfError> {
        // r[impl record_encoder.reserved_rejection+2]
        reject_reserved_floats("QUAL", qual)?;
        self.record.begin(alleles);
        self.inner.begin(contig, pos, alleles, qual)
    }

    pub(crate) fn put_filter_pass(&mut self) {
        self.put_filters(&Filters::Pass);
    }

    pub(crate) fn put_no_filter(&mut self) {
        self.put_filters(&Filters::Missing);
    }

    fn put_filters(&mut self, filters: &Filters<'_>) {
        match &mut self.inner {
            EncoderInner::Bcf(enc) => filters.bcf(enc.shared_buf),
            EncoderInner::Vcf(vcf) => {
                vcf.filter_written = true;
                filters.text(vcf.buf);
                vcf.buf.push(b'\t');
            }
        }
    }

    pub(crate) fn put_filter_fail<'f>(
        &mut self,
        filters: impl IntoIterator<Item = &'f FilterId>,
    ) -> Result<(), VcfError> {
        let filters: SmallVec<&FilterId, 3> = filters.into_iter().collect();
        if filters.is_empty() {
            return Err(VcfError::EmptyFilterList);
        }
        // r[impl record_encoder.foreign_keys]
        // PASS (no header) is index 0 in every header.
        if let Some(f) = filters.iter().find(|f| f.header.is_some_and(|h| h != self.header)) {
            return Err(VcfError::ForeignKey { name: f.name.clone() });
        }
        self.put_filters(&Filters::failed(filters.iter().copied())?);
        Ok(())
    }

    pub(crate) fn put_ids<'i>(
        &mut self,
        ids: impl IntoIterator<Item = &'i str>,
    ) -> Result<(), VcfError> {
        let ids: SmallVec<&str, 4> = ids.into_iter().collect();
        check_ids(&ids)?;
        // Written at the buffer's end, then moved over the old column: no allocation.
        match &mut self.inner {
            EncoderInner::Bcf(enc) => {
                let from = enc.shared_buf.len();
                bcf_ids(enc.shared_buf, &ids);
                let new_len = splice_appended(enc.shared_buf, 24..enc.alleles_start, from);
                enc.alleles_start = 24usize.saturating_add(new_len);
            }
            EncoderInner::Vcf(vcf) => {
                let from = vcf.buf.len();
                text_ids(vcf.buf, &ids);
                let (start, end) = vcf.id_range;
                let new_len = splice_appended(vcf.buf, start..end, from);
                vcf.id_range = (start, start.saturating_add(new_len));
            }
        }
        Ok(())
    }

    pub(crate) fn open_samples(&mut self) {
        if let EncoderInner::Vcf(vcf) = &mut self.inner {
            let n = vcf.n_samples as usize;
            // Grow sample_bufs if needed, reuse existing Vec allocations
            vcf.sample_bufs.resize_with(n, Vec::new);
            for buf in vcf.sample_bufs.iter_mut() {
                buf.clear();
            }
        }
    }
}

// r[impl record_encoder.record_id]
/// Check that each of `ids` is an identifier the ID column can hold, once.
pub(crate) fn check_ids(ids: &[&str]) -> Result<(), VcfError> {
    for (i, &id) in ids.iter().enumerate() {
        let problem = if id.is_empty() {
            Some(RecordIdProblem::Empty)
        } else if id == "." {
            Some(RecordIdProblem::Missing)
        } else if id.chars().any(char::is_whitespace) {
            Some(RecordIdProblem::Whitespace)
        } else if id.contains(';') {
            Some(RecordIdProblem::Semicolon)
        } else {
            None
        };
        if let Some(problem) = problem {
            return Err(VcfError::InvalidRecordId { id: SmolStr::from(id), problem });
        }
        if ids.get(..i).is_some_and(|before| before.contains(&id)) {
            return Err(VcfError::DuplicateRecordId { id: SmolStr::from(id) });
        }
    }
    Ok(())
}

/// Move the bytes appended to `buf` at `from..` over `range`, which they
/// replace, keeping everything between in place; returns their length.
fn splice_appended(buf: &mut Vec<u8>, range: std::ops::Range<usize>, from: usize) -> usize {
    debug_assert!(range.start <= range.end && range.end <= from && from <= buf.len());
    let new_len = buf.len().saturating_sub(from);
    if let Some(tail) = buf.get_mut(range.start..) {
        tail.rotate_right(new_len);
    }
    let old = range.start.saturating_add(new_len)..range.end.saturating_add(new_len);
    buf.drain(old);
    new_len
}

// ── Field dedup helpers ───────────────────────────────────────────────

// r[impl record_encoder.info_dedup+2]
impl VcfEncoderFields<'_> {
    /// Open an INFO field: ensure the FILTER column is closed, then emit the
    /// `;` separator (when this is not the first field) and return the byte
    /// offset of the field unit. The caller writes `key=value` after this, then
    /// calls [`commit_info_field`](Self::commit_info_field).
    fn begin_info_field(&mut self) -> usize {
        if !self.filter_written {
            self.filter_written = true;
            self.buf.extend_from_slice(b".\t");
        }
        let start = self.buf.len();
        if self.info_count > 0 {
            self.buf.push(b';');
        }
        start
    }

    /// Close the INFO field opened at `start`. A duplicate is spliced over its
    /// previous occurrence in place (dropping the just-written leading `;` when
    /// the overwritten field is first); a new field bumps `info_count`.
    fn commit_info_field(&mut self, id: &FieldId, start: usize) {
        if self.info_tracker.commit(self.buf, id.dict_idx(), start, true) {
            self.info_count = self.info_count.saturating_add(1);
        } else {
            warn_twice(self.editing, id);
        }
    }
}

// r[impl record_encoder.info_dedup+2]
impl BcfRecordEncoder<'_> {
    /// Commit an INFO field whose bytes were just appended at `[start..]` in
    /// `shared_buf`. On a duplicate, splices the new bytes over the previous
    /// occurrence in place; otherwise bumps `n_info`.
    fn commit_info_field(&mut self, id: &FieldId, start: usize) {
        if self.info_tracker.commit(self.shared_buf, id.dict_idx(), start, false) {
            self.n_info = self.n_info.saturating_add(1);
        } else {
            warn_twice(self.editing, id);
        }
    }

    // r[impl record_encoder.format_dedup+2]
    /// FORMAT counterpart of [`commit_info_field`](Self::commit_info_field),
    /// operating on `indiv_buf` and `n_fmt`.
    fn commit_format_field(&mut self, id: &FieldId, start: usize) {
        if self.fmt_tracker.commit(self.indiv_buf, id.dict_idx(), start, false) {
            self.n_fmt = self.n_fmt.saturating_add(1);
        } else {
            warn_twice(self.editing, id);
        }
    }
}

// r[impl vcf_passthrough.edit+4]
/// A field encoded twice into a new record is likely a bug; in an edit of a
/// copy, replacing it is what the caller asked for.
fn warn_twice(editing: bool, id: &FieldId) {
    if !editing {
        tracing::warn!(field = id.name(), "field encoded twice; overwriting previous value");
    }
}

// r[impl record_encoder.format_dedup+2]
impl VcfEncoderFields<'_> {
    /// Open a FORMAT field: append the `:` separator to every sample buffer when
    /// this is not the first field. The caller then writes each sample's value,
    /// followed by [`commit_format_field`](Self::commit_format_field).
    fn begin_format_field(&mut self) {
        if !self.fmt_keys.is_empty() {
            for buf in self.sample_bufs.iter_mut() {
                buf.push(b':');
            }
        }
    }

    /// Close a FORMAT field. A new key is appended to `fmt_keys`. A duplicate
    /// keeps its original column position: the freshly-appended value (now the
    /// last colon-field in each sample buffer) is moved over the previous
    /// occurrence in place, preserving key order to match the BCF/htslib path.
    fn commit_format_field(&mut self, id: &FieldId) {
        if self.fmt_seen.insert(id.dict_idx()) {
            // A clone shares or copies the header's name; no re-validation.
            self.fmt_keys.push(id.name.clone());
            return;
        }
        match self.fmt_keys.iter().position(|k| k.as_str() == id.name()) {
            Some(idx) => {
                warn_twice(self.editing, id);
                // `+1`: the appended occupies a transient extra column we now fold away.
                let total = self.fmt_keys.len().saturating_add(1);
                for buf in self.sample_bufs.iter_mut() {
                    move_last_colon_field_to(buf, idx, total);
                }
            }
            None => self.fmt_keys.push(id.name.clone()),
        }
    }
}

/// Move the last colon-delimited field of `buf` over the `target_idx`-th field,
/// in place, keeping every other field's position. `total_fields` counts the
/// fields currently present (including the appended last one).
///
/// Example: `buf = "0/1:45:99"`, `target_idx = 1`, `total_fields = 3` → the last
/// field `99` replaces field 1, yielding `"0/1:99"`.
#[allow(
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    reason = "target_idx < total_fields-1 so the target lies strictly before the final ':'; \
              last_sep+1 is in bounds because a duplicate implies >= 2 colon-fields"
)]
fn move_last_colon_field_to(buf: &mut Vec<u8>, target_idx: usize, total_fields: usize) {
    if total_fields <= 1 || target_idx + 1 >= total_fields {
        return;
    }
    let Some(last_sep) = buf.iter().rposition(|&b| b == b':') else {
        return;
    };
    // Capture the appended value (everything after the final ':'), then drop it.
    let value: SmallVec<u8, 16> = buf[last_sep + 1..].iter().copied().collect();
    buf.truncate(last_sep);
    // Locate the target field's value range among the remaining fields and splice.
    let (ts, te) = nth_colon_field(buf, target_idx);
    buf.splice(ts..te, value.iter().copied());
}

/// Byte range of the `n`-th colon-delimited field's value (separators excluded).
#[allow(
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    reason = "i < buf.len(); start/idx only advance past a found ':' so stay in bounds"
)]
fn nth_colon_field(buf: &[u8], n: usize) -> (usize, usize) {
    let mut idx = 0;
    let mut start = 0;
    for (i, &byte) in buf.iter().enumerate() {
        if byte == b':' {
            if idx == n {
                return (start, i);
            }
            idx += 1;
            start = i + 1;
        }
    }
    (start, buf.len())
}

// ── Filtered: InfoEncoder ──────────────────────────────────────────────

/// Trait methods that run the inherent `put_*` of the same arguments,
/// their errors handed to the record state's
/// [`located`](phase::Hooks::located).
macro_rules! located {
    ($($name:ident => $put:ident($($arg:ident: $ty:ty),*);)*) => {$(
        fn $name(&mut self, $($arg: $ty),*) -> Result<(), VcfError> {
            let result = self.$put($($arg),*);
            result.map_err(|e| S::located(self, e))
        }
    )*};
}

// r[impl record_encoder.info_encoder+2]
// r[impl record_encoder.bcf_encoding]
// r[impl record_encoder.vcf_encoding]
impl<S: InfoPhase> RecordEncoder<'_, S> {
    // r[impl record_encoder.reserved_rejection+2]
    fn put_info_int(&mut self, id: &FieldId, value: i32) -> Result<(), VcfError> {
        self.begin_field(id)?;
        reject_reserved_ints(id.name(), [value])?;
        // r[impl record_encoder.rlen]
        if let Some(buf) = self.record.rlen.info_target(id.dict_idx()) {
            push_ints(buf, [Some(value)]);
        }
        match &mut self.inner {
            EncoderInner::Bcf(enc) => {
                let start = enc.shared_buf.len();
                // r[impl bcf_writer.smallest_int_type]
                let tc = value.scalar_type_code();
                encode_typed_int_key(enc.shared_buf, id.dict_idx());
                encode_type_byte(enc.shared_buf, 1, tc);
                value.encode_bcf_as(enc.shared_buf, tc);
                // r[impl bcf_encoder.info_counting]
                enc.commit_info_field(id, start);
            }
            EncoderInner::Vcf(vcf) => {
                let start = vcf.begin_info_field();
                vcf.buf.extend_from_slice(id.name().as_bytes());
                vcf.buf.push(b'=');
                // r[impl vcf_writer.integer_format]
                let mut b = itoa::Buffer::new();
                vcf.buf.extend_from_slice(b.format(value).as_bytes());
                vcf.commit_info_field(id, start);
            }
        }
        Ok(())
    }
    // r[impl record_encoder.reserved_rejection+2]
    fn put_info_float(&mut self, id: &FieldId, value: f32) -> Result<(), VcfError> {
        self.begin_field(id)?;
        reject_reserved_floats(id.name(), [value])?;
        match &mut self.inner {
            EncoderInner::Bcf(enc) => {
                let start = enc.shared_buf.len();
                // r[impl bcf_writer.smallest_int_type]
                let tc = value.scalar_type_code();
                encode_typed_int_key(enc.shared_buf, id.dict_idx());
                encode_type_byte(enc.shared_buf, 1, tc);
                value.encode_bcf_as(enc.shared_buf, tc);
                // r[impl bcf_encoder.info_counting]
                enc.commit_info_field(id, start);
            }
            EncoderInner::Vcf(vcf) => {
                let start = vcf.begin_info_field();
                vcf.buf.extend_from_slice(id.name().as_bytes());
                vcf.buf.push(b'=');
                // r[impl vcf_writer.float_precision]
                write_float_g(vcf.buf, value)
                    .map_err(|source| VcfError::FailedToWriteFormattedString { source })?;
                vcf.commit_info_field(id, start);
            }
        }
        Ok(())
    }
    // r[impl record_encoder.reserved_rejection+2]
    fn put_info_ints(&mut self, id: &FieldId, values: &[i32]) -> Result<(), VcfError> {
        self.begin_field(id)?;
        id.check_count(self.n_allele_count(), None, values.len())?;
        reject_reserved_ints(id.name(), values.iter().copied())?;
        // r[impl record_encoder.rlen]
        if let Some(buf) = self.record.rlen.info_target(id.dict_idx()) {
            push_ints(buf, values.iter().copied().map(Some));
        }
        match &mut self.inner {
            EncoderInner::Bcf(enc) => {
                let start = enc.shared_buf.len();
                encode_typed_int_key(enc.shared_buf, id.dict_idx());
                encode_array_values(enc.shared_buf, values);
                // r[impl bcf_encoder.info_counting]
                enc.commit_info_field(id, start);
            }
            EncoderInner::Vcf(vcf) => {
                let start = vcf.begin_info_field();
                vcf.buf.extend_from_slice(id.name().as_bytes());
                vcf.buf.push(b'=');
                // r[impl vcf_writer.integer_format]
                let mut b = itoa::Buffer::new();
                for (i, v) in values.iter().enumerate() {
                    if i > 0 {
                        vcf.buf.push(b',');
                    }
                    vcf.buf.extend_from_slice(b.format(*v).as_bytes());
                }
                vcf.commit_info_field(id, start);
            }
        }
        Ok(())
    }
    // r[impl record_encoder.reserved_rejection+2]
    fn put_info_floats(&mut self, id: &FieldId, values: &[f32]) -> Result<(), VcfError> {
        self.begin_field(id)?;
        id.check_count(self.n_allele_count(), None, values.len())?;
        reject_reserved_floats(id.name(), values.iter().copied())?;
        match &mut self.inner {
            EncoderInner::Bcf(enc) => {
                let start = enc.shared_buf.len();
                encode_typed_int_key(enc.shared_buf, id.dict_idx());
                encode_array_values(enc.shared_buf, values);
                // r[impl bcf_encoder.info_counting]
                enc.commit_info_field(id, start);
            }
            EncoderInner::Vcf(vcf) => {
                let start = vcf.begin_info_field();
                vcf.buf.extend_from_slice(id.name().as_bytes());
                vcf.buf.push(b'=');
                for (i, v) in values.iter().enumerate() {
                    if i > 0 {
                        vcf.buf.push(b',');
                    }
                    // r[impl vcf_writer.float_precision]
                    write_float_g(vcf.buf, *v)
                        .map_err(|source| VcfError::FailedToWriteFormattedString { source })?;
                }
                vcf.commit_info_field(id, start);
            }
        }
        Ok(())
    }
    fn put_info_flag(&mut self, id: &FieldId) -> Result<(), VcfError> {
        self.begin_field(id)?;
        match &mut self.inner {
            EncoderInner::Bcf(enc) => {
                let start = enc.shared_buf.len();
                // r[impl bcf_writer.flag_encoding]
                encode_typed_int_key(enc.shared_buf, id.dict_idx());
                encode_type_byte(enc.shared_buf, 0, BCF_BT_NULL);
                // r[impl bcf_encoder.info_counting]
                enc.commit_info_field(id, start);
            }
            EncoderInner::Vcf(vcf) => {
                let start = vcf.begin_info_field();
                vcf.buf.extend_from_slice(id.name().as_bytes());
                vcf.commit_info_field(id, start);
            }
        }
        Ok(())
    }
    fn put_info_string(&mut self, id: &FieldId, value: &str) -> Result<(), VcfError> {
        self.info_str(id, value.as_bytes(), Escape::Percent)
    }
    // r[impl record_encoder.string_list]
    fn put_info_strings(&mut self, id: &FieldId, values: &[&str]) -> Result<(), VcfError> {
        self.begin_field(id)?;
        id.check_count(self.n_allele_count(), None, values.len())?;
        let mut joined = Vec::new();
        for (i, v) in values.iter().enumerate() {
            if i > 0 {
                joined.push(b',');
            }
            percent_encode_into(&mut joined, v.as_bytes());
        }
        self.info_str(id, if values.is_empty() { b"." } else { &joined }, Escape::Encoded)
    }
    // r[impl record_encoder.reserved_rejection+2]
    fn put_info_int_opts(&mut self, id: &FieldId, values: &[Option<i32>]) -> Result<(), VcfError> {
        self.begin_field(id)?;
        id.check_count(self.n_allele_count(), None, values.len())?;
        reject_reserved_ints(id.name(), values.iter().filter_map(|v| *v))?;
        // r[impl record_encoder.rlen]
        if let Some(buf) = self.record.rlen.info_target(id.dict_idx()) {
            push_ints(buf, values.iter().copied());
        }
        match &mut self.inner {
            EncoderInner::Bcf(enc) => {
                let start = enc.shared_buf.len();
                encode_typed_int_key(enc.shared_buf, id.dict_idx());
                bcf_ints(enc.shared_buf, values.iter().copied());
                // r[impl bcf_encoder.info_counting]
                enc.commit_info_field(id, start);
            }
            EncoderInner::Vcf(vcf) => {
                let start = vcf.begin_info_field();
                vcf.buf.extend_from_slice(id.name().as_bytes());
                vcf.buf.push(b'=');
                push_ints(vcf.buf, values.iter().copied());
                vcf.commit_info_field(id, start);
            }
        }
        Ok(())
    }
    // r[impl vcf_passthrough.opt_arrays]
    // r[impl record_encoder.reserved_rejection+2]
    fn put_info_float_opts(
        &mut self,
        id: &FieldId,
        values: &[Option<f32>],
    ) -> Result<(), VcfError> {
        self.begin_field(id)?;
        id.check_count(self.n_allele_count(), None, values.len())?;
        reject_reserved_floats(id.name(), values.iter().filter_map(|v| *v))?;
        match &mut self.inner {
            EncoderInner::Bcf(enc) => {
                let start = enc.shared_buf.len();
                encode_typed_int_key(enc.shared_buf, id.dict_idx());
                bcf_floats(enc.shared_buf, values.iter().copied());
                // r[impl bcf_encoder.info_counting]
                enc.commit_info_field(id, start);
            }
            EncoderInner::Vcf(vcf) => {
                let start = vcf.begin_info_field();
                vcf.buf.extend_from_slice(id.name().as_bytes());
                vcf.buf.push(b'=');
                text_floats(vcf.buf, values.iter().copied())?;
                vcf.commit_info_field(id, start);
            }
        }
        Ok(())
    }
    // r[impl record_encoder.info_state_queries]
}

// r[impl vcf_passthrough.error_position]
impl<S: InfoPhase> InfoEncoder for RecordEncoder<'_, S> {
    located! {
        info_int => put_info_int(id: &FieldId, value: i32);
        info_float => put_info_float(id: &FieldId, value: f32);
        info_ints => put_info_ints(id: &FieldId, values: &[i32]);
        info_floats => put_info_floats(id: &FieldId, values: &[f32]);
        info_flag => put_info_flag(id: &FieldId);
        info_string => put_info_string(id: &FieldId, value: &str);
        info_strings => put_info_strings(id: &FieldId, values: &[&str]);
        info_int_opts => put_info_int_opts(id: &FieldId, values: &[Option<i32>]);
        info_float_opts => put_info_float_opts(id: &FieldId, values: &[Option<f32>]);
    }
    fn n_allele(&self) -> usize {
        match &self.inner {
            EncoderInner::Bcf(e) => e.n_allele as usize,
            EncoderInner::Vcf(v) => v.n_allele as usize,
        }
    }
    fn n_alt(&self) -> usize {
        match &self.inner {
            EncoderInner::Bcf(e) => e.n_alt as usize,
            EncoderInner::Vcf(v) => v.n_alt as usize,
        }
    }
}

// r[impl record_encoder.typestate_transitions+5]
impl<'a> RecordEncoder<'a, Filtered> {
    /// Transition to the `WithSamples` state for encoding FORMAT fields.
    ///
    /// The sample count is derived from the header (set during `write_header`).
    pub fn begin_samples(mut self) -> RecordEncoder<'a, WithSamples> {
        self.open_samples();
        self.into_state()
    }
    // r[impl record_encoder.emit+2]
    // r[impl record_encoder.emit_no_samples]
    pub fn emit(mut self) -> Result<(), VcfError> {
        emit_inner(&mut self.inner, self.record)
    }
}

/// How a string value's bytes are written into a VCF text line.
#[derive(Debug, Clone, Copy)]
pub(crate) enum Escape {
    /// Every character VCF gives a meaning (`r[vcf_writer.percent_encoding]`):
    /// the colon is the FORMAT subfield delimiter, so a raw `:` (or `;`, TAB,
    /// …) would corrupt the line and disagree with the length-prefixed BCF
    /// encoding.
    Percent,
    // r[impl vcf_passthrough.copy.values+2]
    /// A copied value, which the reader returns as stored: only TAB, LF, CR
    /// and the section's separator (`;` for INFO, `:` for FORMAT), which
    /// would break the line.
    Structure(u8),
    /// Already percent-encoded (a list joined from encoded elements).
    Encoded,
}

impl Escape {
    // r[impl bcf_writer.string_escape]
    /// The bytes BCF stores: what VCF text would hold, so that a BCF and a
    /// VCF of the same record read back the same text. A copied value is
    /// already as stored.
    fn stored(self, bytes: &[u8]) -> std::borrow::Cow<'_, [u8]> {
        match self {
            Self::Percent if bytes.iter().any(|&b| needs_percent(b)) => {
                let mut buf = Vec::with_capacity(bytes.len().saturating_add(8));
                percent_encode_into(&mut buf, bytes);
                std::borrow::Cow::Owned(buf)
            }
            _ => std::borrow::Cow::Borrowed(bytes),
        }
    }

    fn write(self, buf: &mut Vec<u8>, bytes: &[u8]) {
        match self {
            Self::Encoded => buf.extend_from_slice(bytes),
            // r[impl vcf_writer.percent_encoding]
            Self::Percent => percent_encode_into(buf, bytes),
            Self::Structure(sep) => {
                for &b in bytes {
                    if matches!(b, b'\t' | b'\n' | b'\r') || b == sep {
                        push_percent(buf, b);
                    } else {
                        buf.push(b);
                    }
                }
            }
        }
    }
}

impl<S: InfoPhase> RecordEncoder<'_, S> {
    pub(crate) fn info_str(
        &mut self,
        id: &FieldId,
        value: &[u8],
        escape: Escape,
    ) -> Result<(), VcfError> {
        self.begin_field(id)?;
        match &mut self.inner {
            EncoderInner::Bcf(enc) => {
                let start = enc.shared_buf.len();
                encode_typed_int_key(enc.shared_buf, id.dict_idx());
                encode_typed_string(enc.shared_buf, &escape.stored(value));
                // r[impl bcf_encoder.info_counting]
                enc.commit_info_field(id, start);
            }
            EncoderInner::Vcf(vcf) => {
                let start = vcf.begin_info_field();
                vcf.buf.extend_from_slice(id.name().as_bytes());
                vcf.buf.push(b'=');
                escape.write(vcf.buf, value);
                vcf.commit_info_field(id, start);
            }
        }
        Ok(())
    }
}

#[allow(clippy::indexing_slicing, reason = "i < values.len() == n_samples() == sample_bufs.len()")]
impl<S: FormatPhase> RecordEncoder<'_, S> {
    fn n_samples_inner(&self) -> usize {
        match &self.inner {
            EncoderInner::Bcf(e) => e.n_sample as usize,
            EncoderInner::Vcf(v) => v.n_samples as usize,
        }
    }

    pub(crate) fn format_str(
        &mut self,
        id: &FieldId,
        values: &[&str],
        escape: Escape,
    ) -> Result<(), VcfError> {
        self.begin_field(id)?;
        S::format_room(self, id)?;
        debug_assert_eq!(values.len(), self.n_samples_inner(), "one string per sample");
        match &mut self.inner {
            EncoderInner::Bcf(enc) => {
                let stored: SmallVec<std::borrow::Cow<'_, [u8]>, 8> =
                    values.iter().map(|s| escape.stored(s.as_bytes())).collect();
                let start = enc.indiv_buf.len();
                // r[impl bcf_writer.indiv_field_major]
                encode_typed_int_key(enc.indiv_buf, id.dict_idx());
                bcf_str_column(enc.indiv_buf, stored.iter().map(|s| &**s));
                enc.commit_format_field(id, start);
            }
            EncoderInner::Vcf(vcf) => {
                vcf.begin_format_field();
                for (i, s) in values.iter().enumerate() {
                    text_str(&mut vcf.sample_bufs[i], s.as_bytes(), escape);
                }
                vcf.commit_format_field(id);
            }
        }
        Ok(())
    }
}

// ── WithSamples: FormatEncoder ─────────────────────────────────────────

// r[impl record_encoder.format_encoder+2]
// `sample_bufs[i]` is indexed with `i` in `0..values.len()`; each method asserts
// `values.len() == n_samples()` up front, and `sample_bufs` is sized to
// `n_samples()` in `begin_samples()`. The typed `FormatKey::encode` wrappers
// return `SampleCountMismatch` for the same condition; the `debug_assert`s catch
// direct (untyped) trait calls that bypass that check.
#[allow(clippy::indexing_slicing, reason = "i < values.len() == n_samples() == sample_bufs.len()")]
impl<S: FormatPhase> RecordEncoder<'_, S> {
    // r[impl record_encoder.mixed_ploidy]
    fn put_format_gt(&mut self, id: &FieldId, gts: &[Genotype]) -> Result<(), VcfError> {
        self.begin_field(id)?;
        S::format_room(self, id)?;
        debug_assert_eq!(gts.len(), self.n_samples(), "one GT per sample");

        match &mut self.inner {
            EncoderInner::Bcf(enc) => {
                let start = enc.indiv_buf.len();
                // r[impl bcf_writer.gt_encoding]
                // r[impl bcf_writer.indiv_field_major]
                // r[impl bcf_encoder.format_field_major]
                encode_typed_int_key(enc.indiv_buf, id.dict_idx());
                bcf_genotypes(enc.indiv_buf, gts);
                enc.commit_format_field(id, start);
            }
            EncoderInner::Vcf(vcf) => {
                // r[impl vcf_writer.genotype_serialization+2]
                vcf.begin_format_field();
                for (si, gt) in gts.iter().enumerate() {
                    let separators = std::iter::once(false).chain(gt.phased.iter().copied());
                    text_genotype(
                        &mut vcf.sample_bufs[si],
                        gt.alleles.iter().copied().zip(separators.chain(std::iter::repeat(false))),
                    );
                }
                vcf.commit_format_field(id);
            }
        }
        self.record.ploidies.clear();
        self.record.ploidies.extend(gts.iter().map(|g| g.alleles.len()));
        Ok(())
    }
    // r[impl record_encoder.reserved_rejection+2]
    fn put_format_int(&mut self, id: &FieldId, values: &[i32]) -> Result<(), VcfError> {
        self.begin_field(id)?;
        S::format_room(self, id)?;
        debug_assert_eq!(values.len(), self.n_samples(), "one value per sample");
        reject_reserved_ints(id.name(), values.iter().copied())?;
        // r[impl record_encoder.rlen]
        if let Some(buf) = self.record.rlen.format_target(id.dict_idx()) {
            for &v in values {
                buf.push(b'\t');
                push_ints(buf, [Some(v)]);
            }
        }
        match &mut self.inner {
            EncoderInner::Bcf(enc) => {
                let start = enc.indiv_buf.len();
                // r[impl bcf_writer.smallest_int_type]
                // r[impl bcf_writer.indiv_field_major]
                let tc = smallest_int_type(values);
                encode_typed_int_key(enc.indiv_buf, id.dict_idx());
                encode_type_byte(enc.indiv_buf, 1, tc);
                for &v in values {
                    v.encode_bcf_as(enc.indiv_buf, tc);
                }
                enc.commit_format_field(id, start);
            }
            EncoderInner::Vcf(vcf) => {
                vcf.begin_format_field();
                // r[impl vcf_writer.integer_format]
                let mut b = itoa::Buffer::new();
                for (i, &v) in values.iter().enumerate() {
                    vcf.sample_bufs[i].extend_from_slice(b.format(v).as_bytes());
                }
                vcf.commit_format_field(id);
            }
        }
        Ok(())
    }
    // r[impl record_encoder.reserved_rejection+2]
    fn put_format_float(&mut self, id: &FieldId, values: &[f32]) -> Result<(), VcfError> {
        self.begin_field(id)?;
        S::format_room(self, id)?;
        debug_assert_eq!(values.len(), self.n_samples(), "one value per sample");
        reject_reserved_floats(id.name(), values.iter().copied())?;
        match &mut self.inner {
            EncoderInner::Bcf(enc) => {
                let start = enc.indiv_buf.len();
                // r[impl bcf_writer.smallest_int_type]
                // r[impl bcf_writer.indiv_field_major]
                // f32::scalar_type_code() always returns BCF_BT_FLOAT regardless of value,
                // so checking only the first element is harmless (unlike format_int which
                // must scan all values to find the smallest fitting integer type).
                let tc = values.first().map_or(BCF_BT_FLOAT, |v| v.scalar_type_code());
                encode_typed_int_key(enc.indiv_buf, id.dict_idx());
                encode_type_byte(enc.indiv_buf, 1, tc);
                for &v in values {
                    v.encode_bcf_as(enc.indiv_buf, tc);
                }
                enc.commit_format_field(id, start);
            }
            EncoderInner::Vcf(vcf) => {
                vcf.begin_format_field();
                // r[impl vcf_writer.float_precision]
                for (i, &v) in values.iter().enumerate() {
                    write_float_g(&mut vcf.sample_bufs[i], v)
                        .map_err(|source| VcfError::FailedToWriteFormattedString { source })?;
                }
                vcf.commit_format_field(id);
            }
        }
        Ok(())
    }
    // r[impl record_encoder.format_scalar_opt]
    // r[impl record_encoder.reserved_rejection+2]
    fn put_format_int_opt(&mut self, id: &FieldId, values: &[Option<i32>]) -> Result<(), VcfError> {
        self.begin_field(id)?;
        S::format_room(self, id)?;
        debug_assert_eq!(values.len(), self.n_samples(), "one value per sample");
        reject_reserved_ints(id.name(), values.iter().filter_map(|v| *v))?;
        // r[impl record_encoder.rlen]
        if let Some(buf) = self.record.rlen.format_target(id.dict_idx()) {
            for &v in values {
                buf.push(b'\t');
                push_ints(buf, [v]);
            }
        }
        match &mut self.inner {
            EncoderInner::Bcf(enc) => {
                let start = enc.indiv_buf.len();
                // r[impl bcf_writer.smallest_int_type]
                // r[impl bcf_writer.missing_sentinels]
                // Every sample missing leaves the iterator empty: int8, as htslib picks.
                let tc = smallest_int_type_iter(values.iter().filter_map(|v| *v));
                encode_typed_int_key(enc.indiv_buf, id.dict_idx());
                encode_type_byte(enc.indiv_buf, 1, tc);
                for &v in values {
                    encode_int_value_or_missing(enc.indiv_buf, v, tc);
                }
                enc.commit_format_field(id, start);
            }
            EncoderInner::Vcf(vcf) => {
                vcf.begin_format_field();
                let mut b = itoa::Buffer::new();
                for (i, v) in values.iter().enumerate() {
                    match v {
                        // r[impl vcf_writer.integer_format]
                        Some(v) => vcf.sample_bufs[i].extend_from_slice(b.format(*v).as_bytes()),
                        // r[impl vcf_writer.missing_dot]
                        None => vcf.sample_bufs[i].push(b'.'),
                    }
                }
                vcf.commit_format_field(id);
            }
        }
        Ok(())
    }
    // r[impl record_encoder.format_scalar_opt]
    // r[impl record_encoder.reserved_rejection+2]
    fn put_format_float_opt(
        &mut self,
        id: &FieldId,
        values: &[Option<f32>],
    ) -> Result<(), VcfError> {
        self.begin_field(id)?;
        S::format_room(self, id)?;
        debug_assert_eq!(values.len(), self.n_samples(), "one value per sample");
        reject_reserved_floats(id.name(), values.iter().filter_map(|v| *v))?;
        match &mut self.inner {
            EncoderInner::Bcf(enc) => {
                let start = enc.indiv_buf.len();
                encode_typed_int_key(enc.indiv_buf, id.dict_idx());
                encode_type_byte(enc.indiv_buf, 1, BCF_BT_FLOAT);
                for &v in values {
                    // r[impl bcf_writer.missing_sentinels]
                    match v {
                        Some(v) => v.encode_bcf_as(enc.indiv_buf, BCF_BT_FLOAT),
                        None => f32::encode_missing(enc.indiv_buf),
                    }
                }
                enc.commit_format_field(id, start);
            }
            EncoderInner::Vcf(vcf) => {
                vcf.begin_format_field();
                for (i, v) in values.iter().enumerate() {
                    match v {
                        // r[impl vcf_writer.float_precision]
                        Some(v) => write_float_g(&mut vcf.sample_bufs[i], *v)
                            .map_err(|source| VcfError::FailedToWriteFormattedString { source })?,
                        // r[impl vcf_writer.missing_dot]
                        None => vcf.sample_bufs[i].push(b'.'),
                    }
                }
                vcf.commit_format_field(id);
            }
        }
        Ok(())
    }
    // r[impl record_encoder.reserved_rejection+2]
    fn put_format_ints(&mut self, id: &FieldId, per_sample: &[&[i32]]) -> Result<(), VcfError> {
        self.begin_field(id)?;
        S::format_room(self, id)?;
        debug_assert_eq!(per_sample.len(), self.n_samples(), "one slice per sample");
        self.check_sample_counts(id, per_sample)?;
        reject_reserved_ints(id.name(), per_sample.iter().flat_map(|s| s.iter().copied()))?;
        // r[impl record_encoder.rlen]
        if let Some(buf) = self.record.rlen.format_target(id.dict_idx()) {
            for s in per_sample {
                buf.push(b'\t');
                push_ints(buf, s.iter().copied().map(Some));
            }
        }
        match &mut self.inner {
            EncoderInner::Bcf(enc) => {
                let start = enc.indiv_buf.len();
                // r[impl bcf_writer.indiv_field_major]
                encode_typed_int_key(enc.indiv_buf, id.dict_idx());
                bcf_int_column(enc.indiv_buf, || {
                    per_sample.iter().map(|s| s.iter().copied().map(Some))
                });
                enc.commit_format_field(id, start);
            }
            EncoderInner::Vcf(vcf) => {
                vcf.begin_format_field();
                for (i, s) in per_sample.iter().enumerate() {
                    if s.is_empty() {
                        // r[impl vcf_writer.missing_dot]
                        vcf.sample_bufs[i].push(b'.');
                        continue;
                    }
                    push_ints(&mut vcf.sample_bufs[i], s.iter().copied().map(Some));
                }
                vcf.commit_format_field(id);
            }
        }
        Ok(())
    }
    // r[impl record_encoder.reserved_rejection+2]
    fn put_format_floats(&mut self, id: &FieldId, per_sample: &[&[f32]]) -> Result<(), VcfError> {
        self.begin_field(id)?;
        S::format_room(self, id)?;
        debug_assert_eq!(per_sample.len(), self.n_samples(), "one slice per sample");
        self.check_sample_counts(id, per_sample)?;
        reject_reserved_floats(id.name(), per_sample.iter().flat_map(|s| s.iter().copied()))?;
        match &mut self.inner {
            EncoderInner::Bcf(enc) => {
                let start = enc.indiv_buf.len();
                // r[impl bcf_writer.indiv_field_major]
                encode_typed_int_key(enc.indiv_buf, id.dict_idx());
                bcf_float_column(enc.indiv_buf, || {
                    per_sample.iter().map(|s| s.iter().copied().map(Some))
                });
                enc.commit_format_field(id, start);
            }
            EncoderInner::Vcf(vcf) => {
                vcf.begin_format_field();
                for (i, s) in per_sample.iter().enumerate() {
                    if s.is_empty() {
                        // r[impl vcf_writer.missing_dot]
                        vcf.sample_bufs[i].push(b'.');
                        continue;
                    }
                    text_floats(&mut vcf.sample_bufs[i], s.iter().copied().map(Some))?;
                }
                vcf.commit_format_field(id);
            }
        }
        Ok(())
    }
    // r[impl record_encoder.reserved_rejection+2]
    fn put_format_float_opts(
        &mut self,
        id: &FieldId,
        per_sample: &[&[Option<f32>]],
    ) -> Result<(), VcfError> {
        self.begin_field(id)?;
        S::format_room(self, id)?;
        debug_assert_eq!(per_sample.len(), self.n_samples(), "one slice per sample");
        self.check_sample_counts(id, per_sample)?;
        reject_reserved_floats(
            id.name(),
            per_sample.iter().flat_map(|s| s.iter().filter_map(|v| *v)),
        )?;
        match &mut self.inner {
            EncoderInner::Bcf(enc) => {
                let start = enc.indiv_buf.len();
                // r[impl bcf_writer.indiv_field_major]
                encode_typed_int_key(enc.indiv_buf, id.dict_idx());
                bcf_float_column(enc.indiv_buf, || per_sample.iter().map(|s| s.iter().copied()));
                enc.commit_format_field(id, start);
            }
            EncoderInner::Vcf(vcf) => {
                vcf.begin_format_field();
                for (i, s) in per_sample.iter().enumerate() {
                    if s.is_empty() {
                        // r[impl vcf_writer.missing_dot]
                        vcf.sample_bufs[i].push(b'.');
                        continue;
                    }
                    text_floats(&mut vcf.sample_bufs[i], s.iter().copied())?;
                }
                vcf.commit_format_field(id);
            }
        }
        Ok(())
    }
    // r[impl vcf_passthrough.opt_arrays]
    // r[impl record_encoder.reserved_rejection+2]
    fn put_format_int_opts(
        &mut self,
        id: &FieldId,
        per_sample: &[&[Option<i32>]],
    ) -> Result<(), VcfError> {
        self.begin_field(id)?;
        S::format_room(self, id)?;
        debug_assert_eq!(per_sample.len(), self.n_samples(), "one slice per sample");
        self.check_sample_counts(id, per_sample)?;
        let concrete = || per_sample.iter().flat_map(|s| s.iter().filter_map(|v| *v));
        reject_reserved_ints(id.name(), concrete())?;
        // r[impl record_encoder.rlen]
        if let Some(buf) = self.record.rlen.format_target(id.dict_idx()) {
            for s in per_sample {
                buf.push(b'\t');
                push_ints(buf, s.iter().copied());
            }
        }
        match &mut self.inner {
            EncoderInner::Bcf(enc) => {
                let start = enc.indiv_buf.len();
                // r[impl bcf_writer.indiv_field_major]
                encode_typed_int_key(enc.indiv_buf, id.dict_idx());
                bcf_int_column(enc.indiv_buf, || per_sample.iter().map(|s| s.iter().copied()));
                enc.commit_format_field(id, start);
            }
            EncoderInner::Vcf(vcf) => {
                vcf.begin_format_field();
                for (i, s) in per_sample.iter().enumerate() {
                    if s.is_empty() {
                        // r[impl vcf_writer.missing_dot]
                        vcf.sample_bufs[i].push(b'.');
                        continue;
                    }
                    push_ints(&mut vcf.sample_bufs[i], s.iter().copied());
                }
                vcf.commit_format_field(id);
            }
        }
        Ok(())
    }
    fn put_format_string(&mut self, id: &FieldId, values: &[&str]) -> Result<(), VcfError> {
        self.format_str(id, values, Escape::Percent)
    }
    // r[impl record_encoder.format_state_queries]
}

// r[impl vcf_passthrough.error_position]
impl<S: FormatPhase> FormatEncoder for RecordEncoder<'_, S> {
    located! {
        format_gt => put_format_gt(id: &FieldId, gts: &[Genotype]);
        format_int => put_format_int(id: &FieldId, values: &[i32]);
        format_float => put_format_float(id: &FieldId, values: &[f32]);
        format_int_opt => put_format_int_opt(id: &FieldId, values: &[Option<i32>]);
        format_float_opt => put_format_float_opt(id: &FieldId, values: &[Option<f32>]);
        format_ints => put_format_ints(id: &FieldId, per_sample: &[&[i32]]);
        format_floats => put_format_floats(id: &FieldId, per_sample: &[&[f32]]);
        format_float_opts => put_format_float_opts(id: &FieldId, per_sample: &[&[Option<f32>]]);
        format_int_opts => put_format_int_opts(id: &FieldId, per_sample: &[&[Option<i32>]]);
        format_string => put_format_string(id: &FieldId, values: &[&str]);
    }
    fn n_allele(&self) -> usize {
        match &self.inner {
            EncoderInner::Bcf(e) => e.n_allele as usize,
            EncoderInner::Vcf(v) => v.n_allele as usize,
        }
    }
    fn n_alt(&self) -> usize {
        match &self.inner {
            EncoderInner::Bcf(e) => e.n_alt as usize,
            EncoderInner::Vcf(v) => v.n_alt as usize,
        }
    }
    fn n_samples(&self) -> usize {
        match &self.inner {
            EncoderInner::Bcf(e) => e.n_sample as usize,
            EncoderInner::Vcf(v) => v.n_samples as usize,
        }
    }
}

impl<'a> RecordEncoder<'a, WithSamples> {
    // r[impl record_encoder.emit+2]
    pub fn emit(mut self) -> Result<(), VcfError> {
        emit_inner(&mut self.inner, self.record)
    }
}

// ── Edit: removal and emit ─────────────────────────────────────────────

impl<S> RecordEncoder<'_, S> {
    // r[impl vcf_passthrough.edit.remove+2]
    /// Take INFO field `id` out of the encoded fields, and out of the
    /// record's length; whether it was among them.
    pub(crate) fn take_info(&mut self, id: &FieldId) -> bool {
        self.record.rlen.forget_info(id.dict_idx());
        match &mut self.inner {
            EncoderInner::Bcf(enc) => {
                let removed = enc.info_tracker.remove(enc.shared_buf, id.dict_idx(), false);
                enc.n_info = enc.n_info.saturating_sub(u16::from(removed));
                removed
            }
            EncoderInner::Vcf(vcf) => {
                let removed = vcf.info_tracker.remove(vcf.buf, id.dict_idx(), true);
                vcf.info_count = vcf.info_count.saturating_sub(u16::from(removed));
                removed
            }
        }
    }

    // r[impl vcf_passthrough.edit.remove+2]
    /// Take FORMAT field `id` out of the encoded fields, for every sample,
    /// and out of the record's length; whether it was among them. Without
    /// an encoded GT there are no ploidies to count `Number=G` by.
    pub(crate) fn take_format(&mut self, id: &FieldId) -> bool {
        self.record.rlen.forget_format(id.dict_idx());
        let removed = match &mut self.inner {
            EncoderInner::Bcf(enc) => {
                let removed = enc.fmt_tracker.remove(enc.indiv_buf, id.dict_idx(), false);
                enc.n_fmt = enc.n_fmt.saturating_sub(u8::from(removed));
                removed
            }
            EncoderInner::Vcf(vcf) => {
                let position = vcf.fmt_keys.iter().position(|k| k.as_str() == id.name());
                match position.filter(|_| vcf.fmt_seen.remove(id.dict_idx())) {
                    Some(idx) => {
                        let total = vcf.fmt_keys.len();
                        vcf.fmt_keys.remove(idx);
                        for buf in vcf.sample_bufs.iter_mut() {
                            remove_colon_field(buf, idx, total);
                        }
                        true
                    }
                    None => false,
                }
            }
        };
        if removed && id.name() == "GT" {
            self.record.ploidies.clear();
        }
        removed
    }
}

#[cfg(test)]
impl RecordEncoder<'_, Reencoded> {
    /// [`RecordEdit::remove_info`], of a record that is all encoded.
    pub(crate) fn remove_info_id(&mut self, id: &FieldId) -> Result<bool, VcfError> {
        self.begin_field(id)?;
        Ok(self.take_info(id))
    }

    /// [`RecordEdit::remove_format`], of a record that is all encoded.
    pub(crate) fn remove_format_id(&mut self, id: &FieldId) -> Result<bool, VcfError> {
        self.begin_field(id)?;
        Ok(self.take_format(id))
    }

    pub(crate) fn emit(mut self) -> Result<(), VcfError> {
        emit_inner(&mut self.inner, self.record)
    }
}

impl RecordEncoder<'_, Edit> {
    // r[impl vcf_passthrough.edit.remove+2]
    /// Remove INFO field `key` from the record, keeping the others in order;
    /// whether it was there.
    ///
    /// The stored record's site columns (POS and the REF span, ID, alleles,
    /// QUAL, FILTER, a BCF record's sample count) and its INFO keys and
    /// their layout are read for the answer, and fail it if
    /// they cannot be read; the values are not, so `true` does not mean
    /// that [`emit`](Self::emit) takes the record.
    ///
    /// # Errors
    /// [`VcfError::ForeignKey`] for a key of another header, and what the
    /// stored record's INFO keys fail to be read with.
    pub fn remove_info<V>(&mut self, key: &InfoKey<V>) -> Result<bool, VcfError> {
        let removed = self.remove_info_id(&key.0);
        removed.map_err(|e| self.located(e))
    }

    pub(crate) fn remove_info_id(&mut self, id: &FieldId) -> Result<bool, VcfError> {
        self.begin_field(id)?;
        let encoded = self.take_info(id);
        // Removed before: the stored field is gone already.
        let stored = self.record.pending.removed_info.insert(id.dict_idx())
            && fused::holds(self, KeyKind::Info, id.dict_idx())?;
        Ok(encoded || stored)
    }

    // r[impl vcf_passthrough.edit.remove+2]
    /// Remove FORMAT field `key` from the record, for every sample, keeping
    /// the others in order; whether it was there.
    ///
    /// The stored record's site columns (POS and the REF span, ID, alleles,
    /// QUAL, FILTER, a BCF record's sample count) and its FORMAT keys and
    /// their layout (each sample's cells of a VCF line, every GT's syntax in
    /// a BCF record, and END, SVLEN and the LEN values of a VCF line whose
    /// FORMAT holds LEN) are read for the answer, and fail it if they cannot
    /// be read; the other values are not, nor is a VCF line's GT syntax, so
    /// `true` does not mean that [`emit`](Self::emit) takes the record.
    ///
    /// # Errors
    /// [`VcfError::ForeignKey`] for a key of another header, and what the
    /// stored record's FORMAT keys fail to be read with.
    pub fn remove_format<V>(&mut self, key: &FormatKey<V>) -> Result<bool, VcfError> {
        let removed = self.remove_format_id(&key.0);
        removed.map_err(|e| self.located(e))
    }

    pub(crate) fn remove_format_id(&mut self, id: &FieldId) -> Result<bool, VcfError> {
        self.begin_field(id)?;
        let encoded = self.take_format(id);
        let stored = self.record.pending.removed_format.insert(id.dict_idx())
            && fused::holds(self, KeyKind::Format, id.dict_idx())?;
        if stored && id.name() == "GT" {
            // Its ploidies are not to be read from the stored record now.
            self.record.ploidies.clear();
            self.record.pending.ploidies_settled = true;
        }
        Ok(encoded || stored)
    }

    // r[impl vcf_passthrough.edit.emit]
    // r[impl vcf_passthrough.transfer+3]
    /// Write the record (see [`RecordEncoder::<WithSamples>::emit`]).
    ///
    /// # Errors
    /// What the stored record's fields fail with (see
    /// [`Writer::copy_record_with`](super::Writer::copy_record_with)): a
    /// malformed value is [`VcfError::Read`]. Nothing of a failed record is
    /// written, and the writer takes the next one.
    pub fn emit(mut self) -> Result<(), VcfError> {
        let written = fused::transfer(&mut self);
        written.map_err(|e| self.located(e))
    }

    // r[impl vcf_passthrough.error_position]
    /// `error`, naming the record this copies.
    #[cold]
    fn located(&self, error: VcfError) -> VcfError {
        match &self.record.pending.record {
            Some(kept) => error.at_record(|| kept.place()),
            None => error,
        }
    }

    /// The allele count of a stored record, for the encoder's state queries.
    pub(crate) fn expect_alleles(&mut self, n_allele: u16) {
        let n_alt = n_allele.saturating_sub(1);
        match &mut self.inner {
            EncoderInner::Bcf(e) => (e.n_allele, e.n_alt) = (n_allele, n_alt),
            EncoderInner::Vcf(v) => (v.n_allele, v.n_alt) = (n_allele, n_alt),
        }
    }
}

pub(crate) use fused::stored_allele_count;

/// Remove the `idx`-th of `total` colon-delimited fields of `buf` with one
/// of its separators: the one before it, or for the first field the one after.
fn remove_colon_field(buf: &mut Vec<u8>, idx: usize, total: usize) {
    if total <= 1 {
        buf.clear();
        return;
    }
    let (start, end) = nth_colon_field(buf, idx);
    let range = if idx == 0 {
        start..end.saturating_add(1).min(buf.len())
    } else {
        start.saturating_sub(1)..end
    };
    buf.drain(range);
}

// ── Emit ───────────────────────────────────────────────────────────────

// r[impl record_encoder.rlen]
fn emit_inner(inner: &mut EncoderInner<'_>, record: &mut RecordState) -> Result<(), VcfError> {
    match inner {
        EncoderInner::Bcf(enc) => {
            let rlen = record.rlen.compute(i64::from(enc.pos_0based), i64::from(enc.rlen));
            enc.set_rlen(i32::try_from(rlen).map_err(|_| overflow("rlen", rlen, "i32"))?);
            enc.emit_inner()
        }
        EncoderInner::Vcf(vcf) => {
            let rlen = record.rlen.compute(i64::from(vcf.pos_0based), i64::from(vcf.rlen));
            vcf.rlen = u32::try_from(rlen).map_err(|_| overflow("rlen", rlen, "u32"))?;
            vcf_emit(vcf)
        }
    }
}

fn overflow(field: &'static str, value: i64, target_type: &'static str) -> VcfError {
    VcfError::ValueOverflow { field, value: value.unsigned_abs(), target_type }
}

fn vcf_emit(vcf: &mut VcfEncoderFields<'_>) -> Result<(), VcfError> {
    if !vcf.fmt_keys.is_empty() && vcf.n_samples == 0 {
        return Err(VcfError::FormatDataWithoutSamples);
    }
    if !vcf.filter_written {
        vcf.buf.extend_from_slice(b".\t");
    }
    // r[impl vcf_writer.missing_dot]
    if vcf.info_count == 0 {
        vcf.buf.push(b'.');
    }
    // r[impl vcf_writer.format_serialization+2]
    if vcf.fmt_keys.is_empty() && vcf.n_samples > 0 {
        vcf.buf.extend_from_slice(b"\t.");
        for _ in 0..vcf.n_samples {
            vcf.buf.extend_from_slice(b"\t.");
        }
    }
    if !vcf.fmt_keys.is_empty() {
        vcf.buf.push(b'\t');
        for (i, key) in vcf.fmt_keys.iter().enumerate() {
            if i > 0 {
                vcf.buf.push(b':');
            }
            vcf.buf.extend_from_slice(key.as_bytes());
        }
        for sample_buf in vcf.sample_bufs.iter() {
            vcf.buf.push(b'\t');
            vcf.buf.extend_from_slice(sample_buf);
        }
    }
    vcf.buf.push(b'\n');
    vcf.write_line()
}

impl VcfEncoderFields<'_> {
    /// Write the finished line in `buf` and index it.
    fn write_line(&mut self) -> Result<(), VcfError> {
        let beg = u64::from(self.pos_0based);
        let end = beg.saturating_add(u64::from(self.rlen));
        self.output.record(&[self.buf], self.tid, beg, end)
    }
}

// ── Helpers ────────────────────────────────────────────────────────────

fn encode_array_values<T: BcfValue>(buf: &mut Vec<u8>, values: &[T]) {
    let mut type_code = 0u8;
    for v in values {
        let tc = v.scalar_type_code();
        if tc > type_code {
            type_code = tc;
        }
    }
    if type_code == 0 {
        type_code = T::TYPE_CODE;
    }
    encode_type_byte(buf, values.len(), type_code);
    for v in values {
        v.encode_bcf_as(buf, type_code);
    }
}
