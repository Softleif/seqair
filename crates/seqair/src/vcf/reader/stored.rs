//! [`Raw`]: a record as stored, for passing on
//! (`r[vcf_passthrough.raw]`), and [`CopySource`], what a
//! [`Writer`](crate::vcf::Writer) copies from.

use super::error::{RecordAt, RecordError, RecordPlace, VcfReadError};
use super::fields::{Fields, PlanContext, PlanError, Sections};
use super::file::FileShared;
use super::full::FullRecord;
use super::index::{FormatIndex, SectionIndex};
use super::info::InfoRef;
use super::locus::{Locus, VcfPos};
use super::raw::{BcfRecord, Fixed, RawRecord, Repr, TextCols, TextRecord};
use super::samples::SamplesRef;
use super::site::{SiteParts, SiteRef};
use crate::vcf::header::HeaderId;
use crate::vcf::record_encoder::ContigId;
use std::cell::RefCell;
use std::sync::Arc;

// r[impl vcf_passthrough.raw]
/// A record's bytes as stored (a BCF record's sections or the VCF line),
/// its contig, and the file it was read from. Filling one decodes nothing:
/// read it beside the components you decide by, and hand it to
/// [`Writer::copy_record`](crate::vcf::Writer::copy_record).
pub struct Raw {
    kept: Kept,
    /// What the views of [`Self::views`] borrow, decoded there.
    site: SiteParts,
    info_index: RefCell<SectionIndex>,
    format_index: RefCell<FormatIndex>,
}

/// A record as stored, with where it was read and, for VCF text, its
/// columns once found: plain owned data, as a writer keeps the record it
/// copies (so the writer stays `Sync`), where a [`Raw`] adds the scratch
/// its views decode into.
#[derive(Debug, Clone)]
pub(crate) struct Kept {
    bytes: Vec<u8>,
    file: Arc<FileShared>,
    contig: ContigId,
    at: RecordAt,
    cols: TextCols,
    /// Whether `cols` are this record's: found once, by the first to ask.
    located: bool,
}

/// The stored record; the buffers of its views are not part of it.
impl Clone for Raw {
    fn clone(&self) -> Self {
        Self::from_kept(self.kept.clone())
    }
}

// r[impl vcf_reader.debug]
impl std::fmt::Debug for Raw {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Raw")
            .field("contig", &self.kept.contig.name())
            .field("bytes", &self.kept.bytes.len())
            .finish_non_exhaustive()
    }
}

/// A stored BCF record's shared and individual sections and its fixed
/// fields: a record shorter than its lengths say is cut short.
fn bcf_frame(record: &[u8]) -> Result<(&[u8], &[u8], Fixed), RecordError> {
    let (shared, indiv) = bcf_sections(record).ok_or(RecordError::Truncated)?;
    Ok((shared, indiv, Fixed::parse(shared)?))
}

/// A BCF record's shared and individual sections, by its `l_shared`.
pub(crate) fn bcf_sections(record: &[u8]) -> Option<(&[u8], &[u8])> {
    let l_shared = usize::try_from(u32::from_le_bytes(*record.first_chunk::<4>()?)).ok()?;
    record.get(8..)?.split_at_checked(l_shared)
}

/// A stored record, located but not decoded.
pub(crate) struct Located<'a> {
    pub(crate) file: &'a FileShared,
    pub(crate) contig: &'a ContigId,
    /// 0-based, as the reader parsed it; `None` for a VCF text POS that is
    /// not a number.
    pub(crate) pos: Option<i64>,
    pub(crate) bytes: StoredBytes<'a>,
}

pub(crate) enum StoredBytes<'a> {
    /// The two sections, and the fixed fields that start the shared one.
    Bcf {
        shared: &'a [u8],
        indiv: &'a [u8],
        fixed: Fixed,
    },
    Text {
        line: &'a [u8],
        cols: &'a TextCols,
    },
}

/// A record's parts as borrowed views, for decoding it part by part.
pub(crate) struct Views<'a> {
    pub(crate) contig: &'a ContigId,
    pub(crate) start: VcfPos,
    pub(crate) site: SiteRef<'a>,
    pub(crate) info: InfoRef<'a>,
    pub(crate) samples: SamplesRef<'a>,
}

impl Kept {
    pub(crate) fn of(
        bytes: &[u8],
        file: &Arc<FileShared>,
        contig: &ContigId,
        at: RecordAt,
    ) -> Self {
        Self {
            bytes: bytes.to_vec(),
            file: Arc::clone(file),
            contig: contig.clone(),
            at,
            cols: TextCols::default(),
            located: false,
        }
    }

    /// Overwrite with another record, keeping the buffers.
    pub(crate) fn assign(
        &mut self,
        bytes: &[u8],
        file: &Arc<FileShared>,
        contig: &ContigId,
        at: RecordAt,
    ) {
        self.bytes.clear();
        self.bytes.extend_from_slice(bytes);
        self.located = false;
        if !Arc::ptr_eq(&self.file, file) {
            self.file = Arc::clone(file);
        }
        if self.contig != *contig {
            self.contig.clone_from(contig);
        }
        self.at = at;
    }

    /// Where the record was read, for an error of copying it.
    pub(crate) fn place(&self) -> RecordPlace {
        self.at.place(&self.file)
    }

    /// The text line's columns, found once.
    fn find_cols(&mut self) -> Result<(), RecordError> {
        if !self.located {
            self.cols.find(&self.bytes)?;
            self.located = true;
        }
        Ok(())
    }

    /// The record's bytes by format, a text line's columns found here, for
    /// a walk that decodes them itself.
    ///
    /// # Errors
    /// What a reader finds wrong with the record's frame: a VCF line of
    /// too few columns, a BCF record shorter than its lengths say.
    pub(crate) fn located(&mut self) -> Result<Located<'_>, RecordError> {
        let bytes = if self.file.is_text() {
            self.find_cols()?;
            StoredBytes::Text { line: &self.bytes, cols: &self.cols }
        } else {
            let (shared, indiv, fixed) = bcf_frame(&self.bytes)?;
            StoredBytes::Bcf { shared, indiv, fixed }
        };
        Ok(Located { file: &self.file, contig: &self.contig, pos: self.at.pos, bytes })
    }
}

impl Raw {
    pub(crate) fn of(
        bytes: &[u8],
        file: &Arc<FileShared>,
        contig: &ContigId,
        at: RecordAt,
    ) -> Self {
        Self::from_kept(Kept::of(bytes, file, contig, at))
    }

    /// A record kept by a writer, with fresh scratch for its views.
    pub(crate) fn from_kept(kept: Kept) -> Self {
        Self {
            kept,
            site: SiteParts::default(),
            info_index: RefCell::default(),
            format_index: RefCell::default(),
        }
    }

    /// Overwrite with another record, keeping the buffers.
    pub(crate) fn assign(
        &mut self,
        bytes: &[u8],
        file: &Arc<FileShared>,
        contig: &ContigId,
        at: RecordAt,
    ) {
        self.kept.assign(bytes, file, contig, at);
    }

    /// The record as stored: for BCF, `l_shared`, `l_indiv` and both
    /// sections; for VCF text, the line.
    pub fn raw_bytes(&self) -> &[u8] {
        &self.kept.bytes
    }

    /// The header the record was read with.
    pub fn header_id(&self) -> HeaderId {
        self.kept.file.header.id()
    }

    pub(crate) fn file(&self) -> &Arc<FileShared> {
        &self.kept.file
    }

    pub(crate) fn contig(&self) -> &ContigId {
        &self.kept.contig
    }

    pub(crate) fn at(&self) -> RecordAt {
        self.kept.at
    }

    /// Where the record was read, for an error of copying it.
    pub(crate) fn place(&self) -> RecordPlace {
        self.kept.place()
    }

    /// The record's contig, start and end.
    ///
    /// # Errors
    /// [`VcfReadError::Record`] for a position or span outside VCF's range,
    /// a VCF text POS that is not a number, or a record cut short.
    pub fn locus(&self) -> Result<Locus, VcfReadError> {
        let (file, at) = (&self.kept.file, self.kept.at);
        let (info_index, format_index) = (RefCell::default(), RefCell::default());
        let mut cols = TextCols::default();
        let repr = if file.is_text() {
            cols.find(&self.kept.bytes).map_err(|e| at.error(file, e))?;
            Repr::Text(TextRecord { line: &self.kept.bytes, cols: &cols })
        } else {
            let (shared, indiv, fixed) =
                bcf_frame(&self.kept.bytes).map_err(|e| at.error(file, e))?;
            let info_start = shared.len();
            Repr::Bcf(BcfRecord { bytes: &self.kept.bytes, shared, indiv, fixed, info_start })
        };
        let raw = RawRecord {
            file,
            contig: &self.kept.contig,
            at,
            sections: Sections::FIXED,
            site: None,
            info_index: &info_index,
            format_index: &format_index,
            repr,
        };
        raw.locus()
    }

    /// The record's site columns, decoded here, and views of its INFO and
    /// FORMAT data, indexed on first access.
    pub(crate) fn views(&mut self) -> Result<Views<'_>, VcfReadError> {
        self.info_index.get_mut().reset();
        self.format_index.get_mut().reset();
        let at = self.kept.at;
        if self.kept.file.is_text() {
            self.kept.find_cols().map_err(|e| at.error(&self.kept.file, e))?;
        }
        let Kept { bytes, file, contig, cols, .. } = &self.kept;
        let repr = if file.is_text() {
            self.site.decode_text(bytes, cols, file).map_err(|e| at.error(file, e))?;
            Repr::Text(TextRecord { line: bytes, cols })
        } else {
            let (shared, indiv, fixed) = bcf_frame(bytes).map_err(|e| at.error(file, e))?;
            let info_start = self
                .site
                .decode_bcf(shared, fixed.n_allele, fixed.qual, file)
                .map_err(|e| at.error(file, e))?;
            Repr::Bcf(BcfRecord { bytes, shared, indiv, fixed, info_start })
        };
        let raw = RawRecord {
            file,
            contig,
            at,
            sections: Sections::SITE.union(Sections::INFO).union(Sections::SAMPLES),
            site: Some(&self.site),
            info_index: &self.info_index,
            format_index: &self.format_index,
            repr,
        };
        Ok(Views {
            contig,
            start: raw.span()?.0,
            site: raw.site()?,
            info: raw.info()?,
            samples: raw.samples()?,
        })
    }
}

// r[impl vcf_passthrough.raw]
impl Fields for Raw {
    type Plan = ();

    fn plan(_: &PlanContext<'_>) -> Result<(), PlanError> {
        Ok(())
    }

    /// The FORMAT bytes, which a reader may otherwise skip. Nothing is
    /// decoded for it, not even where INFO starts.
    fn needs(_: &()) -> Sections {
        Sections::SAMPLES
    }

    fn new(_: &(), raw: RawRecord<'_>) -> Result<Self, VcfReadError> {
        Ok(Self::of(raw.bytes(), raw.file, raw.contig, raw.at()))
    }

    fn fill(&mut self, _: &(), raw: RawRecord<'_>) -> Result<(), VcfReadError> {
        self.assign(raw.bytes(), raw.file, raw.contig, raw.at());
        Ok(())
    }
}

pub(crate) mod sealed {
    use super::{FullRecord, Raw};

    /// Which of the two a [`CopySource`](super::CopySource) is.
    pub enum Source<'a> {
        Full(&'a FullRecord),
        Raw(&'a Raw),
    }

    pub trait Sealed {
        fn source(&self) -> Source<'_>;
    }
}
pub(crate) use sealed::Source;

// r[impl vcf_passthrough.raw]
/// A record a [`Writer`](crate::vcf::Writer) can copy: [`FullRecord`] or
/// [`Raw`]. Sealed.
pub trait CopySource: sealed::Sealed {}

impl sealed::Sealed for FullRecord {
    fn source(&self) -> Source<'_> {
        Source::Full(self)
    }
}
impl CopySource for FullRecord {}

impl sealed::Sealed for Raw {
    fn source(&self) -> Source<'_> {
        Source::Raw(self)
    }
}
impl CopySource for Raw {}
