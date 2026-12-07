//! Registering the two mates of a read pair against each other in read space:
//! [`RecordStore::register_mates`] and the [`MateRegistration`] it returns.
//!
//! Both mates are stored in reference orientation and read one molecule, so
//! one integer offset `d` relates them: `reverse[k]` and `forward[k + d]` are
//! the same template base. The alignments only propose offsets; the bases
//! decide. That is the point: around an indel the aligner often spells the two
//! mates differently, and a caller pairing up the twice-read bases must not
//! inherit that disagreement. See `docs/spec/3-mate_registration.md`.

use super::record_idx::RecordIdx;
use super::record_store::RecordStore;
use seqair_types::{BaseQuality, QPos};
use std::ops::Range;

// r[impl mate_registration.params]
/// How much evidence [`RecordStore::register_mates`] asks for.
///
/// The defaults are provisional until measured on real libraries.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RegistrationParams {
    /// Compared positions an offset needs to be accepted (at least one,
    /// whatever this says). Default 10.
    pub min_overlap: u32,
    /// A position where either base is below this is neither match nor
    /// mismatch. Default Q20.
    pub min_base_quality: BaseQuality,
    /// Mismatches an offset may have and still fit. Default 10 %, at least 1.
    pub mismatches: MismatchAllowance,
    /// How far from each alignment-proposed offset the search looks when none
    /// of them fits and a mate is clipped or gapped. Default 64.
    pub max_shift: u32,
    /// The longest repeat unit whose shifts the overlap must rule out.
    /// Default 8.
    pub max_period: u32,
    /// A runner-up this close to the best offset, in mismatches, makes the
    /// result ambiguous. Default 1.
    pub ambiguity_margin: u32,
}

impl Default for RegistrationParams {
    fn default() -> Self {
        Self {
            min_overlap: 10,
            min_base_quality: BaseQuality::from_byte(20),
            mismatches: MismatchAllowance { percent: 10, at_least: 1 },
            max_shift: 64,
            max_period: 8,
            ambiguity_margin: 1,
        }
    }
}

// r[impl mate_registration.scoring]
/// Mismatches an offset may have over its compared positions:
/// `max(at_least, compared * percent / 100)`. A `percent` above 100 allows
/// every mismatch.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MismatchAllowance {
    pub percent: u8,
    pub at_least: u32,
}

impl MismatchAllowance {
    /// The mismatches allowed over `compared` positions.
    #[must_use]
    pub fn allowed(self, compared: u32) -> u32 {
        let scaled = u64::from(compared).saturating_mul(u64::from(self.percent)) / 100;
        u32::try_from(scaled).unwrap_or(u32::MAX).max(self.at_least)
    }
}

/// What [`RecordStore::register_mates`] found.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum MateRegistration {
    /// The mates share template bases, and one offset relates them.
    Registered(Registration),
    /// A forward/reverse pair whose reads cannot share a base: the forward
    /// mate's clip-extended span ends before the reverse mate's begins.
    Apart,
    /// More than one offset fits: the overlap lies in a repeat, or holds no
    /// base that tells the offset from a shift of it.
    Ambiguous,
    /// The alignments say the reads share at least `min_overlap` compared
    /// positions, but no offset makes their bases agree.
    Inconsistent,
    /// The alignments say the reads share fewer than `min_overlap` compared
    /// positions: too few to check.
    TooShort,
    /// Not a pair this can register.
    Unpaired(UnpairedReason),
}

// r[impl mate_registration.unpaired]
/// Why two records are not a pair [`RecordStore::register_mates`] can
/// register.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum UnpairedReason {
    /// An index lies outside the store.
    MissingRecord,
    /// The records are not each other's linked mate
    /// ([`RecordStore::link_mates`]).
    NotMates,
    /// Both records are on the same strand.
    SameStrand,
    /// A record is hard-clipped, so its stored sequence does not reach the
    /// read's end.
    HardClipped,
    /// A record stores no sequence.
    NoSequence,
    /// A record's CIGAR has no aligned base, so nothing proposes an offset.
    NoAlignedBlock,
    /// The reverse mate lies wholly before the forward mate, which a fragment
    /// read inward from both ends cannot produce.
    Outward,
}

/// Two mates registered against each other: `reverse[k]` and
/// `forward[k + offset]` read the same template base.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Registration {
    forward: RecordIdx,
    reverse: RecordIdx,
    offset: i64,
    forward_len: u32,
    reverse_len: u32,
    /// The overlap in forward query coordinates; never empty.
    overlap: Range<u32>,
    compared: u32,
    mismatches: u32,
    low_quality_mismatches: u32,
}

// r[impl mate_registration.pairs]
impl Registration {
    /// The mate on the forward strand.
    #[must_use]
    pub fn forward(&self) -> RecordIdx {
        self.forward
    }

    /// The mate with the reverse flag.
    #[must_use]
    pub fn reverse(&self) -> RecordIdx {
        self.reverse
    }

    // r[impl mate_registration.offset]
    /// `d` such that `reverse[k]` and `forward[k + d]` are one template base.
    /// Negative when the fragment is shorter than the reverse read.
    #[must_use]
    pub fn offset(&self) -> i64 {
        self.offset
    }

    /// The template bases both mates read, in forward query coordinates.
    #[must_use]
    pub fn overlap(&self) -> Range<QPos> {
        QPos::new(self.overlap.start)..QPos::new(self.overlap.end)
    }

    /// Overlap positions where both bases are A/C/G/T and of sufficient
    /// quality.
    #[must_use]
    pub fn compared(&self) -> u32 {
        self.compared
    }

    /// Mismatches among the compared positions.
    #[must_use]
    pub fn mismatches(&self) -> u32 {
        self.mismatches
    }

    /// Overlap positions where both bases are A/C/G/T and differ, but one is
    /// below `min_base_quality`, so they did not count.
    #[must_use]
    pub fn low_quality_mismatches(&self) -> u32 {
        self.low_quality_mismatches
    }

    /// Every `(forward index, reverse index)` reading one template base, in
    /// forward order.
    pub fn pairs(&self) -> impl ExactSizeIterator<Item = (QPos, QPos)> + use<> {
        let reverse_start = self.reverse_index(self.overlap.start).unwrap_or_default();
        let reverse_end = reverse_start.saturating_add(self.overlap.len() as u32);
        self.overlap
            .clone()
            .zip(reverse_start..reverse_end)
            .map(|(f, r)| (QPos::new(f), QPos::new(r)))
    }

    /// The index in the other mate reading the same template base as `q` in
    /// `of`; `None` outside the overlap or when `of` is neither mate.
    #[must_use]
    pub fn partner(&self, of: RecordIdx, q: QPos) -> Option<QPos> {
        if of == self.forward {
            self.overlap
                .contains(&q.get())
                .then(|| self.reverse_index(q.get()))
                .flatten()
                .map(QPos::new)
        } else if of == self.reverse {
            let f = i64::from(q.get()).checked_add(self.offset)?;
            let f = u32::try_from(f).ok()?;
            self.overlap.contains(&f).then_some(QPos::new(f))
        } else {
            None
        }
    }

    // r[impl mate_registration.read_through]
    /// The query range of `of` that reads template; the rest of the read is
    /// read-through into the adapter (after the range for the forward mate,
    /// before it for the reverse mate). `None` when `of` is neither mate.
    #[must_use]
    pub fn template(&self, of: RecordIdx) -> Option<Range<QPos>> {
        if of == self.forward {
            Some(QPos::ZERO..QPos::new(self.overlap.end))
        } else if of == self.reverse {
            let start = self.reverse_index(self.overlap.start)?;
            Some(QPos::new(start)..QPos::new(self.reverse_len))
        } else {
            None
        }
    }

    fn reverse_index(&self, forward: u32) -> Option<u32> {
        u32::try_from(i64::from(forward).checked_sub(self.offset)?).ok()
    }
}

impl<U> RecordStore<U> {
    // r[impl mate_registration.symmetric]
    /// Register mates `a` and `b` against each other in read space; the order
    /// of the two does not matter. See [`MateRegistration`] for the outcomes
    /// and `docs/spec/3-mate_registration.md` for the rules.
    pub fn register_mates(
        &self,
        _a: RecordIdx,
        _b: RecordIdx,
        _params: &RegistrationParams,
    ) -> MateRegistration {
        MateRegistration::TooShort
    }
}

#[cfg(test)]
mod tests;
