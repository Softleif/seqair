//! Registering the two mates of a read pair against each other in read space:
//! [`RecordStore::register_mates`] and the [`MateRegistration`] it returns.
//!
//! Both mates are stored in reference orientation and read one molecule, so
//! one integer offset `d` relates them: `reverse[k]` and `forward[k + d]` are
//! the same template base. The alignments only propose offsets; the bases
//! decide. That is the point: around an indel the aligner often spells the two
//! mates differently, and a caller pairing up the twice-read bases must not
//! inherit that disagreement. See `docs/spec/3-mate_registration.md`.

use super::cigar::{CigarOp, CigarOpType};
use super::record_idx::{RecordIdx, RecordRef};
use super::record_store::RecordStore;
use seqair_types::{BaseQuality, IupacBase, QPos, SmallVec};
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
    /// A shift of the offset by a period that comes this close to it, in
    /// mismatches over the overlap, makes the result ambiguous. Default 1.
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
        let reverse_end =
            reverse_start.saturating_add(self.overlap.end.saturating_sub(self.overlap.start));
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
        a: RecordIdx,
        b: RecordIdx,
        params: &RegistrationParams,
    ) -> MateRegistration {
        match Pair::new(self, a, b, params.min_base_quality) {
            Ok(pair) => pair.register(params),
            Err(reason) => MateRegistration::Unpaired(reason),
        }
    }
}

/// One mate, as registration reads it.
struct Mate {
    idx: RecordIdx,
    /// `reference - query` of each aligned block, deduplicated: the
    /// diagonal on which the block lies.
    diagonals: SmallVec<i64, 8>,
    /// First and last (inclusive) reference position of the alignment
    /// extended by its soft clips.
    span: (i64, i64),
    clipped_or_gapped: bool,
}

impl Mate {
    fn new<U>(rec: RecordRef<'_, U>, diagonals: SmallVec<i64, 8>) -> Self {
        Self {
            idx: rec.idx(),
            diagonals,
            span: (
                rec.pos.as_i64().saturating_sub(i64::from(rec.leading_soft_clip)),
                rec.end_pos.as_i64().saturating_add(i64::from(rec.trailing_soft_clip)),
            ),
            clipped_or_gapped: rec.leading_soft_clip > 0
                || rec.trailing_soft_clip > 0
                || rec.indel_bases > 0,
        }
    }
}

// r[impl mate_registration.candidates]
/// The diagonals of `cigar`'s aligned blocks, for an alignment starting at
/// `pos`.
fn diagonals(pos: i64, cigar: &[CigarOp]) -> SmallVec<i64, 8> {
    let (mut reference, mut query) = (pos, 0i64);
    let mut out = SmallVec::new();
    for op in cigar {
        let len = i64::from(op.len());
        let aligned = matches!(
            op.op_type(),
            CigarOpType::Match | CigarOpType::SeqMatch | CigarOpType::SeqMismatch
        );
        let diagonal = reference.saturating_sub(query);
        if aligned && len > 0 && !out.contains(&diagonal) {
            out.push(diagonal);
        }
        if op.consumes_ref() {
            reference = reference.saturating_add(len);
        }
        if op.consumes_query() {
            query = query.saturating_add(len);
        }
    }
    out
}

/// What one offset's overlap shows.
#[derive(Debug, Default, Clone, Copy)]
struct Score {
    compared: u32,
    mismatches: u32,
    low_quality_mismatches: u32,
}

/// The two reads' bases and qualities, forward first.
struct Reads<'s> {
    forward: &'s [IupacBase],
    forward_qual: &'s [BaseQuality],
    reverse: &'s [IupacBase],
    reverse_qual: &'s [BaseQuality],
    min_quality: u8,
}

/// Whether a 4-bit base code is A, C, G or T: the one-bit codes 1, 2, 4 and 8.
#[inline]
fn is_acgt(code: u8) -> bool {
    const ACGT_CODES: u16 = (1 << 1) | (1 << 2) | (1 << 4) | (1 << 8);
    ACGT_CODES.checked_shr(u32::from(code)).is_some_and(|bits| bits & 1 == 1)
}

impl Reads<'_> {
    // r[impl mate_registration.offset]
    /// The overlap at offset `d` in forward coordinates, `None` when empty.
    fn overlap(&self, d: i64) -> Option<Range<u32>> {
        let forward_len = i64::try_from(self.forward.len()).ok()?;
        let reverse_len = i64::try_from(self.reverse.len()).ok()?;
        let start = d.max(0);
        let end = forward_len.min(d.saturating_add(reverse_len));
        (start < end).then_some(u32::try_from(start).ok()?..u32::try_from(end).ok()?)
    }

    /// The score of offset `d` over its whole overlap; `None` when the reads
    /// do not overlap at `d`, or once more than `cap` mismatches are seen.
    fn score(&self, d: i64, cap: u32) -> Option<Score> {
        self.score_in(d, self.overlap(d)?, cap)
    }

    // r[impl mate_registration.scoring]
    // r[impl mate_registration.cost]
    /// The score of offset `d` over the forward indices `within`, which must
    /// lie in its overlap; `None` when they do not, or once more than `cap`
    /// mismatches are seen.
    #[expect(
        clippy::arithmetic_side_effects,
        reason = "each count is at most the overlap's length, a u32"
    )]
    fn score_in(&self, d: i64, within: Range<u32>, cap: u32) -> Option<Score> {
        let reverse_start = usize::try_from(i64::from(within.start).checked_sub(d)?).ok()?;
        let n = within.len();
        let start = within.start as usize;
        let forward = self.forward.get(start..)?.get(..n)?;
        let forward_qual = self.forward_qual.get(start..)?.get(..n)?;
        let reverse = self.reverse.get(reverse_start..)?.get(..n)?;
        let reverse_qual = self.reverse_qual.get(reverse_start..)?.get(..n)?;
        let mut score = Score::default();
        let positions = forward.iter().zip(forward_qual).zip(reverse).zip(reverse_qual);
        for (((&a, &qa), &b), &qb) in positions {
            let (compared, mismatch, low_quality) = self.compare(a, qa, b, qb);
            score.compared += u32::from(compared);
            score.mismatches += u32::from(mismatch);
            score.low_quality_mismatches += u32::from(low_quality);
            if score.mismatches > cap {
                return None;
            }
        }
        Some(score)
    }

    /// One position: (compared, mismatch, mismatch at a poor base).
    #[inline]
    fn compare(
        &self,
        a: IupacBase,
        qa: BaseQuality,
        b: IupacBase,
        qb: BaseQuality,
    ) -> (bool, bool, bool) {
        let (a, b) = (a.code(), b.code());
        let bases = is_acgt(a) & is_acgt(b);
        let differ = bases & (a != b);
        let good = (qa.as_byte() >= self.min_quality) & (qb.as_byte() >= self.min_quality);
        (bases & good, differ & good, differ & !good)
    }
}

/// Two records that passed the preconditions, forward mate first.
struct Pair<'s> {
    forward: Mate,
    reverse: Mate,
    reads: Reads<'s>,
}

impl<'s> Pair<'s> {
    // r[impl mate_registration.unpaired]
    fn new<U>(
        store: &'s RecordStore<U>,
        a: RecordIdx,
        b: RecordIdx,
        min_quality: BaseQuality,
    ) -> Result<Self, UnpairedReason> {
        let ra = store.record(a).ok_or(UnpairedReason::MissingRecord)?;
        let rb = store.record(b).ok_or(UnpairedReason::MissingRecord)?;
        if ra.mate_idx() != Some(b) {
            return Err(UnpairedReason::NotMates);
        }
        if ra.flags.is_reverse() == rb.flags.is_reverse() {
            return Err(UnpairedReason::SameStrand);
        }
        let (forward, reverse) = if ra.flags.is_reverse() { (rb, ra) } else { (ra, rb) };
        let hard_clipped = |rec: &RecordRef<'s, U>| {
            rec.cigar().iter().any(|op| op.op_type() == CigarOpType::HardClip)
        };
        if hard_clipped(&forward) || hard_clipped(&reverse) {
            return Err(UnpairedReason::HardClipped);
        }
        if forward.seq().is_empty() || reverse.seq().is_empty() {
            return Err(UnpairedReason::NoSequence);
        }
        let forward_diagonals = diagonals(forward.pos.as_i64(), forward.cigar());
        let reverse_diagonals = diagonals(reverse.pos.as_i64(), reverse.cigar());
        if forward_diagonals.is_empty() || reverse_diagonals.is_empty() {
            return Err(UnpairedReason::NoAlignedBlock);
        }
        Ok(Self {
            reads: Reads {
                forward: forward.seq(),
                forward_qual: forward.qual(),
                reverse: reverse.seq(),
                reverse_qual: reverse.qual(),
                min_quality: min_quality.as_byte(),
            },
            forward: Mate::new(forward, forward_diagonals),
            reverse: Mate::new(reverse, reverse_diagonals),
        })
    }

    fn register(&self, params: &RegistrationParams) -> MateRegistration {
        let min_compared = params.min_overlap.max(1);
        let allowance = params.mismatches;
        let acceptable =
            |s: &Score| s.compared >= min_compared && s.mismatches <= allowance.allowed(s.compared);

        let mut candidates: SmallVec<i64, 16> = SmallVec::new();
        for f in &self.forward.diagonals {
            for r in &self.reverse.diagonals {
                let d = r.saturating_sub(*f);
                if !candidates.contains(&d) {
                    candidates.push(d);
                }
            }
        }

        let mut fitting: SmallVec<(i64, Score), 4> = SmallVec::new();
        let mut alignments_overlap = false;
        for &d in &candidates {
            if let Some(score) = self.reads.score(d, u32::MAX) {
                alignments_overlap |= score.compared >= min_compared;
                if acceptable(&score) {
                    fitting.push((d, score));
                    if fitting.len() > 1 {
                        // Ambiguous already; the rest cannot change that.
                        break;
                    }
                }
            }
        }

        // r[impl mate_registration.search+2]
        // A candidate that overlaps without fitting may be an indel aligned
        // through with mismatches, which leaves both CIGARs gapless.
        let suspect =
            self.forward.clipped_or_gapped || self.reverse.clipped_or_gapped || alignments_overlap;
        if fitting.is_empty() && suspect {
            self.search(&candidates, params, &mut fitting);
        }

        // r[impl mate_registration.best]
        // r[impl mate_registration.ambiguity]
        let (best, best_score) = match &*fitting {
            [] => return self.no_fit(alignments_overlap),
            [one] => *one,
            [_, _, ..] => return MateRegistration::Ambiguous,
        };

        let Some(overlap) = self.reads.overlap(best) else {
            return MateRegistration::TooShort;
        };

        // r[impl mate_registration.periodic+2]
        let loose_cap = best_score.mismatches.saturating_add(params.ambiguity_margin);
        for p in 1..=params.max_period {
            // Shifted by `+p`, forward `j` meets the partner of `j - p`; by
            // `-p`, that of `j + p`. Both must lie in the overlap; the `p`
            // positions left over are where the best offset's mismatches do
            // not count against the shift.
            let up = overlap.start.saturating_add(p)..overlap.end;
            let down = overlap.start..overlap.end.saturating_sub(p);
            if up.is_empty() {
                break;
            }
            let shifts = [
                (
                    best.saturating_add(i64::from(p)),
                    up,
                    overlap.start..overlap.start.saturating_add(p),
                ),
                (
                    best.saturating_sub(i64::from(p)),
                    down,
                    overlap.end.saturating_sub(p)..overlap.end,
                ),
            ];
            for (shifted, within, left_over) in shifts {
                // The best offset's own mismatches bound the cap from above,
                // so a shift that exceeds that is out without counting them.
                let Some(score) = self.reads.score_in(shifted, within, loose_cap) else {
                    continue;
                };
                let unpaired =
                    self.reads.score_in(best, left_over, u32::MAX).map_or(0, |s| s.mismatches);
                let best_there = best_score.mismatches.saturating_sub(unpaired);
                if score.mismatches <= best_there.saturating_add(params.ambiguity_margin) {
                    return MateRegistration::Ambiguous;
                }
            }
        }

        MateRegistration::Registered(Registration {
            forward: self.forward.idx,
            reverse: self.reverse.idx,
            offset: best,
            forward_len: u32::try_from(self.reads.forward.len()).unwrap_or(u32::MAX),
            reverse_len: u32::try_from(self.reads.reverse.len()).unwrap_or(u32::MAX),
            overlap,
            compared: best_score.compared,
            mismatches: best_score.mismatches,
            low_quality_mismatches: best_score.low_quality_mismatches,
        })
    }

    /// Score every offset within `max_shift` of a candidate, once each, and
    /// keep the acceptable ones.
    ///
    /// Trying many offsets invites a chance fit, so the search asks for one
    /// more compared position per factor of four in the number of offsets it
    /// tries: a random base matches with probability 1/4.
    fn search(
        &self,
        candidates: &[i64],
        params: &RegistrationParams,
        fitting: &mut SmallVec<(i64, Score), 4>,
    ) {
        let min_compared = params.min_overlap.max(1);
        // Offsets whose overlap is at least `min_compared` long.
        let (Ok(forward_len), Ok(reverse_len)) =
            (i64::try_from(self.reads.forward.len()), i64::try_from(self.reads.reverse.len()))
        else {
            return;
        };
        let lowest = i64::from(min_compared).saturating_sub(reverse_len);
        let highest = forward_len.saturating_sub(i64::from(min_compared));
        let shift = i64::from(params.max_shift);
        let mut sorted: SmallVec<i64, 16> = candidates.iter().copied().collect();
        sorted.sort_unstable();
        let mut windows: SmallVec<(i64, i64), 16> = SmallVec::new();
        let mut next = lowest;
        for c in sorted {
            let from = c.saturating_sub(shift).max(next);
            let to = c.saturating_add(shift).min(highest);
            if from <= to {
                windows.push((from, to));
                next = to.saturating_add(1);
            }
        }
        let tried: u64 = windows
            .iter()
            .map(|&(from, to)| {
                u64::try_from(to.saturating_sub(from)).unwrap_or(0).saturating_add(1)
            })
            .sum();
        let mut extra = 0u32;
        while 4u64.saturating_pow(extra) < tried {
            extra = extra.saturating_add(1);
        }
        let needed = min_compared.saturating_add(extra);

        for (from, to) in windows {
            for d in from..=to {
                if candidates.contains(&d) {
                    continue;
                }
                let Some(overlap) = self.reads.overlap(d) else { continue };
                let len = u32::try_from(overlap.len()).unwrap_or(u32::MAX);
                if len < needed {
                    continue;
                }
                let Some(score) = self.reads.score(d, params.mismatches.allowed(len)) else {
                    continue;
                };
                if score.compared >= needed
                    && score.mismatches <= params.mismatches.allowed(score.compared)
                {
                    fitting.push((d, score));
                    if fitting.len() > 1 {
                        // Ambiguous already; the rest cannot change that.
                        return;
                    }
                }
            }
        }
    }

    // r[impl mate_registration.no_fit]
    fn no_fit(&self, alignments_overlap: bool) -> MateRegistration {
        if self.forward.span.1 < self.reverse.span.0 {
            MateRegistration::Apart
        } else if self.reverse.span.1 < self.forward.span.0 {
            MateRegistration::Unpaired(UnpairedReason::Outward)
        } else if alignments_overlap {
            MateRegistration::Inconsistent
        } else {
            MateRegistration::TooShort
        }
    }
}

#[cfg(test)]
mod tests;
