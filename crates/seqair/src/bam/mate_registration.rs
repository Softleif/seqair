//! Registering the two mates of a read pair against each other in read space:
//! [`RecordStore::register_mates`] and the [`MateRegistration`] it returns.
//!
//! Both mates are stored in reference orientation and read one molecule, so
//! one integer offset `d` relates them: `reverse[k]` and `forward[k + d]` are
//! the same template base. The alignments only propose offsets; the bases
//! decide. Every offset within `max_shift` of a proposed one gets one score, a
//! log likelihood ratio in units of `log 4` (`+1` per agreeing compared
//! position, `-3` per disagreeing one). The best offset is registered when it
//! reaches `min_score`, no other offset reaches `rival_score`, and the template
//! it implies holds no tandem copy at the overlap. The last check is there
//! because the bases can exclude an offset only through disagreements at the
//! positions it pairs: inside a tandem repeat an offset that pairs few
//! positions is never excluded, the aligner is wrong by whole units, and the
//! repeat itself is the only witness. See `docs/spec/3-mate_registration.md`,
//! which also states the two classes of pair this cannot decide.

use super::cigar::{CigarOp, CigarOpType};
use super::record_idx::{RecordIdx, RecordRef};
use super::record_store::RecordStore;
use seqair_types::{BaseQuality, IupacBase, QPos, SmallVec};
use std::ops::Range;

/// Reads of up to this many bases are registered without a heap allocation.
const INLINE_READ: usize = 300;

// r[impl mate_registration.params+2]
/// How much evidence [`RecordStore::register_mates`] asks for, in score units
/// of `log 4`: an agreeing compared position scores `+1`, a disagreeing one
/// `-3`.
///
/// The defaults are provisional until measured on real libraries. Build one
/// with [`Default`] and set the fields to change. Every value is accepted.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub struct RegistrationParams {
    /// The score the best offset needs to be registered. Default 12: odds of
    /// `4^12` (about 17 million) to one that the mates share the template
    /// there, against about 130 offsets tried.
    pub min_score: u32,
    /// Another offset scoring this much, or a tandem copy at the overlap worth
    /// this much, makes the result ambiguous. Default 8: odds of `4^8` (about
    /// 65,000) to one.
    pub rival_score: u32,
    /// A base below this quality is not compared. Default Q20.
    pub min_base_quality: BaseQuality,
    /// How far from each alignment-implied offset the scored offsets reach,
    /// and the longest tandem-repeat unit the copy check sees. Default 64.
    pub max_shift: u32,
}

// r[impl mate_registration.ambiguity_rate]
impl Default for RegistrationParams {
    fn default() -> Self {
        Self {
            min_score: 12,
            rival_score: 8,
            min_base_quality: BaseQuality::from_byte(20),
            max_shift: 64,
        }
    }
}

/// What [`RecordStore::register_mates`] found.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum MateRegistration {
    /// The mates share template bases, and the bases support one offset.
    Registered(Registration),
    /// No offset scores, and the forward mate's clip-extended span ends
    /// before the reverse mate's begins: the reads cannot share a base.
    Apart,
    /// The bases support more than one offset: another offset scores at least
    /// `rival_score`, or the template holds a tandem copy at the overlap.
    Ambiguous,
    /// No offset scores, though an alignment-implied offset compares at least
    /// `min_score` positions: the alignments say the mates share enough bases
    /// to decide, but no offset's bases agree.
    Inconsistent,
    /// No offset scores, and the alignment-implied offsets compare fewer than
    /// `min_score` positions: too few ever to decide.
    TooShort,
    /// Not a pair this can register.
    Unpaired(UnpairedReason),
}

// r[impl mate_registration.unpaired]
/// Why two records are not a pair [`RecordStore::register_mates`] can
/// register.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum UnpairedReason {
    /// An index lies outside the store. An index from another store is a
    /// caller error; it lands here only when it falls outside this one.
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
    /// The mates face outward, which a fragment read inward from both ends
    /// cannot produce: the reverse mate lies wholly before the forward mate,
    /// or the offset the bases support makes `min_score` aligned bases of a
    /// mate read-through.
    Outward,
}

// r[impl mate_registration.pairs+2]
/// Two mates registered against each other: `reverse[k]` and
/// `forward[k + offset]` read the same template base.
///
/// It holds record indices and describes the store as it was when it was
/// computed: reordering or deduplicating the store invalidates it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Registration {
    forward: RecordIdx,
    reverse: RecordIdx,
    offset: i64,
    reverse_len: u32,
    /// The overlap in forward query coordinates; never empty.
    overlap: Range<u32>,
    /// The reverse index paired with `overlap.start`.
    reverse_start: u32,
    score: i64,
    compared: u32,
    mismatches: u32,
    low_quality_mismatches: u32,
}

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

    /// The offset's score: `+1` per agreeing and `-3` per disagreeing compared
    /// position.
    #[must_use]
    pub fn score(&self) -> i64 {
        self.score
    }

    /// Overlap positions where both bases are A/C/G/T and of sufficient
    /// quality.
    #[must_use]
    pub fn compared(&self) -> u32 {
        self.compared
    }

    /// Disagreements among the compared positions.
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

    fn overlap_len(&self) -> u32 {
        self.overlap.end.saturating_sub(self.overlap.start)
    }

    /// Every `(forward index, reverse index)` reading one template base, in
    /// forward order.
    pub fn pairs(&self) -> impl ExactSizeIterator<Item = (QPos, QPos)> + use<> {
        let reverse_end = self.reverse_start.saturating_add(self.overlap_len());
        self.overlap
            .clone()
            .zip(self.reverse_start..reverse_end)
            .map(|(f, r)| (QPos::new(f), QPos::new(r)))
    }

    /// The index in the other mate reading the same template base as `q` in
    /// `of`; `None` outside the overlap or when `of` is neither mate.
    #[must_use]
    pub fn partner(&self, of: RecordIdx, q: QPos) -> Option<QPos> {
        let (from, to) = if of == self.forward {
            (self.overlap.start, self.reverse_start)
        } else if of == self.reverse {
            (self.reverse_start, self.overlap.start)
        } else {
            return None;
        };
        let within = q.get().checked_sub(from)?;
        (within < self.overlap_len()).then(|| QPos::new(to.saturating_add(within)))
    }

    // r[impl mate_registration.read_through+2]
    /// The query range of `of` that reads template; the rest of the read is
    /// read-through into the adapter (after the range for the forward mate,
    /// before it for the reverse mate). `None` when `of` is neither mate.
    ///
    /// This presumes each stored SEQ reaches the base the sequencer read
    /// first. A read trimmed at its 5' end before alignment gets a range that
    /// is too short: the other mate's bases beyond the trimmed end count as
    /// read-through.
    #[must_use]
    pub fn template(&self, of: RecordIdx) -> Option<Range<QPos>> {
        if of == self.forward {
            Some(QPos::ZERO..QPos::new(self.overlap.end))
        } else if of == self.reverse {
            Some(QPos::new(self.reverse_start)..QPos::new(self.reverse_len))
        } else {
            None
        }
    }
}

impl<U> RecordStore<U> {
    // r[impl mate_registration.symmetric]
    // r[impl mate_registration.limits+2]
    /// Register mates `a` and `b` against each other; the order of the two
    /// does not matter. See [`MateRegistration`] for the outcomes,
    /// [`RegistrationParams`] for the evidence asked for, and
    /// `docs/spec/3-mate_registration.md` for the rules.
    ///
    /// Two classes of pair are beyond it. A true offset farther than
    /// `max_shift` from every alignment-implied one, or one at which the mates
    /// share no base, is never weighed: a tract-length difference of a tandem
    /// repeat whose unit exceeds `max_shift` is one. A true offset scoring
    /// below `rival_score` (a few shared bases, or errors among them) does not
    /// stop another from being registered. Either may leave the pair
    /// registered at a wrong offset, usually one the alignments imply.
    #[must_use]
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

/// A clip-extended alignment span, both ends inclusive.
#[derive(Debug, Clone, Copy)]
struct Span {
    first: i64,
    last: i64,
}

/// One mate, as registration reads it.
struct Mate<'s> {
    idx: RecordIdx,
    cigar: &'s [CigarOp],
    /// `reference - query` of each aligned block, deduplicated: the
    /// diagonal on which the block lies.
    diagonals: SmallVec<i64, 8>,
    span: Span,
}

impl<'s> Mate<'s> {
    fn new<U>(rec: &RecordRef<'s, U>, diagonals: SmallVec<i64, 8>) -> Self {
        Self {
            idx: rec.idx(),
            cigar: rec.cigar(),
            diagonals,
            span: Span {
                first: rec.pos.as_i64().saturating_sub(i64::from(rec.leading_soft_clip)),
                last: rec.end_pos.as_i64().saturating_add(i64::from(rec.trailing_soft_clip)),
            },
        }
    }

    /// How many query indices in `within` the CIGAR aligns (M/=/X).
    fn aligned_in(&self, within: Range<i64>) -> i64 {
        let mut query = 0i64;
        let mut aligned = 0i64;
        for op in self.cigar.iter().filter(|op| op.consumes_query()) {
            let end = query.saturating_add(i64::from(op.len()));
            if is_aligned(op.op_type()) {
                let shared = end.min(within.end).saturating_sub(query.max(within.start));
                aligned = aligned.saturating_add(shared.max(0));
            }
            query = end;
        }
        aligned
    }
}

fn is_aligned(op: CigarOpType) -> bool {
    matches!(op, CigarOpType::Match | CigarOpType::SeqMatch | CigarOpType::SeqMismatch)
}

// r[impl mate_registration.candidates+2]
/// The diagonals of `cigar`'s aligned blocks, for an alignment starting at
/// `pos`.
fn diagonals(pos: i64, cigar: &[CigarOp]) -> SmallVec<i64, 8> {
    let (mut reference, mut query) = (pos, 0i64);
    let mut out = SmallVec::new();
    for op in cigar {
        let len = i64::from(op.len());
        let diagonal = reference.saturating_sub(query);
        if is_aligned(op.op_type()) && len > 0 && !out.contains(&diagonal) {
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

/// A read position as scoring sees it: A, C, G and T at compared quality are
/// 0 to 3, anything else is [`NOT_COMPARED`].
type Code = u8;
const NOT_COMPARED: Code = 4;

fn codes(
    seq: &[IupacBase],
    qual: &[BaseQuality],
    min_quality: BaseQuality,
) -> SmallVec<Code, INLINE_READ> {
    seq.iter()
        .zip(qual)
        .map(|(b, &q)| match *b {
            _ if !compared_quality(q, min_quality) => NOT_COMPARED,
            IupacBase::A => 0,
            IupacBase::C => 1,
            IupacBase::G => 2,
            IupacBase::T => 3,
            _ => NOT_COMPARED,
        })
        .collect()
}

/// Whether a base of quality `q` is good enough to compare. A read without
/// qualities (`QUAL` `*`, every byte 0xFF) has no base below the threshold.
fn compared_quality(q: BaseQuality, min_quality: BaseQuality) -> bool {
    q.get().is_none_or(|q| q >= min_quality.as_byte())
}

fn is_acgt(b: IupacBase) -> bool {
    matches!(b, IupacBase::A | IupacBase::C | IupacBase::G | IupacBase::T)
}

/// One offset's evidence.
#[derive(Debug, Default, Clone, Copy)]
struct Score {
    score: i64,
    compared: u32,
    mismatches: u32,
}

/// The best offset of a scan, and the highest score among the others
/// (`i64::MIN` when no other reached the scan's floor).
struct Scan {
    best: i64,
    best_score: Score,
    runner_up: i64,
}

/// Two records that passed the preconditions, forward mate first.
struct Pair<'s> {
    forward: Mate<'s>,
    reverse: Mate<'s>,
    forward_seq: &'s [IupacBase],
    reverse_seq: &'s [IupacBase],
    forward_qual: &'s [BaseQuality],
    reverse_qual: &'s [BaseQuality],
    f: SmallVec<Code, INLINE_READ>,
    r: SmallVec<Code, INLINE_READ>,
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
            f: codes(forward.seq(), forward.qual(), min_quality),
            r: codes(reverse.seq(), reverse.qual(), min_quality),
            forward_seq: forward.seq(),
            reverse_seq: reverse.seq(),
            forward_qual: forward.qual(),
            reverse_qual: reverse.qual(),
            forward: Mate::new(&forward, forward_diagonals),
            reverse: Mate::new(&reverse, reverse_diagonals),
        })
    }

    fn forward_len(&self) -> i64 {
        i64::try_from(self.f.len()).unwrap_or(i64::MAX)
    }

    fn reverse_len(&self) -> i64 {
        i64::try_from(self.r.len()).unwrap_or(i64::MAX)
    }

    // r[impl mate_registration.offset]
    /// The overlap at offset `d` in forward coordinates, `None` when empty.
    fn overlap(&self, d: i64) -> Option<Range<i64>> {
        let start = d.max(0);
        let end = self.forward_len().min(d.saturating_add(self.reverse_len()));
        (start < end).then_some(start..end)
    }

    /// The offsets the alignments imply, sorted and deduplicated.
    fn implied(&self) -> SmallVec<i64, 16> {
        let mut out: SmallVec<i64, 16> = self
            .forward
            .diagonals
            .iter()
            .flat_map(|f| self.reverse.diagonals.iter().map(move |r| r.saturating_sub(*f)))
            .collect();
        out.sort_unstable();
        out.dedup();
        out
    }

    fn register(&self, params: &RegistrationParams) -> MateRegistration {
        let implied = self.implied();
        let min_score = i64::from(params.min_score);
        let rival = i64::from(params.rival_score);
        // r[impl mate_registration.best+2]
        let Some(scan) = self.scan(&implied, i64::from(params.max_shift), min_score.min(rival))
        else {
            return self.no_fit(&implied, min_score);
        };
        let Some(overlap) = self.overlap(scan.best) else {
            return self.no_fit(&implied, min_score);
        };
        if scan.best_score.score < min_score {
            return self.no_fit(&implied, min_score);
        }
        // r[impl mate_registration.ambiguity+2]
        if scan.runner_up >= rival {
            return MateRegistration::Ambiguous;
        }
        // r[impl mate_registration.periodic+3]
        if self.template(scan.best).holds_copy(&overlap, params.max_shift, rival) {
            return MateRegistration::Ambiguous;
        }
        // r[impl mate_registration.outward]
        let forward_through =
            self.forward.aligned_in(scan.best.saturating_add(self.reverse_len())..i64::MAX);
        let reverse_through = self.reverse.aligned_in(0..scan.best.saturating_neg());
        if forward_through.max(reverse_through) >= min_score {
            return MateRegistration::Unpaired(UnpairedReason::Outward);
        }
        // r[impl mate_registration.registered]
        match self.registration(scan.best, scan.best_score, overlap, params.min_base_quality) {
            Some(registration) => MateRegistration::Registered(registration),
            None => self.no_fit(&implied, min_score),
        }
    }

    // r[impl mate_registration.candidates+2]
    /// Score every offset within `max_shift` of an implied one, once each.
    /// Offsets that cannot reach `floor` are dropped early: with `floor` at
    /// most `min_score` and `rival_score` they can be neither registered nor
    /// a rival. `None` when no offset reached `floor`.
    fn scan(&self, implied: &[i64], max_shift: i64, floor: i64) -> Option<Scan> {
        let lowest = 1i64.saturating_sub(self.reverse_len());
        let highest = self.forward_len().saturating_sub(1);
        let mut found: Option<Scan> = None;
        let mut next = lowest;
        for &c in implied {
            let from = c.saturating_sub(max_shift).max(next);
            let to = c.saturating_add(max_shift).min(highest);
            if from > to {
                continue;
            }
            next = to.saturating_add(1);
            for d in from..=to {
                let Some(score) = self.score(d, floor) else { continue };
                found = Some(match found {
                    None => Scan { best: d, best_score: score, runner_up: i64::MIN },
                    Some(s) if score.score > s.best_score.score => {
                        Scan { best: d, best_score: score, runner_up: s.best_score.score }
                    }
                    Some(s) => Scan { runner_up: s.runner_up.max(score.score), ..s },
                });
            }
        }
        found
    }

    // r[impl mate_registration.scoring+2]
    // r[impl mate_registration.cost+2]
    /// The score of offset `d`; `None` when its overlap is empty or once its
    /// score can no longer reach `floor`.
    #[expect(
        clippy::arithmetic_side_effects,
        reason = "counts and scores are bounded by the overlap's length, far below i64::MAX"
    )]
    fn score(&self, d: i64, floor: i64) -> Option<Score> {
        let overlap = self.overlap(d)?;
        let start = usize::try_from(overlap.start).ok()?;
        let n = usize::try_from(overlap.end - overlap.start).ok()?;
        let reverse_start = usize::try_from(overlap.start - d).ok()?;
        let forward = self.f.get(start..)?.get(..n)?;
        let reverse = self.r.get(reverse_start..)?.get(..n)?;
        let mut out = Score::default();
        let mut left = i64::try_from(n).ok()?;
        for (&a, &b) in forward.iter().zip(reverse) {
            let compared = (a != NOT_COMPARED) & (b != NOT_COMPARED);
            let differ = compared & (a != b);
            out.compared += u32::from(compared);
            out.mismatches += u32::from(differ);
            out.score += i64::from(compared) - 4 * i64::from(differ);
            left -= 1;
            if out.score + left < floor {
                return None;
            }
        }
        Some(out)
    }

    fn registration(
        &self,
        offset: i64,
        score: Score,
        overlap: Range<i64>,
        min_quality: BaseQuality,
    ) -> Option<Registration> {
        let reverse_start = overlap.start.checked_sub(offset)?;
        let forward = self.forward_seq.iter().zip(self.forward_qual);
        let reverse = self.reverse_seq.iter().zip(self.reverse_qual);
        let n = usize::try_from(overlap.end.checked_sub(overlap.start)?).ok()?;
        let poor = |q: &BaseQuality| !compared_quality(*q, min_quality);
        let low_quality_mismatches = forward
            .skip(usize::try_from(overlap.start).ok()?)
            .zip(reverse.skip(usize::try_from(reverse_start).ok()?))
            .take(n)
            .filter(|((a, qa), (b, qb))| {
                is_acgt(**a) && is_acgt(**b) && a != b && (poor(qa) || poor(qb))
            })
            .count();
        Some(Registration {
            forward: self.forward.idx,
            reverse: self.reverse.idx,
            offset,
            reverse_len: u32::try_from(self.r.len()).ok()?,
            reverse_start: u32::try_from(reverse_start).ok()?,
            overlap: u32::try_from(overlap.start).ok()?..u32::try_from(overlap.end).ok()?,
            score: score.score,
            compared: score.compared,
            mismatches: score.mismatches,
            low_quality_mismatches: u32::try_from(low_quality_mismatches).ok()?,
        })
    }

    /// The template at offset `d`: at each forward coordinate from `min(0, d)`
    /// on, the compared bases the mates read there, one bit each.
    fn template(&self, d: i64) -> Template {
        let start = d.min(0);
        let end = self.forward_len().max(d.saturating_add(self.reverse_len()));
        let bit = |code: Option<&Code>| match code {
            Some(&c) if c != NOT_COMPARED => 1u8 << c,
            _ => 0,
        };
        let sets = (start..end)
            .map(|j| {
                let forward = usize::try_from(j).ok().and_then(|j| self.f.get(j));
                let reverse = j
                    .checked_sub(d)
                    .and_then(|k| usize::try_from(k).ok())
                    .and_then(|k| self.r.get(k));
                bit(forward) | bit(reverse)
            })
            .collect();
        Template { start, sets }
    }

    // r[impl mate_registration.no_fit+2]
    fn no_fit(&self, implied: &[i64], min_score: i64) -> MateRegistration {
        if self.forward.span.last < self.reverse.span.first {
            return MateRegistration::Apart;
        }
        if self.reverse.span.last < self.forward.span.first {
            return MateRegistration::Unpaired(UnpairedReason::Outward);
        }
        let enough = implied
            .iter()
            .any(|&d| self.score(d, i64::MIN).is_some_and(|s| i64::from(s.compared) >= min_score));
        if enough { MateRegistration::Inconsistent } else { MateRegistration::TooShort }
    }
}

/// The template a registration implies, as sets of compared bases: bit `c` of
/// a set is base code `c`, an empty set a position no mate compares.
struct Template {
    /// The forward coordinate of `sets[0]`.
    start: i64,
    sets: SmallVec<u8, { 2 * INLINE_READ }>,
}

/// Comparisons of template positions with the positions one period on.
#[derive(Debug, Default, Clone, Copy)]
struct Tally {
    score: i64,
    known: i64,
    disagreements: i64,
}

#[expect(clippy::arithmetic_side_effects, reason = "bounded by the template's length")]
impl Tally {
    fn plus(self, o: Self) -> Self {
        Self {
            score: self.score + o.score,
            known: self.known + o.known,
            disagreements: self.disagreements + o.disagreements,
        }
    }

    fn minus(self, o: Self) -> Self {
        Self {
            score: self.score - o.score,
            known: self.known - o.known,
            disagreements: self.disagreements - o.disagreements,
        }
    }
}

impl Template {
    fn set(&self, i: i64) -> u8 {
        i.checked_sub(self.start)
            .and_then(|k| usize::try_from(k).ok())
            .and_then(|k| self.sets.get(k).copied())
            .unwrap_or(0)
    }

    /// Position `i` against position `i + p`.
    fn compare(&self, i: i64, p: i64) -> Tally {
        let (a, b) = (self.set(i), self.set(i.saturating_add(p)));
        if a == 0 || b == 0 {
            Tally::default()
        } else if a & b != 0 {
            Tally { score: 1, known: 1, disagreements: 0 }
        } else {
            Tally { score: -3, known: 1, disagreements: 1 }
        }
    }

    fn end(&self) -> i64 {
        self.start.saturating_add(i64::try_from(self.sets.len()).unwrap_or(i64::MAX))
    }

    // r[impl mate_registration.periodic+3]
    /// Whether, for some period `p` in `1..=max_shift`, a window of
    /// `max(L - p, p)` comparisons holding every comparison within the
    /// overlap scores at least `min(rival, its known comparisons)`.
    fn holds_copy(&self, overlap: &Range<i64>, max_shift: u32, rival: i64) -> bool {
        // A period as long as the template leaves no comparison inside it.
        let longest = i64::from(max_shift).min(self.end().saturating_sub(self.start));
        (1..=longest).any(|p| self.copy_at(overlap, p, rival))
    }

    // r[impl mate_registration.cost+2]
    /// Whether some window of period `p` passes; windows slide one comparison
    /// at a time. The comparisons every window holds (the core) are tallied
    /// first, and the period is dropped once the core has a disagreement and
    /// cannot reach `rival` even if every other comparison of a window agreed.
    #[expect(clippy::arithmetic_side_effects, reason = "bounded by the template's length")]
    fn copy_at(&self, overlap: &Range<i64>, p: i64, rival: i64) -> bool {
        let len = overlap.end - overlap.start;
        let n = (len - p).max(p);
        let first = (overlap.end - p - n).max(self.start);
        let last = overlap.start.min(self.end() - p - n);
        if first > last {
            return false;
        }
        // Empty when the windows share no comparison (an overlap no longer
        // than the period).
        let (core_start, core_end) = (last.min(first + n), first + n);
        let outside = n - (core_end - core_start);
        let mut core = Tally::default();
        for i in core_start..core_end {
            core = core.plus(self.compare(i, p));
            if core.disagreements > 0 && core.score + (core_end - 1 - i) + outside < rival {
                return false;
            }
        }
        let passes = |t: Tally| t.score >= rival.min(t.known);
        let mut window = (first..core_start).fold(core, |t, i| t.plus(self.compare(i, p)));
        if passes(window) {
            return true;
        }
        for a in first + 1..=last {
            window = window.minus(self.compare(a - 1, p)).plus(self.compare(a + n - 1, p));
            if passes(window) {
                return true;
            }
        }
        false
    }
}

#[cfg(test)]
mod tests;
