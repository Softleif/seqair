//! Registering the two mates of a read pair against each other in read space:
//! [`RecordStore::register_mate`] and the [`MateRegistration`] it returns.
//!
//! Both mates are stored in reference orientation and read one molecule, so
//! one integer offset `d` relates them: `reverse[k]` and `forward[k + d]` are
//! the same template base. The alignments only propose offsets; the bases
//! decide. Every offset within `max_shift` of a proposed one gets one score, a
//! log likelihood ratio in units of `log 4` (`+1` per agreeing compared
//! position, `-3` per disagreeing one). Two offsets are compared like for
//! like: the *lead* of one over another is their difference of scores over
//! the positions both pair at which either disagrees, and the best offset
//! refutes another it leads by `max(min_score, 4)`. The best offset is
//! registered when it reaches `min_score`, no other offset ties it, none
//! reaches `rival_score` unrefuted, it is implied by the alignments or the
//! bases contradict or it refutes every implied offset, and the template it
//! implies holds no tandem copy at the overlap with fewer disagreements than a
//! refutation needs. A lead counts no free agreement: inside a tandem repeat an
//! offset a unit off agrees wherever the best one does, so only a flank, a
//! diverged copy or errors refute it. The last two checks are there because
//! the bases can exclude an offset only through disagreements at the positions
//! it pairs: an offset that pairs few positions is never excluded, the aligner
//! may be wrong by whole units, and the repeat itself, or the alignments, are
//! the only witness. See `docs/spec/3-mate_registration.md`, which also states
//! the three classes of pair this cannot decide.

use super::cigar::{CigarOp, CigarOpType};
use super::record_idx::{RecordIdx, RecordRef};
use super::record_store::RecordStore;
use seqair_types::{BaseQuality, IupacBase, QPos, SmallVec};
use std::ops::Range;

// r[impl mate_registration.cost+5]
/// Reads of up to this many bases are registered without a heap allocation.
const INLINE_READ: usize = 300;

// r[impl mate_registration.params+2]
/// How much evidence [`RecordStore::register_mate`] asks for, in score units
/// of `log 4`: an agreeing compared position scores `+1`, a disagreeing one
/// `-3`.
///
/// The defaults are provisional until measured on real libraries. Build one
/// with [`Default`] and set the fields to change. Every value is accepted.
///
/// ```
/// use seqair::bam::RegistrationParams;
///
/// let mut params = RegistrationParams::default();
/// params.max_shift = 150; // reach tract-length differences of units up to 150
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub struct RegistrationParams {
    /// The score the best offset needs to be registered. Default 12: odds of
    /// `4^12` (about 17 million) to one that the mates share the template
    /// there, against about 130 offsets tried.
    ///
    /// It is also how many aligned read-through bases (at least one) make
    /// the pair [`MateRegistration::Outward`], and the lead (at least 4, one
    /// disagreement against an agreement) by which the best offset refutes
    /// another.
    pub min_score: u32,
    // r[impl mate_registration.ambiguity_rate]
    /// Another offset scoring this much that the best one does not refute, or
    /// a tandem copy at the overlap worth this much (or a whole copy without a
    /// disagreement) that the overlap does not refute, makes the result
    /// ambiguous; so does another offset scoring as much as the best one.
    /// Default 8: odds of `4^8` (about 65,000) to one, which keeps short
    /// overlaps in unique sequence from being ambiguous by chance.
    pub rival_score: u32,
    /// A base below this quality is not compared. Default Q20.
    pub min_base_quality: BaseQuality,
    /// How far from each alignment-implied offset the scored offsets reach,
    /// and the longest tandem-repeat unit the copy check sees. Default 64.
    pub max_shift: u32,
}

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

/// What [`RecordStore::register_mate`] found.
///
/// Exhaustive on purpose: a caller decides per outcome what becomes of the
/// pair, so a new outcome has to fail its `match` rather than fall into a
/// wildcard.
///
/// Two mates that both end inside a `CA` repeat are `Ambiguous`. The
/// alignments place them at offset 20, but at offset 18, one unit away, the
/// same repeat bases pair up and agree just as well, so the bases cannot tell
/// the two offsets apart.
///
/// ```
/// use seqair::bam::{MateRegistration, RegistrationParams};
///
/// # use seqair::bam::{RecordIdx, RecordStore};
/// # use seqair::sam::SamStreamReader;
/// # fn load(sam: &str) -> Result<(RecordStore, Vec<RecordIdx>), Box<dyn std::error::Error>> {
/// #     let mut reader = SamStreamReader::new(sam.as_bytes())?;
/// #     let header = reader.header().clone();
/// #     let mut store = RecordStore::new();
/// #     let mut mates = Vec::new();
/// #     for record in reader.records() {
/// #         mates.extend(store.push_raw(record?.as_payload(), &header, &mut ())?);
/// #     }
/// #     Ok((store, mates))
/// # }
/// let template = format!("GATTCGCTAG{}TGCGATCAGT", "CA".repeat(20));
/// let sam = format!(
///     "@SQ\tSN:chr1\tLN:1000\n\
///      frag\t99\tchr1\t101\t60\t40M\t=\t121\t60\t{}\t*\n\
///      frag\t147\tchr1\t121\t60\t40M\t=\t101\t-60\t{}\t*\n",
///     &template[..40],
///     &template[20..],
/// );
/// let (mut store, mates) = load(&sam)?;
/// assert_eq!(store.link_mates().pairs, 1);
/// let outcome = store.register_mate(mates[0], &RegistrationParams::default());
/// assert_eq!(outcome, MateRegistration::Ambiguous);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum MateRegistration {
    /// The best offset reaches `min_score`, scores more than any other,
    /// refutes every other that reaches `rival_score`, is implied by the
    /// alignments or every implied offset is contradicted or refuted, implies
    /// a template without a tandem copy at the overlap, and does not make the
    /// mates face outward.
    Registered(Registration),
    /// No offset reaches `min_score`, and the forward mate's clip-extended
    /// span ends before the reverse mate's begins: the reads cannot share a
    /// base.
    Apart,
    /// The bases support more than one offset: another offset scores as much
    /// as the best one, or at least `rival_score` without the best refuting
    /// it, or the best offset is not one the alignments imply and an implied
    /// one stands that the bases neither contradict nor refute, or the
    /// template holds a tandem copy at the overlap.
    Ambiguous,
    /// No offset reaches `min_score`, though an alignment-implied offset
    /// compares at least `min_score` positions: the alignments say the mates
    /// share enough bases to decide, but no offset's bases agree.
    Inconsistent,
    /// No offset reaches `min_score`, and the alignment-implied offsets
    /// compare fewer than `min_score` positions: too few ever to decide.
    TooShort,
    /// The mates face outward, which a fragment read inward from both ends
    /// cannot produce: the reverse mate lies wholly before the forward mate,
    /// or the offset the bases support makes `min_score` (at least one)
    /// aligned bases of a mate read-through. This presumes read-through is
    /// soft-clipped or trimmed: an end-to-end aligner that aligns adapter
    /// bases lands short fragments here.
    Outward,
    /// A precondition failed: not a pair this can register.
    Unpaired(UnpairedReason),
}

// r[impl mate_registration.unpaired+2]
/// Why [`RecordStore::register_mate`] cannot register a record against its
/// mate: a failed precondition. Mates that face outward are
/// [`MateRegistration::Outward`], not a reason here.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum UnpairedReason {
    /// The index lies outside the store. An index from another store is a
    /// caller error; it lands here only when it falls outside this one.
    MissingRecord,
    /// The store links no mate to the record: it has none there, or
    /// [`RecordStore::link_mates`] has not run since the store was sorted or
    /// deduplicated.
    NoLinkedMate,
    /// Both mates are on the same strand.
    SameStrand,
    /// A record is hard-clipped, so its stored sequence does not reach the
    /// read's end.
    HardClipped,
    /// A record stores no sequence.
    NoSequence,
    /// A record's CIGAR has no aligned base, so nothing proposes an offset.
    NoAlignedBlock,
}

// r[impl mate_registration.pairs+3]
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
    compared: u32,
    mismatches: u32,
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
    #[expect(clippy::arithmetic_side_effects, reason = "two u32 counts cannot overflow i64")]
    pub fn score(&self) -> i64 {
        i64::from(self.compared) - 4 * i64::from(self.mismatches)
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
    ///
    /// A 24-base fragment read 30 bases from each end: each read runs 6 bases
    /// into the adapter, which the aligner soft-clipped. Stored in reference
    /// orientation, the forward mate ends in its adapter and the reverse mate
    /// starts in its own, so the offset is negative.
    ///
    /// ```
    /// use seqair::bam::{MateRegistration, RegistrationParams};
    ///
    /// # use seqair::bam::{RecordIdx, RecordStore};
    /// # use seqair::sam::SamStreamReader;
    /// # fn load(sam: &str) -> Result<(RecordStore, Vec<RecordIdx>), Box<dyn std::error::Error>> {
    /// #     let mut reader = SamStreamReader::new(sam.as_bytes())?;
    /// #     let header = reader.header().clone();
    /// #     let mut store = RecordStore::new();
    /// #     let mut mates = Vec::new();
    /// #     for record in reader.records() {
    /// #         mates.extend(store.push_raw(record?.as_payload(), &header, &mut ())?);
    /// #     }
    /// #     Ok((store, mates))
    /// # }
    /// let fragment = "GGCCCAGTGTGAATCGCTTAAGGG";
    /// let forward = format!("{fragment}AGATCG");
    /// let reverse = format!("CGATCT{fragment}");
    /// let sam = format!(
    ///     "@SQ\tSN:chr1\tLN:1000\n\
    ///      frag\t99\tchr1\t101\t60\t24M6S\t=\t101\t24\t{forward}\t*\n\
    ///      frag\t147\tchr1\t101\t60\t6S24M\t=\t101\t-24\t{reverse}\t*\n"
    /// );
    /// let (mut store, mates) = load(&sam)?;
    /// assert_eq!(store.link_mates().pairs, 1);
    /// let MateRegistration::Registered(registration) =
    ///     store.register_mate(mates[0], &RegistrationParams::default())
    /// else {
    ///     return Err("not registered".into());
    /// };
    /// assert_eq!(registration.offset(), -6);
    /// let range = |of| registration.template(of).map(|r| r.start.get()..r.end.get());
    /// assert_eq!(range(registration.forward()), Some(0..24));
    /// assert_eq!(range(registration.reverse()), Some(6..30));
    /// assert_eq!((&forward[24..], &reverse[..6]), ("AGATCG", "CGATCT"));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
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
    // r[impl mate_registration.symmetric+1]
    // r[impl mate_registration.limits+7]
    /// Register record `of` against its mate, the record
    /// [`RecordStore::link_mates`] linked to it; either mate gives the same
    /// result. See [`MateRegistration`] for the outcomes,
    /// [`RegistrationParams`] for the evidence asked for, and
    /// `docs/spec/3-mate_registration.md` for the rules.
    ///
    /// Every stored base, soft clips included, is compared as template: trim
    /// or mask to `N` non-template 5' bases (inline UMIs, spacers) first.
    ///
    /// Three classes of pair are beyond it. A true offset farther than
    /// `max_shift` from every alignment-implied one, or one at which the mates
    /// share no base, is never weighed: a tract-length difference of a tandem
    /// repeat whose unit exceeds `max_shift` is one. A true offset scoring
    /// below `rival_score` (a few shared bases, or errors among them) does not
    /// stop another from being registered, unless the alignments imply it,
    /// the bases do not contradict it and no other implied offset is the best;
    /// nor does one the best offset refutes, which over reads without errors
    /// takes base errors at `max(min_score, 4) / 4` positions or more.
    /// The tandem-copy check needs about two periods of template around the
    /// overlap, so a repeat of two or three copies is invisible to it; there
    /// the alignments are the only witness. It checks periods up to
    /// `max_shift` only, so with a unit above `max_shift / 2` a molecule two
    /// copies off the alignments can register the implied offset or one
    /// between it and the truth. In a repeat, identical errors in both mates
    /// that line up a whole number of units off can refute the truth. An
    /// insertion or deletion error in one mate inside the overlap leaves no
    /// single true offset: when the part past it is short, the rest's offset
    /// is registered with that part paired one off, and
    /// [`Registration::mismatches`] and [`Registration::score`] are what to
    /// judge it by.
    ///
    /// # Example
    ///
    /// A 44-base molecule read 32 bases from each end. Both mates are stored
    /// in reference orientation, so each read is a slice of the template, and
    /// the last 20 bases of the forward read are the first 20 of the reverse.
    ///
    /// ```
    /// use seqair::bam::{MateRegistration, RecordStore, RegistrationParams};
    /// use seqair::sam::SamStreamReader;
    ///
    /// let template = "GCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTT";
    /// let sam = format!(
    ///     "@SQ\tSN:chr1\tLN:1000\n\
    ///      frag\t99\tchr1\t101\t60\t32M\t=\t113\t44\t{}\t*\n\
    ///      frag\t147\tchr1\t113\t60\t32M\t=\t101\t-44\t{}\t*\n",
    ///     &template[..32],
    ///     &template[12..],
    /// );
    /// let mut reader = SamStreamReader::new(sam.as_bytes())?;
    /// let header = reader.header().clone();
    /// let mut store = RecordStore::new();
    /// let mut mates = Vec::new();
    /// for record in reader.records() {
    ///     mates.extend(store.push_raw(record?.as_payload(), &header, &mut ())?);
    /// }
    /// // Registration reads the mate links, so they must be built first.
    /// assert_eq!(store.link_mates().pairs, 1);
    ///
    /// let params = RegistrationParams::default();
    /// let registration = match store.register_mate(mates[0], &params) {
    ///     // One offset fits: merge the overlap the registration describes.
    ///     MateRegistration::Registered(registration) => Some(registration),
    ///     // The bases fit a second offset as well: keep the mates as two reads.
    ///     MateRegistration::Ambiguous => None,
    ///     // The reads cannot share a base: there is no overlap to merge.
    ///     MateRegistration::Apart => None,
    ///     // The alignments say the mates overlap, but no offset's bases agree.
    ///     MateRegistration::Inconsistent => None,
    ///     // Too few shared bases ever to decide: keep the mates as two reads.
    ///     MateRegistration::TooShort => None,
    ///     // The mates face outward, which a fragment read inward cannot produce.
    ///     MateRegistration::Outward => None,
    ///     // Not a pair registration can handle; the reason says why.
    ///     MateRegistration::Unpaired(_reason) => None,
    /// };
    /// let registration = registration.ok_or("not registered")?;
    ///
    /// // `reverse[k]` and `forward[k + 12]` read the same template base.
    /// assert_eq!(registration.offset(), 12);
    /// let overlap = registration.overlap();
    /// assert_eq!((overlap.start.get(), overlap.end.get()), (12, 32));
    /// let pairs: Vec<_> = registration.pairs().map(|(f, r)| (f.get(), r.get())).collect();
    /// assert_eq!((pairs.first(), pairs.last()), (Some(&(12, 0)), Some(&(31, 19))));
    /// let (forward, reverse) = (registration.forward(), registration.reverse());
    /// assert!(registration.pairs().all(|(f, r)| {
    ///     registration.partner(forward, f) == Some(r) && registration.partner(reverse, r) == Some(f)
    /// }));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    #[must_use]
    pub fn register_mate(&self, of: RecordIdx, params: &RegistrationParams) -> MateRegistration {
        match Pair::new(self, of, params.min_base_quality) {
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

/// Bits in a word of a packed read or template.
const WORD: i64 = 64;
/// Words of a packed read of up to [`INLINE_READ`] bases.
const READ_WORDS: usize = INLINE_READ.div_ceil(64);
/// Words of a packed template of two such reads.
const TEMPLATE_WORDS: usize = (2 * INLINE_READ).div_ceil(64);

/// A read as bitplanes, position `i` at bit `i % 64` of word `i / 64`: the
/// two bits of its base code (A 0, C 1, G 2, T 3) and whether it is compared
/// (A, C, G or T at compared quality). The planes of a word sit together, so
/// one index finds all three.
struct PackedRead {
    /// `[lo, hi, known]` per word.
    words: SmallVec<[u64; 3], READ_WORDS>,
    /// The stored read's `seq_len`, which `seq` and `qual` are as long as.
    len: u32,
}

impl PackedRead {
    fn new(seq: &[IupacBase], qual: &[BaseQuality], len: u32, min_quality: BaseQuality) -> Self {
        let mut out = Self { words: SmallVec::new(), len };
        for (bases, quals) in seq.chunks(64).zip(qual.chunks(64)) {
            let (mut lo, mut hi, mut known) = (0u64, 0u64, 0u64);
            for (bit, (b, &q)) in bases.iter().zip(quals).enumerate() {
                // The BAM code is one-hot for A, C, G and T, its bit index the
                // base code.
                let nibble = b.code();
                let compared = nibble.is_power_of_two() & compared_quality(q, min_quality);
                let code = u64::from(nibble.trailing_zeros() & 3);
                let known_bit = u64::from(compared);
                lo |= (code & known_bit) << bit;
                hi |= (code >> 1 & known_bit) << bit;
                known |= known_bit << bit;
            }
            out.words.push([lo, hi, known]);
        }
        out
    }

    /// The positions from `x` on, as one word per plane: `(lo, hi, known)`.
    fn at(&self, x: i64) -> (u64, u64, u64) {
        let [lo, hi, known] = bits_at(&self.words, x);
        (lo, hi, known)
    }
}

/// 64 bits of each plane of `words` from bit `x` on; bits outside `words`
/// are 0.
fn bits_at<const K: usize>(words: &[[u64; K]], x: i64) -> [u64; K] {
    let word =
        |w: i64| usize::try_from(w).ok().and_then(|w| words.get(w)).copied().unwrap_or([0; K]);
    let (w, shift) = (x.div_euclid(WORD), x.rem_euclid(WORD));
    let Ok(shift) = u32::try_from(shift) else { return [0; K] };
    let mut out = word(w);
    if shift > 0 {
        for (o, h) in out.iter_mut().zip(word(w.saturating_add(1))) {
            *o = *o >> shift | h << u64::BITS.wrapping_sub(shift);
        }
    }
    out
}

/// The lowest `n` bits set, `n` clamped to `0..=64`.
fn low_bits(n: i64) -> u64 {
    match u32::try_from(n) {
        Ok(n) if n < u64::BITS => (1u64 << n).wrapping_sub(1),
        Ok(_) => u64::MAX,
        Err(_) if n > 0 => u64::MAX,
        Err(_) => 0,
    }
}

/// The positions of one base among a word of packed positions.
fn base_mask((lo, hi, known): (u64, u64, u64), code: u8) -> u64 {
    let lo = if code & 1 == 1 { lo } else { !lo };
    let hi = if code & 2 == 2 { hi } else { !hi };
    known & lo & hi
}

/// Whether a base of quality `q` is good enough to compare. A read without
/// qualities (`QUAL` `*`, every byte 0xFF) has no base below the threshold.
fn compared_quality(q: BaseQuality, min_quality: BaseQuality) -> bool {
    q.get().is_none_or(|q| q >= min_quality.as_byte())
}

/// One offset's evidence, and the overlap it was scored over.
#[derive(Debug, Default, Clone, Copy)]
struct Score {
    score: i64,
    compared: u32,
    mismatches: u32,
    overlap: Overlap,
}

/// A non-empty overlap: forward query indices `start..end`, the first paired
/// with reverse index `reverse_start`.
#[derive(Debug, Default, Clone, Copy)]
struct Overlap {
    start: u32,
    end: u32,
    reverse_start: u32,
}

impl Overlap {
    fn range(self) -> Range<i64> {
        i64::from(self.start)..i64::from(self.end)
    }
}

/// The best offset of a scan, and the highest score among the others
/// (`i64::MIN` when no other reached the scan's floor).
struct Scan {
    best: i64,
    best_score: Score,
    runner_up: i64,
    /// The first offsets that reached the scan's floor with their scores, and
    /// how many did: all of them while that is at most [`RECALLED`].
    reached: [(i64, Score); RECALLED],
    reached_count: usize,
}

/// How many offsets reaching its floor a scan remembers, so that the rival
/// check neither rescores them nor, unless more did, rescans.
const RECALLED: usize = 8;

/// Two records that passed the preconditions, forward mate first.
struct Pair<'s> {
    forward: Mate<'s>,
    reverse: Mate<'s>,
    f: PackedRead,
    r: PackedRead,
}

impl<'s> Pair<'s> {
    // r[impl mate_registration.unpaired+2]
    fn new<U>(
        store: &'s RecordStore<U>,
        of: RecordIdx,
        min_quality: BaseQuality,
    ) -> Result<Self, UnpairedReason> {
        let ra = store.record(of).ok_or(UnpairedReason::MissingRecord)?;
        // Sorting and deduplicating clear the links, so a linked mate is stored.
        let rb = ra.mate_idx().and_then(|b| store.record(b)).ok_or(UnpairedReason::NoLinkedMate)?;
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
            f: PackedRead::new(forward.seq(), forward.qual(), forward.seq_len, min_quality),
            r: PackedRead::new(reverse.seq(), reverse.qual(), reverse.seq_len, min_quality),
            forward: Mate::new(&forward, forward_diagonals),
            reverse: Mate::new(&reverse, reverse_diagonals),
        })
    }

    fn forward_len(&self) -> i64 {
        i64::from(self.f.len)
    }

    fn reverse_len(&self) -> i64 {
        i64::from(self.r.len)
    }

    // r[impl mate_registration.offset]
    /// The overlap at offset `d` in forward coordinates, `None` when empty.
    /// Each conversion fails only where the overlap is empty: a start past
    /// the forward read, an end or a reverse start before 0.
    fn overlap(&self, d: i64) -> Option<Overlap> {
        let start = u32::try_from(d.max(0)).ok()?;
        let end =
            u32::try_from(self.forward_len().min(d.saturating_add(self.reverse_len()))).ok()?;
        let reverse_start = u32::try_from(d.min(0).unsigned_abs()).ok()?;
        (start < end).then_some(Overlap { start, end, reverse_start })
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
        let best = scan.best;
        if scan.best_score.score < min_score {
            return self.no_fit(&implied, min_score);
        }
        let best_score = scan.best_score.score;
        let bar = min_score.max(4);
        // r[impl mate_registration.ambiguity+5]
        if scan.runner_up >= best_score {
            return MateRegistration::Ambiguous;
        }
        let floor = rival.min(best_score);
        if scan.runner_up >= floor
            && self.unrefuted_rival(&scan, &implied, i64::from(params.max_shift), floor, bar)
        {
            return MateRegistration::Ambiguous;
        }
        if implied.binary_search(&best).is_err()
            && !implied.iter().all(|&d| self.contradicted(d) || self.lead(best, d) >= bar)
        {
            return MateRegistration::Ambiguous;
        }
        // r[impl mate_registration.periodic+5]
        let overlap = scan.best_score.overlap;
        if self.template(best).holds_copy(&overlap.range(), params.max_shift, rival, bar) {
            return MateRegistration::Ambiguous;
        }
        // r[impl mate_registration.outward+3]
        let forward_through =
            self.forward.aligned_in(best.saturating_add(self.reverse_len())..i64::MAX);
        let reverse_through = self.reverse.aligned_in(0..best.saturating_neg());
        if forward_through.max(reverse_through) >= min_score.max(1) {
            return MateRegistration::Outward;
        }
        // r[impl mate_registration.registered]
        MateRegistration::Registered(Registration {
            forward: self.forward.idx,
            reverse: self.reverse.idx,
            offset: best,
            reverse_len: self.r.len,
            overlap: overlap.start..overlap.end,
            reverse_start: overlap.reverse_start,
            compared: scan.best_score.compared,
            mismatches: scan.best_score.mismatches,
        })
    }

    // r[impl mate_registration.cost+5]
    /// Whether an offset other than the scan's best scores at least `floor`
    /// and the best does not refute it. The remembered offsets are all that
    /// reached the scan's floor, which is at most `floor`, unless more did
    /// than [`RECALLED`]: then `get` is `None` and the considered offsets are
    /// rescored.
    fn unrefuted_rival(
        &self,
        scan: &Scan,
        implied: &[i64],
        max_shift: i64,
        floor: i64,
        bar: i64,
    ) -> bool {
        let unrefuted =
            |d: i64, score: Score| score.score >= floor && self.lead(scan.best, d) < bar;
        match scan.reached.get(..scan.reached_count) {
            Some(reached) => {
                reached.iter().any(|&(d, score)| d != scan.best && unrefuted(d, score))
            }
            None => self
                .considered(implied, max_shift)
                .filter(|&d| d != scan.best)
                .any(|d| self.score(d, floor).is_some_and(|score| unrefuted(d, score))),
        }
    }

    // r[impl mate_registration.candidates+2]
    /// Score every offset within `max_shift` of an implied one, once each.
    /// Offsets that cannot reach `floor` are dropped early: with `floor` at
    /// most `min_score` and `rival_score` they can be neither registered nor
    /// a rival. `None` when no offset reached `floor`.
    fn scan(&self, implied: &[i64], max_shift: i64, floor: i64) -> Option<Scan> {
        let mut found: Option<Scan> = None;
        for d in self.considered(implied, max_shift) {
            let Some(score) = self.score(d, floor) else { continue };
            let first = found.is_none();
            let mut s = found.take().unwrap_or(Scan {
                best: d,
                best_score: score,
                runner_up: i64::MIN,
                reached: [(0, Score::default()); RECALLED],
                reached_count: 0,
            });
            if let Some(slot) = s.reached.get_mut(s.reached_count) {
                *slot = (d, score);
            }
            s.reached_count = s.reached_count.saturating_add(1);
            if !first {
                if score.score > s.best_score.score {
                    (s.runner_up, s.best, s.best_score) = (s.best_score.score, d, score);
                } else {
                    s.runner_up = s.runner_up.max(score.score);
                }
            }
            found = Some(s);
        }
        found
    }

    /// The offsets within `max_shift` of an implied one (`implied` sorted)
    /// at which the mates share a position, in increasing order, each once.
    fn considered(&self, implied: &[i64], max_shift: i64) -> impl Iterator<Item = i64> {
        let lowest = 1i64.saturating_sub(self.reverse_len());
        let highest = self.forward_len().saturating_sub(1);
        let mut next = lowest;
        implied.iter().flat_map(move |&c| {
            let from = c.saturating_sub(max_shift).max(next);
            let to = c.saturating_add(max_shift).min(highest);
            next = next.max(to.saturating_add(1));
            from..=to
        })
    }

    // r[impl mate_registration.ambiguity+5]
    /// The lead of offset `best` over offset `d`: their difference of scores
    /// over the forward positions both pair at which either disagrees.
    #[expect(clippy::arithmetic_side_effects, reason = "bounded by the overlap's length")]
    fn lead(&self, best: i64, d: i64) -> i64 {
        let (Some(a), Some(b)) = (self.overlap(best), self.overlap(d)) else { return 0 };
        let (a, b) = (a.range(), b.range());
        let end = a.end.min(b.end);
        let mut lead = 0;
        let mut x = a.start.max(b.start);
        while x < end {
            let (flo, fhi, fk) = self.f.at(x);
            let score = |(lo, hi, k): (u64, u64, u64)| {
                let compared = fk & k & low_bits(end - x);
                (compared, compared & ((flo ^ lo) | (fhi ^ hi)))
            };
            let (best_compared, best_disagrees) = score(self.r.at(x - best));
            let (d_compared, d_disagrees) = score(self.r.at(x - d));
            let either = best_disagrees | d_disagrees;
            let points = |compared: u64, disagrees: u64| {
                i64::from((either & compared & !disagrees).count_ones())
                    - 3 * i64::from(disagrees.count_ones())
            };
            lead += points(best_compared, best_disagrees) - points(d_compared, d_disagrees);
            x += WORD;
        }
        lead
    }

    /// Whether the bases contradict offset `d`: it pairs compared positions
    /// and scores below 0. An offset pairing none scores 0.
    fn contradicted(&self, d: i64) -> bool {
        self.overlap(d).is_some() && self.score(d, 0).is_none()
    }

    // r[impl mate_registration.scoring+2]
    // r[impl mate_registration.cost+5]
    /// The score of offset `d`, 64 positions at a time; `None` when its
    /// overlap is empty or once its score can no longer reach `floor`.
    #[expect(
        clippy::arithmetic_side_effects,
        reason = "counts and scores are bounded by the overlap's length, far below i64::MAX"
    )]
    fn score(&self, d: i64, floor: i64) -> Option<Score> {
        let found = self.overlap(d)?;
        let overlap = found.range();
        let n = overlap.end - overlap.start;
        let mut out = Score { overlap: found, ..Score::default() };
        let mut done = 0;
        while done < n {
            let (x, y) = (overlap.start + done, overlap.start - d + done);
            let ((flo, fhi, fk), (rlo, rhi, rk)) = (self.f.at(x), self.r.at(y));
            let known = fk & rk & low_bits(n - done);
            let disagree = known & ((flo ^ rlo) | (fhi ^ rhi));
            let (compared, mismatches) = (known.count_ones(), disagree.count_ones());
            out.compared += compared;
            out.mismatches += mismatches;
            out.score += i64::from(compared) - 4 * i64::from(mismatches);
            done += WORD;
            if out.score + (n - done).max(0) < floor {
                return None;
            }
        }
        Some(out)
    }

    /// The template at offset `d`: at each forward coordinate from `min(0, d)`
    /// on, the compared bases the mates read there, one plane per base, and
    /// a fifth plane of the coordinates at which both mates compare one.
    fn template(&self, d: i64) -> Template {
        let start = d.min(0);
        let end = self.forward_len().max(d.saturating_add(self.reverse_len()));
        let mut words = SmallVec::new();
        let mut x = start;
        while x < end {
            let (forward, reverse) = (self.f.at(x), self.r.at(x.saturating_sub(d)));
            let [a, c, g, t] =
                [0, 1, 2, 3].map(|code| base_mask(forward, code) | base_mask(reverse, code));
            words.push([a, c, g, t, forward.2 & reverse.2]);
            x = x.saturating_add(WORD);
        }
        Template { start, len: end.saturating_sub(start), words }
    }

    // r[impl mate_registration.no_fit+3]
    fn no_fit(&self, implied: &[i64], min_score: i64) -> MateRegistration {
        if self.forward.span.last < self.reverse.span.first {
            return MateRegistration::Apart;
        }
        if self.reverse.span.last < self.forward.span.first {
            return MateRegistration::Outward;
        }
        let enough = implied
            .iter()
            .any(|&d| self.score(d, i64::MIN).is_some_and(|s| i64::from(s.compared) >= min_score));
        if enough { MateRegistration::Inconsistent } else { MateRegistration::TooShort }
    }
}

/// The template a registration implies, as sets of compared bases: bit `t`
/// of plane `c` is set when a mate read base code `c` at compared quality at
/// template position `t`; a position in no plane is one no mate compares.
struct Template {
    /// The forward coordinate of template position 0.
    start: i64,
    len: i64,
    /// The planes of A, C, G and T, then the plane of positions both mates
    /// compare, per word.
    words: SmallVec<[u64; 5], TEMPLATE_WORDS>,
}

impl Template {
    // r[impl mate_registration.periodic+5]
    /// Whether, for some period `p` in `1..=max_shift`, a window of
    /// `max(L - p, p)` comparisons holding every comparison within the
    /// overlap scores at least `min(rival, its known comparisons)`, and the
    /// overlap holds disagreements worth less than `bar` between positions
    /// both mates compare.
    fn holds_copy(&self, overlap: &Range<i64>, max_shift: u32, rival: i64, bar: i64) -> bool {
        // A period as long as the template leaves no comparison inside it.
        let longest = i64::from(max_shift).min(self.len);
        (1..=longest).any(|p| self.copy_at(overlap, p, rival, bar))
    }

    // r[impl mate_registration.cost+5]
    /// Whether some window of period `p` passes. A window is counted 64
    /// comparisons at a time and abandoned once it holds a disagreement and
    /// its score can no longer reach `rival`. A window's score changes by at
    /// most 4 per comparison it slides (one dropped, worth at least -3; one
    /// taken, worth at most +1), and a window scoring below 0 never passes, so
    /// a window whose score is at most `-s` rules out the next `s / 4` too.
    /// Positions both mates compare lie in the overlap, whose comparisons
    /// every window holds: once a window holds `refuting` disagreements
    /// between two of them, no window of the period passes.
    #[expect(clippy::arithmetic_side_effects, reason = "bounded by the template's length")]
    fn copy_at(&self, overlap: &Range<i64>, p: i64, rival: i64, bar: i64) -> bool {
        // The fewest disagreements worth `bar`; at least 1, as `bar` is.
        let refuting = (bar + 3) / 4;
        let len = overlap.end - overlap.start;
        let n = (len - p).max(p);
        // In template positions: windows start in `first..=last`.
        let first = (overlap.end - p - n - self.start).max(0);
        let last = (overlap.start - self.start).min(self.len - p - n);
        let mut a = first;
        while a <= last {
            let (mut score, mut disagreements, mut done) = (0, 0, 0);
            // At most the window's score.
            let mut bound = n;
            let mut paired_disagreements = 0;
            while done < n {
                let (known, disagree, paired) = self.compare(a + done, p, n - done);
                score += known - 4 * disagree;
                disagreements += disagree;
                paired_disagreements += paired;
                if paired_disagreements >= refuting {
                    return false;
                }
                done += WORD;
                bound = score + (n - done).max(0);
                if disagreements > 0 && bound < rival {
                    break;
                }
            }
            if disagreements == 0 || bound >= rival {
                return true;
            }
            a += ((-bound).max(1) + 3) / 4;
        }
        false
    }

    /// Known comparisons, disagreements, and disagreements between two
    /// positions both mates compare, among the comparisons of template
    /// positions `i..i + take.min(64)` with the positions `p` further on.
    fn compare(&self, i: i64, p: i64, take: i64) -> (i64, i64, i64) {
        let ([a, c, g, t, here_paired], [a2, c2, g2, t2, there_paired]) =
            (bits_at(&self.words, i), bits_at(&self.words, i.saturating_add(p)));
        let (here, there) = (a | c | g | t, a2 | c2 | g2 | t2);
        let shared = a & a2 | c & c2 | g & g2 | t & t2;
        let known = here & there & low_bits(take);
        let disagree = known & !shared;
        let count = |x: u64| i64::from(x.count_ones());
        (count(known), count(disagree), count(disagree & here_paired & there_paired))
    }
}

#[cfg(test)]
mod tests;
