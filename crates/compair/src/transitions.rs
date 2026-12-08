use crate::types::ErrorTable;
use seqair_types::BaseQuality;

/// The transition probabilities GATK derives from one read base's
/// insertion, deletion and gap-continuation qualities, with the gap
/// continuation taken separately for insertions and deletions.
///
/// An insertion continues at its inserted bases' insertion continuation and
/// returns to a match at one minus it; a deletion continues at the deletion
/// continuation of the base before the gap and returns at one minus the next
/// base's. With the two continuations equal this is GATK's model.
///
/// Computed once per base when a [`Read`] is built, because the kernels score
/// one read against several haplotypes. Each probability is a lookup in the
/// [`ErrorTable`], not a `powf`.
///
/// [`Read`]: crate::Read
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub(crate) struct Transition {
    pub(crate) match_to_match: f64,
    pub(crate) match_to_insertion: f64,
    pub(crate) match_to_deletion: f64,
    pub(crate) insertion_to_match: f64,
    pub(crate) insertion_continuation: f64,
    pub(crate) deletion_to_match: f64,
    pub(crate) deletion_continuation: f64,
}

/// The lowest gap-open quality the model takes at face value: GATK's
/// `QualityUtils.MIN_USABLE_Q_SCORE`, to which its
/// `PairHMMLikelihoodCalculationEngine` raises every insertion and deletion
/// quality below it.
///
/// Below it the two gap-open probabilities can sum past one -- at Q0 each is
/// one -- and a match would hand on more than it holds. At Q6 the two sum to
/// at most a half, so `match_to_match` is never below a half either.
pub(crate) const MIN_GAP_OPEN_QUALITY: u8 = 6;

impl Transition {
    /// `match_to_match` is `1 - (10^(-i/10) + 10^(-d/10))`, with `i` and `d`
    /// raised to [`MIN_GAP_OPEN_QUALITY`].
    ///
    /// Not `(1 - p_i)(1 - p_d)`: GATK sums the two error probabilities, which
    /// is what makes the three transitions out of a match sum to exactly one.
    pub(crate) fn from_qualities(
        table: &ErrorTable,
        insertion: BaseQuality,
        deletion: BaseQuality,
        insertion_gap: BaseQuality,
        deletion_gap: BaseQuality,
    ) -> Self {
        let gap_open = |quality: BaseQuality| {
            table.probability(BaseQuality::from_byte(quality.as_byte().max(MIN_GAP_OPEN_QUALITY)))
        };
        let match_to_insertion = gap_open(insertion);
        let match_to_deletion = gap_open(deletion);
        let insertion_continuation = table.probability(insertion_gap);
        let deletion_continuation = table.probability(deletion_gap);
        Self {
            match_to_match: 1.0 - (match_to_insertion + match_to_deletion),
            match_to_insertion,
            match_to_deletion,
            insertion_to_match: 1.0 - insertion_continuation,
            insertion_continuation,
            deletion_to_match: 1.0 - deletion_continuation,
            deletion_continuation,
        }
    }

    /// `insertion_to_match / deletion_to_match`, and exactly one where the
    /// two are equal (zero included), so that equal continuations compute
    /// what one shared continuation does, bit for bit.
    fn insertion_over_deletion_exit(&self) -> f64 {
        if self.insertion_to_match.to_bits() == self.deletion_to_match.to_bits() {
            1.0
        } else {
            self.insertion_to_match / self.deletion_to_match
        }
    }

    /// The `f32` transitions of the strip, batch, pairs and GPU kernels.
    #[allow(clippy::cast_possible_truncation, reason = "the f32 kernels' precision")]
    pub(crate) fn narrowed(&self) -> Narrowed {
        let exit = self.insertion_to_match.max(self.deletion_to_match);
        let share = |to_match: f64| if exit > 0.0 { (to_match / exit) as f32 } else { 0.0 };
        Narrowed {
            match_to_match: self.match_to_match as f32,
            match_to_insertion: self.match_to_insertion as f32,
            match_to_deletion: self.match_to_deletion as f32,
            insertion_continuation: self.insertion_continuation as f32,
            deletion_continuation: self.deletion_continuation as f32,
            insertion_to_match: self.insertion_to_match as f32,
            deletion_to_match: self.deletion_to_match as f32,
            indel_to_match: exit as f32,
            insertion_share: share(self.insertion_to_match),
            deletion_share: share(self.deletion_to_match),
        }
    }
}

/// A row's transitions as the `f32` kernels take them.
///
/// The diagonal kernel computes a match's diagonal term as
/// `i * insertion_to_match + d * deletion_to_match`. The strip, batch, pairs
/// and GPU kernels compute it as
/// `(i * insertion_share + d * deletion_share) * indel_to_match`, where
/// `indel_to_match` is the larger of the two exits and each share an exit
/// over it: at most one, and exactly one for the larger, so with equal
/// continuations the term is the `(i + d) * indel_to_match` of a shared
/// continuation, bit for bit.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Narrowed {
    pub(crate) match_to_match: f32,
    pub(crate) match_to_insertion: f32,
    pub(crate) match_to_deletion: f32,
    pub(crate) insertion_continuation: f32,
    pub(crate) deletion_continuation: f32,
    pub(crate) insertion_to_match: f32,
    pub(crate) deletion_to_match: f32,
    pub(crate) indel_to_match: f32,
    pub(crate) insertion_share: f32,
    pub(crate) deletion_share: f32,
}

/// The free start: what row 0 of the recurrence holds in its match,
/// insertion and deletion cells, as fractions of `1 / h`.
///
/// A read begins with its first base matched, at `insertion_to_match(1)` per
/// column, or inserted, at `match_to_insertion(1)` per column, which GATK
/// does not allow (why: the crate docs, *Where compair differs from GATK*).
/// Row 1 is then `M[1][j + 1] = prior * insertion_to_match(1) / h` and
/// `I[1][j] = match_to_insertion(1) / h`. GATK, whose free start is a
/// deletion, has one continuation and so one exit; with two, the
/// insertion's is the one that keeps a read's two ends alike: a read that
/// begins with an insertion leaves it into its first match at
/// `insertion_to_match`, and its mirror ends with that insertion after a
/// match it began at the same price. Every kernel computes row 1 from row 0
/// like any other row, so the start is written into row 0 as the cells that
/// produce exactly that row 1 ([`Start::of`]), and no kernel needs a row of
/// its own.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Start {
    pub(crate) matched: f64,
    pub(crate) inserted: f64,
    pub(crate) deleted: f64,
}

impl Start {
    /// GATK's start, for an empty read, which no kernel scores.
    const DELETION_ONLY: Self = Self { matched: 0.0, inserted: 0.0, deleted: 1.0 };

    /// The row 0 that gives row 1 its two starts for a read whose first base
    /// has `first`'s transitions.
    ///
    /// Row 1 is
    /// `M = prior * (m * match_to_match + i * insertion_to_match + d * deletion_to_match)`
    /// and `I = m * match_to_insertion + i * insertion_continuation`. Where an insertion opens no more easily than
    /// it continues, the usual case, `m = 0` and `i * insertion_continuation
    /// = match_to_insertion`; elsewhere `m = 1` gives the insertion. Either
    /// way the match is at most `insertion_to_match`, and `d` makes up the
    /// rest. Neither leaves a cell negative. A deletion that never ends
    /// (deletion continuation Q0 under a higher insertion continuation) hands
    /// nothing on, so there `d = 0` and the match can fall short.
    pub(crate) fn of(first: Option<&Transition>) -> Self {
        first.map_or(Self::DELETION_ONLY, |t| Self::solve(t).0)
    }

    /// [`Start::of`], and what row 1 holds in a match cell per column over
    /// `prior / h`.
    fn solve(t: &Transition) -> (Self, f64) {
        let ratio = t.insertion_over_deletion_exit();
        let (start, short) = if t.match_to_insertion <= t.insertion_continuation {
            let inserted = t.match_to_insertion / t.insertion_continuation;
            (
                Self { matched: 0.0, inserted, deleted: 1.0 - inserted },
                inserted * t.insertion_to_match,
            )
        } else {
            // `match_to_insertion > insertion_continuation` makes
            // `match_to_match < insertion_to_match`, and `insertion_to_match`
            // positive.
            let deleted = 1.0 - t.match_to_match / t.insertion_to_match;
            (Self { matched: 1.0, inserted: 0.0, deleted }, t.match_to_match)
        };
        if ratio.is_finite() {
            (Self { deleted: start.deleted * ratio, ..start }, t.insertion_to_match)
        } else {
            (Self { deleted: 0.0, ..start }, short)
        }
    }

    /// Row 0's cells, match, insertion and deletion, for a haplotype whose
    /// free start is `init = 1 / h`: the one product every `f64` kernel takes.
    pub(crate) fn cells_f64(self, init: f64) -> [f64; 3] {
        [init * self.matched, init * self.inserted, init * self.deleted]
    }

    /// [`Start::cells_f64`] for the `f32` kernels, which must all round the
    /// same way to stay bit-identical.
    #[allow(clippy::cast_possible_truncation, reason = "the f32 kernels' precision")]
    pub(crate) fn cells_f32(self, init: f32) -> [f32; 3] {
        [init * self.matched as f32, init * self.inserted as f32, init * self.deleted as f32]
    }

    /// What row 1 holds per column over `1 / h`, at most: the bound's
    /// crossing out of row 0. Above one only where an insertion opens more
    /// easily than it continues.
    fn growth(first: &Transition) -> f64 {
        (Self::solve(first).1 + first.match_to_insertion).max(1.0)
    }
}

/// How much more than it received GATK's recurrence can hand on, over a read.
///
/// The transitions out of one state sum to one, but the recurrence does not
/// take them from one row. A match cell in row `i` continues into row `i + 1`
/// with that row's `match_to_match` and `match_to_insertion`, and into a
/// deletion along its own row with row `i`'s `match_to_deletion`; a deletion
/// in row `i` continues along the row with row `i`'s `deletion_continuation`
/// and down with row `i + 1`'s `deletion_to_match`. Where those rows' qualities
/// differ a cell can hand on more than it holds, and a cell is not a
/// probability: 150 bases whose gap-continuation quality alternates between
/// Q254 and Q0 score `+37.7` against a homopolymer. So every bound that rests
/// on "a cell is at most one" is taken times these factors instead.
///
/// The argument. Leave the deletion cells out and let a match cell reach the
/// match cells of the next row through a run of `k >= 1` deletions directly,
/// with weight `match_to_deletion(i) * deletion_continuation(i)^(k - 1) *
/// deletion_to_match(i + 1)`. In a band no run is longer than [`RUN`] cells, so
/// the runs sum to at most `match_to_deletion(i) * deletion_to_match(i + 1) *
/// run(i)` with `run(i) = min(RUN, 1 / deletion_to_match(i))`. Out of a match
/// cell of row `i` that is at most `gamma(i) = max(1, match_to_match(i + 1) +
/// match_to_insertion(i + 1) + match_to_deletion(i) * deletion_to_match(i + 1) *
/// run(i))`, out of an insertion cell exactly one, and every one of these
/// steps goes from row `i` to row `i + 1`. Divide each step out of row `i` by
/// `gamma(i)` and they are a sub-stochastic chain on the match and insertion
/// cells, whose paths visit a cell at most once. So, every emission being at
/// most one, the paths from one cell to another sum to at most the product
/// of `gamma` over the rows they cross, and so do the paths from one cell to
/// the last row's match and insertion cells, of which a path visits one. A
/// deletion cell of row `i` is a sum over its row's match cells to its left,
/// so it is at most `match_to_deletion(i) * run(i)` times the largest of
/// them, and it hands on at most `deletion_to_match(i + 1) * run(i)` times
/// what a match cell of row `i + 1` does. An insertion cell hands on exactly
/// what it holds whatever the two continuations are, since it continues and
/// returns at the same row's insertion continuation.
///
/// Where the qualities are constant along the read every factor is one and
/// every cell a probability. rastair's gap-open qualities step between Q43
/// and Q20 at tandem repeats, which costs about one percent per step.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Growth {
    /// `log10` of the product of `gamma` over every row crossing of the
    /// read, `1..r`, and of the free start's crossing into row 1
    /// ([`Start`]): what the floors add.
    pub(crate) log10_total: f64,
    /// The largest product of `gamma` over the crossings out of rows `R +
    /// 1..R + 8`, for `R = 0, 8, 16, ..`: from a row the strip kernels
    /// renormalise to the next. The crossing out of `R` itself is not in it,
    /// since that bound starts from row `R`'s own cells.
    pub(crate) window: f64,
    /// The largest `match_to_deletion(i) * run(i)`: a deletion cell over the
    /// largest match cell of its row.
    pub(crate) spill: f64,
    /// At least one, and the largest `deletion_to_match(i + 1) * run(i)`: what a
    /// deletion cell hands on, over what a match cell of the next row does.
    pub(crate) carry: f64,
}

/// The longest run of deletions inside any band: `Band::MAX_WIDTH + 1`
/// columns hold at most this many cells right of the match that opens it.
const RUN: f64 = 1024.0;
const _: () = assert!(crate::Band::MAX_WIDTH == 1024);

/// Rows between two renormalisations of the strip kernels.
const WINDOW: usize = 8;

/// `min(RUN, 1 / deletion_to_match)`: what the deletion runs of a row sum
/// to, per unit of what opens them.
fn run(deletion_to_match: f64) -> f64 {
    if deletion_to_match * RUN > 1.0 { deletion_to_match.recip() } else { RUN }
}

impl Growth {
    /// The factors for a read whose row `i` has `transitions[i - 1]`.
    pub(crate) fn of(transitions: &[Transition]) -> Self {
        let mut growth = Self { log10_total: 0.0, window: 1.0, spill: 0.0, carry: 1.0 };
        let mut total = transitions.first().map_or(1.0, Start::growth);
        let mut window = 1.0f64;
        let mut previous: Option<(&Transition, f64)> = None;
        for (row, t) in (1usize..).zip(transitions) {
            // A read whose deletion continuation holds still divides once.
            let run = match previous {
                Some((above, run))
                    if above.deletion_to_match.to_bits() == t.deletion_to_match.to_bits() =>
                {
                    run
                }
                _ => run(t.deletion_to_match),
            };
            growth.spill = growth.spill.max(t.match_to_deletion * run);
            if let Some((above, above_run)) = previous {
                // The crossing out of row `row - 1`.
                let carry = t.deletion_to_match * above_run;
                growth.carry = growth.carry.max(carry);
                let gamma =
                    (t.match_to_match + t.match_to_insertion + above.match_to_deletion * carry)
                        .max(1.0);
                total *= gamma;
                if row % WINDOW == 1 {
                    window = 1.0;
                } else {
                    window *= gamma;
                    growth.window = growth.window.max(window);
                }
            }
            previous = Some((t, run));
        }
        growth.log10_total = total.log10();
        growth
    }

    /// A bound on [`Growth::of`] for `rows` rows whose deletion continuation
    /// holds still at `deletion_to_match`, and whose `match_to_deletion` stays
    /// within `low..=high`; the insertion continuation may vary.
    ///
    /// With the deletion continuation steady, `carry = deletion_to_match *
    /// run` is at most one, so `gamma(i) <= 1 + max(0, match_to_deletion(i) -
    /// match_to_deletion(i + 1))`, at most `exp` of that. Over a stretch of
    /// crossings the product is at most `exp` of how far `match_to_deletion`
    /// falls along it, which is at most `high - low` in each of the at most
    /// `ceil(n / 2)` separate descents that `n` crossings hold. The free
    /// start's crossing is `first`'s, exactly.
    #[allow(clippy::cast_precision_loss, reason = "a count of rows, far below 2^52")]
    pub(crate) fn steady(rows: usize, high: f64, low: f64, first: &Transition) -> Self {
        let deletion_to_match = first.deletion_to_match;
        let fall = |crossings: usize| (high - low) * crossings.div_ceil(2) as f64;
        let (total, window) = (fall(rows.saturating_sub(1)), fall(WINDOW - 1));
        Self {
            log10_total: total * core::f64::consts::LOG10_E + Start::growth(first).log10(),
            window: total.min(window).exp(),
            spill: high * run(deletion_to_match),
            carry: 1.0,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{Start, Transition};
    use crate::types::ErrorTable;
    use seqair_types::BaseQuality;

    /// Out of every state the transitions are a distribution, at every
    /// quality byte a read can carry. The kernels' precision bound rests on
    /// it: with no state handing on more mass than it holds, every cell is a
    /// probability, and what a flush loses is bounded by where it flushes.
    #[test]
    fn every_state_hands_on_exactly_what_it_holds() {
        let table = ErrorTable::get();
        let gap = BaseQuality::from_byte(10);
        for insertion in 0..=u8::MAX {
            for deletion in 0..=u8::MAX {
                let t = Transition::from_qualities(
                    table,
                    BaseQuality::from_byte(insertion),
                    BaseQuality::from_byte(deletion),
                    gap,
                    gap,
                );
                let out = [t.match_to_match, t.match_to_insertion, t.match_to_deletion];
                assert!(
                    out.iter().all(|p| (0.0..=1.0).contains(p)),
                    "Q{insertion}/Q{deletion}: {out:?}"
                );
                let sum: f64 = out.iter().sum();
                assert!((sum - 1.0).abs() <= 2.0 * f64::EPSILON, "Q{insertion}/Q{deletion}: {sum}");
            }
        }
        for byte in 0..=u8::MAX {
            let q = BaseQuality::from_byte(byte);
            let t = Transition::from_qualities(table, q, q, q, q);
            for (to_match, continuation) in [
                (t.insertion_to_match, t.insertion_continuation),
                (t.deletion_to_match, t.deletion_continuation),
            ] {
                assert!((0.0..=1.0).contains(&continuation), "Q{byte}");
                assert_eq!(to_match + continuation, 1.0, "Q{byte}");
            }
        }
    }

    /// The free start's row 0 has no negative cell, gives row 1 an
    /// insertion of `match_to_insertion` per unit and a match of
    /// `insertion_to_match` but where a deletion never ends, and the growth
    /// bound covers what it gives. Checked at every pair of continuation
    /// qualities, with the insertion opens a read can carry.
    #[hegel::test]
    fn the_free_start_matches_at_the_insertion_exit(tc: hegel::TestCase) {
        use hegel::generators as gs;
        let table = ErrorTable::get();
        let [open, insertion_gap, deletion_gap] =
            [0; 3].map(|_| BaseQuality::from_byte(tc.draw(gs::integers::<u8>().max_value(254))));
        let t = Transition::from_qualities(table, open, open, insertion_gap, deletion_gap);
        let start = Start::of(Some(&t));
        let cells = [start.matched, start.inserted, start.deleted];
        assert!(cells.iter().all(|cell| *cell >= 0.0), "{start:?} for {t:?}");
        let inserted =
            start.matched * t.match_to_insertion + start.inserted * t.insertion_continuation;
        let matched = start.matched * t.match_to_match
            + start.inserted * t.insertion_to_match
            + start.deleted * t.deletion_to_match;
        assert!((inserted - t.match_to_insertion).abs() <= 1e-12, "{start:?} for {t:?}");
        if t.deletion_to_match > 0.0 || t.insertion_to_match == 0.0 {
            assert!((matched - t.insertion_to_match).abs() <= 1e-12, "{matched}: {start:?}");
        } else {
            assert!(matched <= t.insertion_to_match && start.deleted == 0.0, "{start:?}");
        }
        assert!(
            Start::growth(&t) >= (matched + t.match_to_insertion) * (1.0 - 1e-12),
            "{start:?} for {t:?}"
        );
    }

    /// GATK's `PairHMMLikelihoodCalculationEngine` raises insertion and
    /// deletion qualities below `QualityUtils.MIN_USABLE_Q_SCORE` (6) to 6
    /// before its pair-HMM sees them; compair does the same, so a gap-open
    /// quality under 6 means what Q6 means.
    #[test]
    fn a_gap_open_quality_below_six_counts_as_six() {
        let table = ErrorTable::get();
        let six = BaseQuality::from_byte(6);
        let gap = BaseQuality::from_byte(10);
        for byte in 0..6 {
            let low = BaseQuality::from_byte(byte);
            for (insertion, deletion, floored_insertion, floored_deletion) in
                [(low, six, six, six), (six, low, six, six), (low, low, six, six)]
            {
                assert_eq!(
                    Transition::from_qualities(table, insertion, deletion, gap, gap),
                    Transition::from_qualities(
                        table,
                        floored_insertion,
                        floored_deletion,
                        gap,
                        gap
                    ),
                    "Q{byte}"
                );
            }
        }
        // And nothing at or above 6 moves.
        let seven = BaseQuality::from_byte(7);
        let t = Transition::from_qualities(table, seven, six, gap, gap);
        assert_eq!(t.match_to_insertion.to_bits(), 10f64.powf(-0.7).to_bits());
        assert_eq!(t.match_to_deletion.to_bits(), 10f64.powf(-0.6).to_bits());
    }
}
