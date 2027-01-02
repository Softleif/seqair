//! One alignment per lane: the row sweep the batch and the pairs kernels
//! share.
//!
//! The batch kernel puts eight haplotypes against one read, the pairs kernel
//! eight unrelated pairs. Below their plans they are one kernel: lane `k` is
//! an alignment whose band, in the shifted columns `c = j + delta_k`, is the
//! same `|c - i - offset| <= half_width` for every lane, so the column loop is
//! the band and the three neighbours of a cell are the same lane of the
//! previous column and of the row above. What differs is only where a row
//! comes from -- one read's row as splats for a batch, eight reads' rows
//! transposed for a group of pairs -- and that is [`Rows`]. A batch is the
//! case `delta_k = 0` and every lane's read the same; see `batch` and `pairs`
//! for what each plan proves about its lanes.
//!
//! The layout is blocks of lane-windows: a column's five tracks are one
//! [`ColumnBlock`] and a cell's three matrices one [`Cells`], so the column
//! loop holds two base pointers. With one interleaved `Vec` per track it held
//! eight, which x86-64 cannot keep in registers, and reloaded the spilled
//! ones every step.
//!
//! The column loop is `steps::<L, MASKED, SUMMING>`, four instances, so that
//! each stretch of a row pays only for what its columns need: the past-end
//! mask only past the group's shortest haplotype, and the sum only on the
//! rows where some lane's read ends.
//!
//! The arithmetic, the order of the operations, the flush to zero, the
//! renormalisation cadence and the free start are the strip kernel's, cell for
//! cell, so every lane is bit-identical to [`align_strips`] on its own pair.
//!
//! [`align_strips`]: crate::align_strips

use crate::{
    banded::{
        CODE_NO_CONVERSION, CODE_NO_PLAIN_MATCH, ColumnLanes, LANE_MAX, Lane, LaneMask, RowLanes,
        RowTracks, TransitionLanes, Window, prior,
    },
    types::Log10Likelihood,
};

/// Rows between two renormalisations: the strip kernel's constant, and it has
/// to be, or the kernels would not round the same way.
const STRIP_ROWS: usize = LANE_MAX;

/// One shifted column of every lane, a block so that the column loop holds one
/// base pointer for all five tracks.
#[derive(Debug, Clone, Copy)]
pub(crate) struct ColumnBlock {
    pub(crate) base: Window,
    pub(crate) converted: Window,
    pub(crate) plain: Window,
    pub(crate) rate: Window,
    pub(crate) unconverted: Window,
}

impl ColumnBlock {
    /// What a column no lane's band reaches holds: never read, but finite.
    pub(crate) const UNVISITED: Self = Self {
        base: [CODE_NO_PLAIN_MATCH; LANE_MAX],
        converted: [CODE_NO_CONVERSION; LANE_MAX],
        plain: [CODE_NO_PLAIN_MATCH; LANE_MAX],
        rate: [0.0; LANE_MAX],
        unconverted: [0.0; LANE_MAX],
    };
}

/// The three matrices at one shifted column of one read row, every lane.
#[derive(Debug, Default, Clone, Copy)]
pub(crate) struct Cells {
    pub(crate) m: Window,
    pub(crate) i: Window,
    pub(crate) d: Window,
}

/// One read row's entry in every track, for one lane, as two windows in this
/// order: the base's code, `(1 - eps) - eps / 3` as in `banded::RowTracks`,
/// `eps / 3`, then the transitions as `Narrowed` has them,
/// `match_to_match`, `match_to_insertion`, `match_to_deletion`,
/// `insertion_continuation`, `deletion_continuation`, `indel_to_match`,
/// `insertion_share` and `deletion_share`, and zeros.
pub(crate) type RowEntry = [Window; 2];

/// The tracks of a [`RowEntry`], both windows.
pub(crate) const ROW_TRACKS: usize = 2 * LANE_MAX;

/// A row past a lane's read, and every row of a lane with no pair: zeros,
/// which compute to zero.
pub(crate) const NO_ROW: RowEntry = [[0.0; LANE_MAX]; 2];

/// Where a kernel's read rows come from.
pub(crate) trait Rows<L: Lane> {
    /// Row `row`, one-based, of every lane, in [`RowEntry`]'s track order;
    /// `None` only past what the plan was built for, which the kernel's row
    /// count rules out.
    fn row(&self, token: L::Token, row: usize) -> Option<[L; ROW_TRACKS]>;
}

/// One read's rows for every lane, as splats: the batch kernel's.
#[derive(Clone, Copy)]
pub(crate) struct SharedRows<'a>(pub(crate) &'a RowTracks);

impl<L: Lane> Rows<L> for SharedRows<'_> {
    #[inline(always)]
    fn row(&self, token: L::Token, row: usize) -> Option<[L; ROW_TRACKS]> {
        let RowTracks {
            base,
            spread,
            mismatched,
            match_to_match,
            match_to_insertion,
            match_to_deletion,
            insertion_continuation,
            deletion_continuation,
            indel_to_match,
            insertion_share,
            deletion_share,
            ..
        } = self.0;
        let zero = L::splat(token, 0.0);
        Some([
            splat_at(token, base, row)?,
            splat_at(token, spread, row)?,
            splat_at(token, mismatched, row)?,
            splat_at(token, match_to_match, row)?,
            splat_at(token, match_to_insertion, row)?,
            splat_at(token, match_to_deletion, row)?,
            splat_at(token, insertion_continuation, row)?,
            splat_at(token, deletion_continuation, row)?,
            splat_at(token, indel_to_match, row)?,
            splat_at(token, insertion_share, row)?,
            splat_at(token, deletion_share, row)?,
            zero,
            zero,
            zero,
            zero,
            zero,
        ])
    }
}

/// `track[row]` in every lane. A function, not a closure: a closure inside a
/// `#[simd]` body can lose the level's target features.
#[inline(always)]
fn splat_at<L: Lane>(token: L::Token, track: &[f32], row: usize) -> Option<L> {
    track.get(row).map(|&value| L::splat(token, value))
}

/// Each lane's own read, one [`RowEntry`] per row, transposed eight lanes at a
/// time: the pairs kernel's. A lane's table is its rows `1..=r` at `0..r`, and
/// a lane with no pair has an empty one.
#[derive(Clone, Copy)]
pub(crate) struct LaneRows<'a>(pub(crate) [&'a [RowEntry]; LANE_MAX]);

impl<L: Lane> Rows<L> for LaneRows<'_> {
    #[inline(always)]
    fn row(&self, token: L::Token, row: usize) -> Option<[L; ROW_TRACKS]> {
        let mut entries = [&NO_ROW; LANE_MAX];
        for (entry, table) in entries.iter_mut().zip(&self.0) {
            if let Some(found) = table.get(row.wrapping_sub(1)) {
                *entry = found;
            }
        }
        let [a0, a1, a2, a3, a4, a5, a6, a7] = L::transpose(token, entries.map(|[a, _]| a));
        let [b0, b1, b2, b3, b4, b5, b6, b7] = L::transpose(token, entries.map(|[_, b]| b));
        Some([a0, a1, a2, a3, a4, a5, a6, a7, b0, b1, b2, b3, b4, b5, b6, b7])
    }
}

/// What one group's sweep reads besides its rows.
#[derive(Clone, Copy)]
pub(crate) struct LanesView<'a> {
    /// Shifted column `c` is `columns[c - origin]`, for every `c` a row's band
    /// reaches.
    pub(crate) columns: &'a [ColumnBlock],
    pub(crate) origin: usize,
    /// Row 0's three matrices per lane, the read's free start (`Start`);
    /// zero for a lane that cannot align.
    pub(crate) start: &'a Cells,
    /// `delta_k` per lane: row 0 is live from here.
    pub(crate) front: &'a Window,
    /// `delta_k + h_k + 1` per lane, so `c < past_end[k]` is `j <= h_k`; zero
    /// for a lane with no haplotype.
    pub(crate) past_end: &'a Window,
    /// Each lane's read length; zero for a lane that cannot align.
    pub(crate) lengths: &'a [usize; LANE_MAX],
    /// The longest read.
    pub(crate) rows_len: usize,
    /// The last shifted column any lane has.
    pub(crate) width: usize,
    /// The band in shifted columns.
    pub(crate) offset: i64,
    pub(crate) half_width: i64,
}

/// The previous column's cells and the diagonal carried across a column step.
struct Carry<L> {
    left_m: L,
    left_d: L,
    diag_m: L,
    diag_i: L,
    diag_d: L,
}

/// What a row's column steps carry from one to the next, and accumulate.
///
/// Not the row's maximum, which the next renormalisation scales by: only
/// every eighth row's is read, and that row is what the cell buffer holds
/// once the row is done, so it is read back from there ([`row_max`]) rather
/// than folded into three `vmax` a step on every row.
struct Sweep<L> {
    carry: Carry<L>,
    total: L,
}

/// What a row's column steps read and never change.
#[derive(Clone, Copy)]
struct RowConstants<L: Lane> {
    lanes: RowLanes<L>,
    t: TransitionLanes<L>,
    past_end: L,
    front: L,
    /// The lanes whose read ends on this row, for the `SUMMING` steps.
    ends: L::Mask,
}

/// The lanewise maximum of every cell of a row, all three matrices: the row a
/// renormalisation scales by. Every cell is a finite non-negative number (a
/// flushed product of probabilities, or a masked zero), so the maximum is
/// exact in any order and the same number a maximum folded along the steps
/// gave.
#[inline(always)]
fn row_max<L: Lane>(token: L::Token, cells: &[Cells]) -> L {
    let mut max = L::splat(token, 0.0);
    for cell in cells {
        max = max
            .vmax(L::load(token, &cell.m))
            .vmax(L::load(token, &cell.i))
            .vmax(L::load(token, &cell.d));
    }
    max
}

/// Subnormals to zero, as in the strip kernel and for the same reason.
#[inline(always)]
fn flush<L: Lane>(value: L) -> L {
    L::masked_out(value.below(L::splat(value.token(), f32::MIN_POSITIVE)), value)
}

/// One of row 0's cells in one column: zero left of the lane's column 0 and
/// past its haplotype. A function, not a closure, for the reason `splat_at`
/// gives.
#[inline(always)]
fn seed<L: Lane>(gone: L::Mask, keep: L::Mask, cell: L) -> L {
    L::masked_out(gone, L::masked(keep, cell))
}

/// The column steps over `cells` and `columns`, which are cut to the same
/// columns, the first of which is `from`.
///
/// `MASKED` zeroes the lanes whose haplotype ended before the column, which
/// only the columns past the group's shortest haplotype need, and `SUMMING`
/// adds the cells of the lanes whose read ends on this row into the total,
/// leaving out the insertion cell of a lane's haplotype columns `0` and `h`
/// (the crate docs, *Where compair differs from GATK*).
/// Both are constants so that each of the four loops pays only for what its
/// columns need: the mask is a compare, an add and two `and`s per step, and a
/// runtime `summing` was a compare and a branch per step on x86 and, on NEON,
/// a select and a round trip of the total through the stack.
#[inline(always)]
#[allow(clippy::cast_precision_loss, reason = "a column is a few hundred")]
fn steps<L: Lane, const MASKED: bool, const SUMMING: bool>(
    token: L::Token,
    row: RowConstants<L>,
    sweep: &mut Sweep<L>,
    cells: &mut [Cells],
    columns: &[ColumnBlock],
    from: usize,
) {
    debug_assert_eq!(cells.len(), columns.len());
    let t = row.t;
    // The column index as a lane, carried and incremented rather than
    // converted per step. `column as f32` is a `vcvtsi2ss` -- two uops, a
    // false dependency on the destination register and ~5 cycles -- plus a
    // broadcast; one `vaddps` replaces both, and integers this small are
    // exact in `f32`, so the value is the same bit for bit.
    let one = L::splat(token, 1.0);
    let mut column_lane = L::splat(token, from as f32);
    let Sweep { carry, total } = sweep;

    for (cell, column) in cells.iter_mut().zip(columns) {
        let (up_m, up_i, up_d) =
            (L::load(token, &cell.m), L::load(token, &cell.i), L::load(token, &cell.d));
        let prior_v = prior::<L>(
            ColumnLanes {
                base: L::load(token, &column.base),
                converted: L::load(token, &column.converted),
                plain: L::load(token, &column.plain),
                rate: L::load(token, &column.rate),
                unconverted_rate: L::load(token, &column.unconverted),
            },
            row.lanes,
        );

        let m = prior_v
            * (carry.diag_m * t.match_to_match + t.indels_to_match(carry.diag_i, carry.diag_d));
        let i = up_m * t.match_to_insertion + up_i * t.insertion_continuation;
        let d = carry.left_m * t.match_to_deletion + carry.left_d * t.deletion_continuation;
        let (m, i, d) = (flush(m), flush(i), flush(d));
        // `i` needs no mask: past a lane's haplotype its `m` is masked to
        // zero at every row, and `i` reads only the cell above --
        // `up_m * match_to_insertion + up_i * insertion_continuation` -- so a dead
        // lane's `i` starts at zero and stays there. `d` does need one: it
        // reads the cell to its *left*, which at the column just past the
        // haplotype is still live.
        let (m, d) = if MASKED {
            let keep = column_lane.below(row.past_end);
            (L::masked(keep, m), L::masked(keep, d))
        } else {
            (m, d)
        };

        m.store(&mut cell.m);
        i.store(&mut cell.i);
        d.store(&mut cell.d);

        if SUMMING {
            // The strip kernel's form, parentheses and mask included: `f32`
            // addition is not associative, and a lane that does not end here
            // adds an exact zero. A lane's column 0 holds an insertion
            // only on a one-base read's row, which the strip kernel never
            // computes there.
            let inside = row.front.below(column_lane).both((column_lane + one).below(row.past_end));
            *total = *total + L::masked(row.ends, m + L::masked(inside, i));
        }
        if MASKED || SUMMING {
            column_lane = column_lane + one;
        }
        carry.left_m = m;
        carry.left_d = d;
        carry.diag_m = up_m;
        carry.diag_i = up_i;
        carry.diag_d = up_d;
    }
}

/// One row at a time along the shifted columns, every lane its own alignment.
#[allow(
    clippy::too_many_lines,
    reason = "one traversal, and splitting it would hide the band algebra it exists to get right"
)]
#[allow(
    clippy::cast_possible_truncation,
    clippy::cast_precision_loss,
    clippy::cast_possible_wrap,
    clippy::cast_sign_loss,
    reason = "the f32 narrowing is the point of this kernel, and every count here is a few hundred"
)]
#[inline(always)]
pub(crate) fn lanes_kernel<L: Lane, R: Rows<L>>(
    token: L::Token,
    view: LanesView<'_>,
    rows: &R,
    cells: &mut Vec<Cells>,
) -> [Log10Likelihood; LANE_MAX] {
    let impossible = [Log10Likelihood::IMPOSSIBLE; LANE_MAX];
    let (width, read_len) = (view.width, view.rows_len);
    if width == 0 || read_len == 0 {
        return impossible;
    }
    let (o, w) = (view.offset, view.half_width);
    let span = width + 2;
    // Only the cells some row touches are cleared: row 0's band `o - w..=o +
    // w`, and each row's `first - 1..=last + 1`, which over rows
    // `1..=rows_len` stays inside `o - w..=rows_len + o + w + 1`. A group
    // whose lanes' offsets spread far apart has shifted columns well past
    // that (`width` is the furthest lane's haplotype end), and the rest of
    // the buffer is never read, so it may keep an earlier group's cells.
    let touched_from = (o - w).max(0) as usize;
    let touched_to = (read_len as i64 + o + w + 1).min(width as i64 + 1);
    if cells.len() < span {
        cells.resize(span, Cells::default());
    }
    if touched_to >= touched_from as i64
        && let Some(touched) = cells.get_mut(touched_from..=touched_to as usize)
    {
        touched.fill(Cells::default());
    }
    // A slice, not the `Vec`: on the SIMD lane this kernel is inlined into a
    // `#[simd]` closure, where the buffer arrives as a field of the closure
    // rather than as a `noalias` argument, and LLVM then has to assume every
    // store into a row may have moved the `Vec` and reloads its header every
    // column. Locals cannot move.
    let Some(cells) = cells.get_mut(..span) else {
        return impossible;
    };
    let (columns, origin) = (view.columns, view.origin);

    let zero = L::splat(token, 0.0);
    let one = L::splat(token, 1.0);
    let past_end = L::load(token, view.past_end);
    let start = (
        L::load(token, &view.start.m),
        L::load(token, &view.start.i),
        L::load(token, &view.start.d),
    );

    // Row 0, the free start (`Start`): its three cells at every column of the
    // band that lane `k`'s haplotype reaches, which starts at its own column
    // 0, `delta_k`. Left of that, row 0 has to be zero: see `pairs` for why
    // that keeps every row clear there, with the insertion cell of column 0
    // cleared by hand after each row, below.
    let front = L::load(token, view.front);
    let fronts = view.front.map(|front| front as usize);
    let mut crossing = zero;
    let row0_from = (o - w).max(0) as usize;
    let row0_to = (o + w).min(width as i64);
    let row0 = if row0_to >= row0_from as i64 {
        cells.get_mut(row0_from..=row0_to as usize).unwrap_or_default()
    } else {
        &mut []
    };
    for (column, slot) in (row0_from..).zip(row0) {
        let at = L::splat(token, column as f32);
        let (gone, keep) = (at.below(front), at.below(past_end));
        let (m, i, d) =
            (seed(gone, keep, start.0), seed(gone, keep, start.1), seed(gone, keep, start.2));
        m.store(&mut slot.m);
        i.store(&mut slot.i);
        d.store(&mut slot.d);
        crossing = crossing.vmax(m).vmax(i).vmax(d);
    }

    // The last column at which every lane with a haplotype is still live. A
    // lane without one needs no mask: its columns are sentinels and zero
    // rates and its free start is zero, so every one of its cells is a
    // product with a zero whether masked or not.
    let shortest = view
        .past_end
        .iter()
        .filter(|&&past| past > 0.0)
        .fold(f32::INFINITY, |shortest, &past| shortest.min(past - 1.0));
    let shortest = if shortest.is_finite() { shortest as usize } else { width };

    // Each lane's shifts so far, as exact integers in an `f32`.
    let mut exponent = zero;
    // Each lane's read length, for the row compares below: a row number and a
    // length are far below `2^24`, so an `f32` compare of them is exact.
    let mut scratch_lengths = [0.0f32; LANE_MAX];
    for (slot, &r) in scratch_lengths.iter_mut().zip(view.lengths) {
        *slot = r as f32;
    }
    let lengths = L::load(token, &scratch_lengths);
    // The row number in every lane, counted up rather than converted: a
    // `usize` to `f32` conversion is a sign test and a branch on x86-64.
    let mut at = zero;
    let mut total = zero;
    let mut scratch = [0.0f32; LANE_MAX];
    let lanes = L::LANES.min(LANE_MAX);

    for row in 1..=read_len {
        let first = (row as i64 + o - w).max(1);
        let last = (row as i64 + o + w).min(width as i64);
        at = at + one;
        if (row - 1) % STRIP_ROWS == 0 {
            // Only while the lane is still inside its read: the strip kernel
            // never renormalises below the last row, and the total taken
            // there is on the scale of the exponent at that row.
            let ended = lengths.below(at);
            let (lift, shift) = crossing.strip_lift();
            let (lift, shift) = (L::select(ended, one, lift), L::masked_out(ended, shift));
            exponent = exponent + shift;
            // Whether any lane shifted at all.
            let any = L::masked_out(shift.equals(zero), one).horizontal_max() > 0.0;
            // Only the cells this row reads, `first - 1..=last`: left of them
            // nothing is read again, since the band only moves right, and
            // right of them every cell is still zero. Lifting the whole row
            // was ~9% of the batch kernel's cycles on the 3950X.
            let live = if first <= last {
                cells.get_mut(first as usize - 1..=last as usize)
            } else {
                None
            };
            if any && let Some(live) = live {
                for cell in live {
                    (L::load(token, &cell.m) * lift).store(&mut cell.m);
                    (L::load(token, &cell.i) * lift).store(&mut cell.i);
                    (L::load(token, &cell.d) * lift).store(&mut cell.d);
                }
            }
        }

        let Some(
            [
                base,
                spread,
                mismatched,
                match_to_match,
                match_to_insertion,
                match_to_deletion,
                insertion_continuation,
                deletion_continuation,
                indel_to_match,
                insertion_share,
                deletion_share,
                ..,
            ],
        ) = rows.row(token, row)
        else {
            return impossible;
        };

        // Whether some lane's read ends on this row, so the sweep sums it.
        let summing = view.lengths.iter().take(lanes).any(|&r| r == row);
        let constants = RowConstants {
            lanes: RowLanes::new(base, spread, mismatched),
            t: TransitionLanes {
                match_to_match,
                match_to_insertion,
                match_to_deletion,
                insertion_continuation,
                deletion_continuation,
                indel_to_match,
                insertion_share,
                deletion_share,
            },
            past_end,
            front,
            ends: lengths.equals(at),
        };

        let mut running = zero;
        if first <= last {
            let (first, last) = (first as usize, last as usize);
            let Some(before) = cells.get(first - 1) else {
                return impossible;
            };
            let carry = Carry {
                left_m: zero,
                left_d: zero,
                diag_m: L::load(token, &before.m),
                diag_i: L::load(token, &before.i),
                diag_d: L::load(token, &before.d),
            };
            let mut sweep = Sweep { carry, total };

            // Every lane is live up to the shortest haplotype, and the rest
            // of the row is masked; either part may be empty.
            let alive = last.min(shortest).max(first - 1);
            let (Some(band), Some(band_columns)) =
                (cells.get_mut(first..=last), columns.get(first - origin..=last - origin))
            else {
                return impossible;
            };
            let (live_cells, masked_cells) = band.split_at_mut(alive + 1 - first);
            let (live_columns, masked_columns) = band_columns.split_at(alive + 1 - first);
            if summing {
                steps::<L, false, true>(
                    token,
                    constants,
                    &mut sweep,
                    live_cells,
                    live_columns,
                    first,
                );
                steps::<L, true, true>(
                    token,
                    constants,
                    &mut sweep,
                    masked_cells,
                    masked_columns,
                    alive + 1,
                );
            } else {
                steps::<L, false, false>(
                    token,
                    constants,
                    &mut sweep,
                    live_cells,
                    live_columns,
                    first,
                );
                steps::<L, true, false>(
                    token,
                    constants,
                    &mut sweep,
                    masked_cells,
                    masked_columns,
                    alive + 1,
                );
            }
            total = sweep.total;
            // Insertions open on the free start's column 0, which the strip
            // kernel never computes on a row below row 0: a lane whose
            // column 0 is shifted into the band would carry that cell down.
            for (lane, &column) in fronts.iter().enumerate() {
                if (first..=last).contains(&column)
                    && let Some(slot) = cells.get_mut(column).and_then(|cell| cell.i.get_mut(lane))
                {
                    *slot = 0.0;
                }
            }
            if row % STRIP_ROWS == 0
                && let Some(stored) = cells.get(first..=last)
            {
                running = row_max(token, stored);
            }

            // The two cells the next row reads that this one did not write:
            // its own `first - 1`, where the band was clamped at column 1, and
            // `last + 1`, where the band still has room to move right.
            for at in [first - 1, last + 1] {
                if let Some(cell) = cells.get_mut(at) {
                    *cell = Cells::default();
                }
            }
        }
        if row % STRIP_ROWS == 0 {
            crossing = running;
        }
    }

    total.store(&mut scratch);
    let mut shifts = [0.0f32; LANE_MAX];
    exponent.store(&mut shifts);
    let mut out = impossible;
    for lane in 0..lanes {
        let (Some(sum), Some(shift)) = (scratch.get(lane).copied(), shifts.get(lane).copied())
        else {
            continue;
        };
        if sum > 0.0
            && let Some(slot) = out.get_mut(lane)
        {
            *slot = Log10Likelihood::new(
                f64::from(sum).log10() - f64::from(shift) * core::f64::consts::LOG10_2,
            );
        }
    }
    out
}
