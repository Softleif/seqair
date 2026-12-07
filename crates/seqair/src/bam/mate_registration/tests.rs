//! Mate registration against a generator that builds the truth: a molecule
//! (template plus the adapters a short fragment reads into), two mates cut
//! from it and maybe trimmed at their 5' ends, and an aligner that spells each
//! mate its own way — gapped, clipped at the indel, or ungapped through it, a
//! tandem repeat's tract-length difference included. The true offset is known
//! from the cut, never from the alignments.
//!
//! Every oracle reads the stored bases, qualities and CIGARs itself; none
//! calls into the module under test. The properties on a de Bruijn universe
//! (no four bases recur) pin the outcome exactly, because there no offset but
//! the true one, and no shift of the template, can score above 3.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    clippy::cast_possible_truncation,
    clippy::cast_possible_wrap,
    clippy::cast_sign_loss,
    reason = "test code"
)]

use super::*;
use crate::bam::MateFields;
use crate::bam::cigar::{CigarOp, CigarOpType, calc_matches_indels, compute_end_pos};
use crate::bam::test_util::{ri, tid};
use hegel::prelude::*;
use seqair_types::{BamFlags, IupacBase, MappingQuality, Pos0};
use std::ops::RangeInclusive;

/// Cases per property; `SEQAIR_PINNED_CASES` overrides it.
const CASES: u64 = 1000;

/// Where the template starts on the reference; far enough from zero that an
/// adapter aligned leftwards stays on it.
const BASE0: i64 = 10_000;
const ACGT: [IupacBase; 4] = [IupacBase::A, IupacBase::C, IupacBase::G, IupacBase::T];
const NOT_ACGT: [IupacBase; 12] = [
    IupacBase::Eq,
    IupacBase::M,
    IupacBase::R,
    IupacBase::S,
    IupacBase::V,
    IupacBase::W,
    IupacBase::Y,
    IupacBase::H,
    IupacBase::K,
    IupacBase::D,
    IupacBase::B,
    IupacBase::N,
];
const MAX_READ: u32 = 300;
const NO_QUAL: u8 = 0xFF;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Side {
    Forward,
    Reverse,
}

impl Side {
    fn i(self) -> usize {
        match self {
            Side::Forward => 0,
            Side::Reverse => 1,
        }
    }
}

/// The template's difference from the reference, in template coordinates.
/// Both kinds leave at least one reference-matching template base on each
/// side.
#[derive(Debug, Clone, Copy)]
enum Indel {
    /// Template bases `at..at + len` are not in the reference.
    Insertion { at: u32, len: u32 },
    /// `len` reference bases are missing from the template before `at`.
    Deletion { at: u32, len: u32 },
}

impl Indel {
    fn len(self) -> u32 {
        match self {
            Indel::Insertion { len, .. } | Indel::Deletion { len, .. } => len,
        }
    }
}

/// Where template base `t` truly lies on the reference.
fn true_ref(indel: Option<Indel>, t: u32) -> Option<i64> {
    let t64 = i64::from(t);
    match indel {
        None => Some(BASE0 + t64),
        Some(Indel::Insertion { at, .. }) if t < at => Some(BASE0 + t64),
        Some(Indel::Insertion { at, len }) if t < at + len => None,
        Some(Indel::Insertion { len, .. }) => Some(BASE0 + t64 - i64::from(len)),
        Some(Indel::Deletion { at, .. }) if t < at => Some(BASE0 + t64),
        Some(Indel::Deletion { len, .. }) => Some(BASE0 + t64 + i64::from(len)),
    }
}

/// How the aligner spells the indel in one mate.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Spelling {
    /// With the indel in the CIGAR.
    Gapped,
    /// Soft-clipping everything past the indel.
    ClipBeyond,
    /// Straight through it, the far side misplaced by the indel's length.
    Ungapped,
}

/// Which side of the indel an aligner that hides it keeps in place.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Anchor {
    Start,
    End,
}

#[derive(Debug, Clone, Copy)]
struct Aligner {
    spelling: Spelling,
    anchor: Anchor,
    /// How many read-through bases next to the template it aligns as matches.
    adapter_aligned: u32,
    lead_clip: u32,
    trail_clip: u32,
    /// `Some(seed)`: each M block written as runs of `=` and `X`.
    eqx: Option<u64>,
    /// Deletions written as reference skips (`N`).
    refskip: bool,
    /// A `P` before every insertion and deletion.
    pad: bool,
}

const PLAIN: Aligner = Aligner {
    spelling: Spelling::Gapped,
    anchor: Anchor::Start,
    adapter_aligned: 0,
    lead_clip: 0,
    trail_clip: 0,
    eqx: None,
    refskip: false,
    pad: false,
};

/// How BWA aligns a tract-length variant: each mate gapless and anchored on
/// its own flank.
const BWA: [Aligner; 2] = [
    Aligner { spelling: Spelling::Ungapped, anchor: Anchor::Start, ..PLAIN },
    Aligner { spelling: Spelling::Ungapped, anchor: Anchor::End, ..PLAIN },
];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Qual {
    /// `QUAL` `*`: every byte 0xFF.
    Missing,
    Uniform(u8),
}

#[derive(Debug, Clone, Copy)]
enum EditKind {
    /// Another A/C/G/T, `by` steps on.
    Substitute(u8),
    /// `N`, an ambiguity code or `=`.
    Base(IupacBase),
    /// This base quality (ignored for a read without qualities).
    Quality(u8),
}

#[derive(Debug, Clone, Copy)]
struct Edit {
    side: Side,
    /// A stored-read index, taken modulo the read's length.
    at: u32,
    kind: EditKind,
}

/// The same wrong base in both mates: at forward index `at` and at the
/// reverse index offset `truth + shift` pairs with it. Errors that line up
/// under a wrong offset make it look like a variant the molecule carries.
#[derive(Debug, Clone, Copy)]
struct Coincident {
    at: u32,
    shift: i64,
    by: u8,
}

#[derive(Debug, Clone)]
struct Case {
    /// Read lengths before trimming, and the template length.
    forward_len: u32,
    reverse_len: u32,
    template_len: u32,
    /// Bases removed from each read's 5' end before alignment: the forward
    /// mate's first stored bases, the reverse mate's last ones.
    trim: [u32; 2],
    /// `[left adapter: reverse_len][template][right adapter: forward_len]`.
    /// Untrimmed, the forward mate reads `universe[reverse_len..][..forward_len]`
    /// and the reverse mate `universe[template_len..][..reverse_len]`.
    universe: Vec<IupacBase>,
    indel: Option<Indel>,
    aligners: [Aligner; 2],
    quals: [Qual; 2],
    edits: Vec<Edit>,
    coincident: Vec<Coincident>,
}

impl Case {
    fn clean(
        forward_len: u32,
        reverse_len: u32,
        template_len: u32,
        universe: Vec<IupacBase>,
    ) -> Self {
        Self {
            forward_len,
            reverse_len,
            template_len,
            trim: [0, 0],
            universe,
            indel: None,
            aligners: [PLAIN, PLAIN],
            quals: [Qual::Uniform(30); 2],
            edits: vec![],
            coincident: vec![],
        }
    }

    fn stored_len(&self, side: Side) -> u32 {
        match side {
            Side::Forward => self.forward_len - self.trim[0],
            Side::Reverse => self.reverse_len - self.trim[1],
        }
    }

    /// The universe index of the stored read's first base.
    fn universe_start(&self, side: Side) -> u32 {
        match side {
            Side::Forward => self.reverse_len + self.trim[0],
            Side::Reverse => self.template_len,
        }
    }

    fn true_offset(&self) -> i64 {
        i64::from(self.template_len) - i64::from(self.reverse_len) - i64::from(self.trim[0])
    }

    /// The stored indices of `side` that read template.
    fn truth_template(&self, side: Side) -> Range<QPos> {
        let (start, len) = (self.universe_start(side), self.stored_len(side));
        let template = self.reverse_len..self.reverse_len + self.template_len;
        let reads: Vec<u32> = (0..len).filter(|i| template.contains(&(start + i))).collect();
        match (reads.first(), reads.last()) {
            (Some(&a), Some(&b)) => QPos::new(a)..QPos::new(b + 1),
            _ => QPos::ZERO..QPos::ZERO,
        }
    }

    fn template_pos(&self, u: u32) -> Option<u32> {
        (self.reverse_len..self.reverse_len + self.template_len)
            .contains(&u)
            .then(|| u - self.reverse_len)
    }

    /// The reference position the aligner gives each stored base of `side`.
    fn positions(&self, side: Side) -> Vec<Option<i64>> {
        let al = self.aligners[side.i()];
        let (start, len) = (self.universe_start(side), self.stored_len(side));
        let t_of = |i: u32| self.template_pos(start + i);
        let gapped: Vec<Option<i64>> = (0..len).map(|i| true_ref(self.indel, t_of(i)?)).collect();
        let any = |v: &[Option<i64>]| v.iter().any(Option::is_some);
        let spelled: Vec<Option<i64>> = match (al.spelling, self.indel) {
            (Spelling::Gapped, _) | (_, None) => gapped.clone(),
            (Spelling::ClipBeyond, Some(indel)) => {
                let keeps = |t: u32| match (indel, al.anchor) {
                    (Indel::Insertion { at, .. } | Indel::Deletion { at, .. }, Anchor::Start) => {
                        t < at
                    }
                    (Indel::Insertion { at, len }, Anchor::End) => t >= at + len,
                    (Indel::Deletion { at, .. }, Anchor::End) => t >= at,
                };
                (0..len).map(|i| true_ref(self.indel, t_of(i).filter(|&t| keeps(t))?)).collect()
            }
            (Spelling::Ungapped, Some(_)) => {
                let placed = |i: &u32| gapped[*i as usize].is_some();
                let anchor = match al.anchor {
                    Anchor::Start => (0..len).find(placed),
                    Anchor::End => (0..len).rev().find(placed),
                };
                match anchor {
                    Some(anchor) => {
                        let p = gapped[anchor as usize].unwrap();
                        (0..len)
                            .map(|i| t_of(i).map(|_| p + i64::from(i) - i64::from(anchor)))
                            .collect()
                    }
                    None => gapped.clone(),
                }
            }
        };
        let mut spelled = if any(&spelled) { spelled } else { gapped.clone() };
        let template: Vec<u32> = (0..len).filter(|&i| t_of(i).is_some()).collect();
        if let (Some(&first), Some(&last)) = (template.first(), template.last()) {
            for i in 0..len {
                if t_of(i).is_some() {
                    continue;
                }
                let (anchor, distance) =
                    if i < first { (first, first - i) } else { (last, i - last) };
                if distance <= al.adapter_aligned
                    && let Some(p) = spelled[anchor as usize]
                {
                    spelled[i as usize] = Some(p + i64::from(i) - i64::from(anchor));
                }
            }
        }
        let mut clipped = spelled.clone();
        for (i, p) in clipped.iter_mut().enumerate() {
            let i = i as u32;
            if i < al.lead_clip || i + al.trail_clip >= len {
                *p = None;
            }
        }
        if any(&clipped) {
            clipped
        } else if any(&spelled) {
            spelled
        } else {
            // Nothing the model places (all adapter, or all inserted): aligned
            // ungapped where the bases would lie without the indel.
            (0..len)
                .map(|i| Some(BASE0 + i64::from(start + i) - i64::from(self.reverse_len)))
                .collect()
        }
    }

    fn reads(&self) -> [(Vec<IupacBase>, Vec<u8>); 2] {
        let cut = |side: Side| {
            let (start, len) = (self.universe_start(side) as usize, self.stored_len(side) as usize);
            let seq = self.universe[start..start + len].to_vec();
            let q = match self.quals[side.i()] {
                Qual::Missing => NO_QUAL,
                Qual::Uniform(q) => q,
            };
            (seq, vec![q; len])
        };
        let mut reads = [cut(Side::Forward), cut(Side::Reverse)];
        for c in &self.coincident {
            let [(f, _), (r, _)] = &mut reads;
            let j = c.at as usize % f.len();
            let k = j as i64 - (self.true_offset() + c.shift);
            if let Some(k) = usize::try_from(k).ok().filter(|&k| k < r.len()) {
                let x = rotate(f[j], c.by);
                f[j] = x;
                r[k] = x;
            }
        }
        for e in &self.edits {
            let missing = self.quals[e.side.i()] == Qual::Missing;
            let (seq, qual) = &mut reads[e.side.i()];
            let at = e.at as usize % seq.len();
            match e.kind {
                EditKind::Substitute(by) => seq[at] = rotate(seq[at], by),
                EditKind::Base(b) => seq[at] = b,
                EditKind::Quality(q) if !missing => qual[at] = q,
                EditKind::Quality(_) => {}
            }
        }
        reads
    }
}

fn rotate(b: IupacBase, by: u8) -> IupacBase {
    let i = ACGT.iter().position(|&x| x == b).unwrap_or(0);
    ACGT[(i + usize::from(by)) % 4]
}

/// A CIGAR spelling `positions`: unplaced bases outside the placed ones are
/// soft clips, inside them insertions; jumps are deletions.
fn cigar_from_positions(positions: &[Option<i64>], al: &Aligner) -> (i64, Vec<CigarOp>) {
    let first = positions.iter().position(Option::is_some).expect("a placed base");
    let last = positions.iter().rposition(Option::is_some).expect("a placed base");
    let mut ops = Vec::new();
    let mut eqx = al.eqx.map(|seed| seed | 1);
    let mut push = |op: CigarOpType, len: usize| {
        if len == 0 {
            return;
        }
        let len = len as u32;
        match (op, eqx.as_mut()) {
            (CigarOpType::Match, Some(x)) => {
                let mut left = len;
                let mut equal = true;
                while left > 0 {
                    *x ^= *x << 13;
                    *x ^= *x >> 7;
                    *x ^= *x << 17;
                    let piece = (1 + (*x % 8) as u32).min(left);
                    let ty = if equal { CigarOpType::SeqMatch } else { CigarOpType::SeqMismatch };
                    ops.push(CigarOp::new(ty, piece));
                    equal = !equal;
                    left -= piece;
                }
            }
            (CigarOpType::Deletion, _) => {
                if al.pad {
                    ops.push(CigarOp::new(CigarOpType::Padding, 2));
                }
                let ty = if al.refskip { CigarOpType::RefSkip } else { CigarOpType::Deletion };
                ops.push(CigarOp::new(ty, len));
            }
            (CigarOpType::Insertion, _) => {
                if al.pad {
                    ops.push(CigarOp::new(CigarOpType::Padding, 2));
                }
                ops.push(CigarOp::new(op, len));
            }
            _ => ops.push(CigarOp::new(op, len)),
        }
    };
    push(CigarOpType::SoftClip, first);
    let (mut prev, mut ins, mut m) = (None::<i64>, 0usize, 0usize);
    for p in &positions[first..=last] {
        match *p {
            None => {
                push(CigarOpType::Match, std::mem::take(&mut m));
                ins += 1;
            }
            Some(p) => {
                if let Some(q) = prev {
                    assert!(p > q, "positions must increase");
                    let gap = (p - q - 1) as usize;
                    if ins > 0 || gap > 0 {
                        push(CigarOpType::Match, std::mem::take(&mut m));
                        push(CigarOpType::Insertion, std::mem::take(&mut ins));
                        push(CigarOpType::Deletion, gap);
                    }
                }
                m += 1;
                prev = Some(p);
            }
        }
    }
    push(CigarOpType::Match, m);
    push(CigarOpType::SoftClip, positions.len() - 1 - last);
    (positions[first].unwrap(), ops)
}

/// Where the two records go in the store, and flag bits registration must
/// ignore.
#[derive(Debug, Clone, Copy, Default)]
struct Layout {
    reverse_first: bool,
    forward_is_read2: bool,
    /// Any of proper pair (0x2), mate reverse (0x20), QC fail (0x200) and
    /// duplicate (0x400).
    extra_flags: u16,
    /// Unpaired records pushed around the mates.
    filler: u8,
}

/// A change to a built pair that registration must refuse.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Tweak {
    /// The forward mate's mate position points elsewhere, so they do not link.
    Unlinked,
    SameStrand {
        reverse: bool,
    },
    HardClip {
        side: Side,
        at_start: bool,
    },
    NoSequence(Side),
    NoAlignedBlock(Side),
    /// Move the forward mate's alignment this far right.
    MoveForward(i64),
}

struct Built {
    store: RecordStore,
    forward: RecordIdx,
    reverse: RecordIdx,
    seqs: [Vec<IupacBase>; 2],
    quals: [Vec<u8>; 2],
    cigars: [Vec<CigarOp>; 2],
    starts: [i64; 2],
}

impl Built {
    fn register(&self, params: &RegistrationParams) -> MateRegistration {
        self.store.register_mate(self.forward, params)
    }
}

fn build(case: &Case, layout: Layout, tweaks: &[Tweak]) -> Built {
    let [(mut fseq, mut fqual), (mut rseq, mut rqual)] = case.reads();
    let (fstart, mut fcigar) =
        cigar_from_positions(&case.positions(Side::Forward), &case.aligners[0]);
    let (rstart, mut rcigar) =
        cigar_from_positions(&case.positions(Side::Reverse), &case.aligners[1]);
    let (mut frev, mut rrev) = (false, true);
    let mut fstart = fstart;
    let mut unlinked = false;
    for &tweak in tweaks {
        match tweak {
            Tweak::Unlinked => unlinked = true,
            Tweak::SameStrand { reverse } => (frev, rrev) = (reverse, reverse),
            Tweak::HardClip { side, at_start } => {
                let cigar = if side == Side::Forward { &mut fcigar } else { &mut rcigar };
                let h = CigarOp::new(CigarOpType::HardClip, 5);
                if at_start {
                    cigar.insert(0, h);
                } else {
                    cigar.push(h);
                }
            }
            Tweak::NoSequence(side) => {
                let (seq, qual) = if side == Side::Forward {
                    (&mut fseq, &mut fqual)
                } else {
                    (&mut rseq, &mut rqual)
                };
                seq.clear();
                qual.clear();
            }
            Tweak::NoAlignedBlock(side) => {
                let (cigar, len) = if side == Side::Forward {
                    (&mut fcigar, case.stored_len(Side::Forward))
                } else {
                    (&mut rcigar, case.stored_len(Side::Reverse))
                };
                let hard: Vec<CigarOp> = cigar
                    .iter()
                    .copied()
                    .filter(|op| op.op_type() == CigarOpType::HardClip)
                    .collect();
                *cigar = vec![CigarOp::new(CigarOpType::SoftClip, len)];
                cigar.extend(hard);
            }
            Tweak::MoveForward(by) => fstart = (fstart + by).max(0),
        }
    }
    let fpos0 = Pos0::new(u32::try_from(fstart).unwrap()).unwrap();
    let rpos0 = Pos0::new(u32::try_from(rstart).unwrap()).unwrap();
    let fmate = if unlinked { Pos0::new(rpos0.as_u32() + 1).unwrap() } else { rpos0 };
    let pair_flags = |reverse: bool, read2: bool| {
        0x1 | layout.extra_flags | if read2 { 0x80 } else { 0x40 } | if reverse { 0x10 } else { 0 }
    };
    let filler_cigar = [CigarOp::new(CigarOpType::Match, 4)];
    let filler = (&b"filler"[..], fpos0, fpos0, 0u16, &filler_cigar[..], &ACGT[..], &[30u8; 4][..]);
    let forward = (
        &b"frag"[..],
        fpos0,
        fmate,
        pair_flags(frev, layout.forward_is_read2),
        &fcigar[..],
        &fseq[..],
        &fqual[..],
    );
    let reverse = (
        &b"frag"[..],
        rpos0,
        fpos0,
        pair_flags(rrev, !layout.forward_is_read2),
        &rcigar[..],
        &rseq[..],
        &rqual[..],
    );
    let (first, second) =
        if layout.reverse_first { (reverse, forward) } else { (forward, reverse) };
    let mut order = Vec::new();
    order.extend((layout.filler > 0).then_some(filler));
    order.push(first);
    order.extend((1..layout.filler).map(|_| filler));
    order.push(second);
    let mut store = RecordStore::new();
    let mut mates = Vec::new();
    for (qname, pos, mate_pos, flags, cigar, seq, qual) in order {
        let (matching, indels) = calc_matches_indels(cigar);
        let idx = store
            .push_fields(
                pos,
                compute_end_pos(pos, cigar).unwrap(),
                BamFlags::from(flags),
                MappingQuality::from_byte(60),
                matching,
                indels,
                qname,
                cigar,
                seq,
                qual,
                &[],
                Some(tid(0)),
                MateFields { tid: Some(tid(0)), pos: Some(mate_pos), template_len: None },
                &mut (),
            )
            .unwrap()
            .unwrap();
        if qname == b"frag" {
            mates.push(idx);
        }
    }
    let (forward, reverse) =
        if layout.reverse_first { (mates[1], mates[0]) } else { (mates[0], mates[1]) };
    let linked = store.link_mates().pairs;
    assert_eq!(linked, u32::from(!unlinked), "the mates link unless unlinked");
    Built {
        store,
        forward,
        reverse,
        seqs: [fseq, rseq],
        quals: [fqual, rqual],
        cigars: [fcigar, rcigar],
        starts: [fstart, rstart],
    }
}

// ---------------------------------------------------------------------------
// Oracles: read the built records, never the module under test.

/// What the bases say about one offset.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
struct Evidence {
    agreements: u32,
    mismatches: u32,
}

impl Evidence {
    fn compared(self) -> u32 {
        self.agreements + self.mismatches
    }

    fn score(self) -> i64 {
        i64::from(self.agreements) - 3 * i64::from(self.mismatches)
    }
}

/// The bases at offset `d`; `None` when the reads do not overlap there.
fn evidence(built: &Built, d: i64, params: &RegistrationParams) -> Option<Evidence> {
    let [f, r] = &built.seqs;
    let [fq, rq] = &built.quals;
    let good = |q: u8| q == NO_QUAL || q >= params.min_base_quality.as_byte();
    let mut out = None::<Evidence>;
    for j in 0..f.len() as i64 {
        let k = j - d;
        if k < 0 || k >= r.len() as i64 {
            continue;
        }
        let e = out.get_or_insert_default();
        let (a, b) = (f[j as usize], r[k as usize]);
        if !(ACGT.contains(&a) && ACGT.contains(&b)) {
            continue;
        }
        if good(fq[j as usize]) && good(rq[k as usize]) {
            if a == b {
                e.agreements += 1;
            } else {
                e.mismatches += 1;
            }
        }
    }
    out
}

/// The lead that refutes an offset: `max(min_score, 4)`.
fn bar(params: &RegistrationParams) -> i64 {
    i64::from(params.min_score).max(4)
}

/// The lead of offset `b` over offset `d`: their difference of scores over
/// the forward positions both pair at which either disagrees.
fn lead(built: &Built, b: i64, d: i64, params: &RegistrationParams) -> i64 {
    let [f, r] = &built.seqs;
    let [fq, rq] = &built.quals;
    let good = |q: u8| q == NO_QUAL || q >= params.min_base_quality.as_byte();
    // Forward `j`'s score at offset `d` (`+1`, `-3`, or 0 when not compared),
    // `None` when `d` does not pair it.
    let at = |j: usize, d: i64| -> Option<i64> {
        let k = usize::try_from(j as i64 - d).ok().filter(|&k| k < r.len())?;
        let compared = ACGT.contains(&f[j]) && ACGT.contains(&r[k]) && good(fq[j]) && good(rq[k]);
        Some(match (compared, f[j] == r[k]) {
            (false, _) => 0,
            (true, true) => 1,
            (true, false) => -3,
        })
    };
    (0..f.len())
        .filter_map(|j| Some((at(j, b)?, at(j, d)?)))
        .filter(|&(sb, sd)| sb < 0 || sd < 0)
        .map(|(sb, sd)| sb - sd)
        .sum()
}

fn refutes(built: &Built, b: i64, d: i64, params: &RegistrationParams) -> bool {
    lead(built, b, d, params) >= bar(params)
}

/// At most how many base errors a case's reads carry: its substitutions, and
/// two per pair of coincident errors.
fn base_errors(case: &Case) -> i64 {
    let substitutions =
        case.edits.iter().filter(|e| matches!(e.kind, EditKind::Substitute(_))).count();
    (substitutions + 2 * case.coincident.len()) as i64
}

fn is_aligned(op: CigarOpType) -> bool {
    matches!(op, CigarOpType::Match | CigarOpType::SeqMatch | CigarOpType::SeqMismatch)
}

/// `(reference - query)` at the start of every aligned block.
fn block_diagonals(start: i64, cigar: &[CigarOp]) -> Vec<i64> {
    let (mut reference, mut query) = (start, 0i64);
    let mut out = Vec::new();
    for op in cigar {
        let len = i64::from(op.len());
        match op.op_type() {
            ty if is_aligned(ty) => {
                if len > 0 {
                    out.push(reference - query);
                }
                reference += len;
                query += len;
            }
            CigarOpType::Insertion | CigarOpType::SoftClip => query += len,
            CigarOpType::Deletion | CigarOpType::RefSkip => reference += len,
            _ => {}
        }
    }
    out
}

/// The offsets the two CIGARs imply, one per pair of aligned blocks.
fn implied_offsets(built: &Built) -> Vec<i64> {
    let f = block_diagonals(built.starts[0], &built.cigars[0]);
    let r = block_diagonals(built.starts[1], &built.cigars[1]);
    let mut out: Vec<i64> = f.iter().flat_map(|f| r.iter().map(move |r| r - f)).collect();
    out.sort_unstable();
    out.dedup();
    out
}

fn considered(built: &Built, d: i64, params: &RegistrationParams) -> bool {
    let max_shift = i64::from(params.max_shift);
    evidence(built, d, params).is_some()
        && implied_offsets(built).iter().any(|c| (d - c).abs() <= max_shift)
}

/// The aligned (M/=/X) query indices of `cigar` inside `within`.
fn aligned_within(cigar: &[CigarOp], within: Range<i64>) -> i64 {
    let mut query = 0i64;
    let mut out = 0;
    for op in cigar {
        let len = i64::from(op.len());
        match op.op_type() {
            ty if is_aligned(ty) => {
                out += (query..query + len).filter(|q| within.contains(q)).count() as i64;
                query += len;
            }
            CigarOpType::Insertion | CigarOpType::SoftClip => query += len,
            _ => {}
        }
    }
    out
}

/// The most read-through bases either mate aligns, at offset `d`.
fn aligned_read_through(built: &Built, d: i64) -> i64 {
    let f_len = built.seqs[0].len() as i64;
    let r_len = built.seqs[1].len() as i64;
    let forward = aligned_within(&built.cigars[0], d + r_len..f_len);
    let reverse = aligned_within(&built.cigars[1], 0..-d);
    forward.max(reverse)
}

/// A mate's alignment extended by its soft clips, both ends inclusive.
fn clip_extended(start: i64, cigar: &[CigarOp]) -> (i64, i64) {
    let clips = |ops: &mut dyn Iterator<Item = &CigarOp>| -> i64 {
        ops.take_while(|op| matches!(op.op_type(), CigarOpType::SoftClip | CigarOpType::HardClip))
            .filter(|op| op.op_type() == CigarOpType::SoftClip)
            .map(|op| i64::from(op.len()))
            .sum()
    };
    let ref_len: i64 = cigar
        .iter()
        .filter(|op| {
            is_aligned(op.op_type())
                || matches!(op.op_type(), CigarOpType::Deletion | CigarOpType::RefSkip)
        })
        .map(|op| i64::from(op.len()))
        .sum();
    (start - clips(&mut cigar.iter()), start + ref_len.max(1) - 1 + clips(&mut cigar.iter().rev()))
}

/// The outcome when no offset reaches `min_score`.
fn expected_no_fit(built: &Built, params: &RegistrationParams) -> MateRegistration {
    let (f_first, f_last) = clip_extended(built.starts[0], &built.cigars[0]);
    let (r_first, r_last) = clip_extended(built.starts[1], &built.cigars[1]);
    if f_last < r_first {
        return MateRegistration::Apart;
    }
    if r_last < f_first {
        return MateRegistration::Outward;
    }
    let enough = implied_offsets(built)
        .iter()
        .any(|&d| evidence(built, d, params).is_some_and(|e| e.compared() >= params.min_score));
    if enough { MateRegistration::Inconsistent } else { MateRegistration::TooShort }
}

// ---------------------------------------------------------------------------
// Sequences.

fn xorshift(seed: u64) -> impl FnMut() -> u64 {
    let mut x = seed | 1;
    move || {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        x
    }
}

fn xorshift_bases(seed: u64, len: usize) -> Vec<IupacBase> {
    let mut next = xorshift(seed);
    (0..len).map(|_| ACGT[(next() >> 62) as usize]).collect()
}

const DE_BRUIJN_ORDER: usize = 4;
/// The longest universe without a repeated four-base word.
const UNIQUE: u32 = 259;

/// A cyclic de Bruijn sequence of order 4 over 0..4: every four-symbol word
/// occurs exactly once in its 256 symbols, read around the cycle.
fn de_bruijn_cycle() -> Vec<u8> {
    const K: usize = DE_BRUIJN_ORDER;
    fn step(t: usize, p: usize, a: &mut [u8; K + 1], out: &mut Vec<u8>) {
        if t > K {
            if K.is_multiple_of(p) {
                out.extend_from_slice(&a[1..=p]);
            }
        } else {
            a[t] = a[t - p];
            step(t + 1, p, a, out);
            for j in a[t - p] + 1..4 {
                a[t] = j;
                step(t + 1, t, a, out);
            }
        }
    }
    let mut out = Vec::with_capacity(256);
    step(1, 1, &mut [0; K + 1], &mut out);
    out
}

/// `len` (at most 259) bases of the cycle from `rotation` on, relabelled by
/// `labels`: no four consecutive bases occur twice. Two runs of `m` bases at
/// different places then disagree at least every fourth base, so comparing
/// them scores at most `m - 4 * (m / 4) <= 3`.
fn unique_bases(rotation: usize, labels: [IupacBase; 4], len: usize) -> Vec<IupacBase> {
    let cycle = de_bruijn_cycle();
    assert!(len < cycle.len() + DE_BRUIJN_ORDER);
    (0..len).map(|i| labels[usize::from(cycle[(rotation + i) % cycle.len()])]).collect()
}

/// A tandem repeat laid over the universe.
#[derive(Debug, Clone)]
struct Tract {
    /// Universe index of its first base.
    start: u32,
    len: u32,
    unit: Vec<IupacBase>,
    /// Positions within the tract changed `by` steps: a diverged copy.
    diverged: Vec<(u32, u8)>,
}

impl Tract {
    fn lay(&self, universe: &mut [IupacBase]) {
        for i in 0..self.len {
            if let Some(b) = universe.get_mut((self.start + i) as usize) {
                *b = self.unit[i as usize % self.unit.len()];
            }
        }
        for &(at, by) in &self.diverged {
            let at = (self.start + at % self.len.max(1)) as usize;
            if let Some(b) = universe.get_mut(at) {
                *b = rotate(*b, by);
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Generators.

fn draw_params(tc: &TestCase) -> RegistrationParams {
    match tc.draw(gs::integers::<u8>().max_value(2)) {
        0 => RegistrationParams::default(),
        1 => RegistrationParams {
            min_score: tc.draw(gs::integers::<u32>().max_value(40)),
            rival_score: tc.draw(gs::integers::<u32>().max_value(40)),
            min_base_quality: BaseQuality::from_byte(tc.draw(gs::integers::<u8>().max_value(60))),
            max_shift: tc.draw(gs::integers::<u32>().max_value(200)),
        },
        _ => RegistrationParams {
            min_score: tc.draw(gs::sampled_from(vec![0, 1, 12, u32::MAX])),
            rival_score: tc.draw(gs::sampled_from(vec![0, 1, 8, u32::MAX])),
            min_base_quality: BaseQuality::from_byte(
                tc.draw(gs::sampled_from(vec![0u8, 20, 93, 254, NO_QUAL])),
            ),
            max_shift: tc.draw(gs::sampled_from(vec![0, 1, 64, MAX_READ, u32::MAX])),
        },
    }
}

/// Drawn parameters with `min_score` and `rival_score` raised to at least
/// the given floors.
fn draw_params_at_least(tc: &TestCase, min_score: u32, rival_score: u32) -> RegistrationParams {
    let p = draw_params(tc);
    RegistrationParams {
        min_score: p.min_score.max(min_score),
        rival_score: p.rival_score.max(rival_score),
        ..p
    }
}

fn draw_layout(tc: &TestCase) -> Layout {
    let flags = tc.draw(gs::integers::<u8>().max_value(15));
    Layout {
        reverse_first: tc.draw(gs::booleans()),
        forward_is_read2: tc.draw(gs::booleans()),
        extra_flags: [0x2u16, 0x20, 0x200, 0x400]
            .iter()
            .enumerate()
            .filter(|(i, _)| flags & (1 << i) != 0)
            .map(|(_, f)| f)
            .sum(),
        filler: tc.draw(gs::integers::<u8>().max_value(3)),
    }
}

fn draw_aligner(tc: &TestCase, read_len: u32) -> Aligner {
    Aligner {
        spelling: tc.draw(gs::sampled_from(vec![
            Spelling::Gapped,
            Spelling::ClipBeyond,
            Spelling::Ungapped,
        ])),
        anchor: if tc.draw(gs::booleans()) { Anchor::Start } else { Anchor::End },
        adapter_aligned: if tc.draw(gs::weighted_booleans(0.2)) {
            tc.draw(gs::integers::<u32>().max_value(read_len))
        } else {
            tc.draw(gs::integers::<u32>().max_value(12))
        },
        lead_clip: tc.draw(gs::integers::<u32>().max_value(read_len)),
        trail_clip: tc.draw(gs::integers::<u32>().max_value(read_len)),
        eqx: tc.draw(gs::optional(gs::integers::<u64>())),
        refskip: tc.draw(gs::booleans()),
        pad: tc.draw(gs::booleans()),
    }
}

/// Template length and trims such that both stored reads hold template.
fn draw_template_and_trims(
    tc: &TestCase,
    forward_len: u32,
    reverse_len: u32,
    template: RangeInclusive<u32>,
    trims: bool,
) -> (u32, [u32; 2]) {
    let template_len =
        tc.draw(gs::integers::<u32>().min_value(*template.start()).max_value(*template.end()));
    if !trims || !tc.draw(gs::weighted_booleans(0.3)) {
        return (template_len, [0, 0]);
    }
    let trim_f = tc.draw(gs::integers::<u32>().max_value(forward_len.min(template_len) - 1));
    let trim_r =
        tc.draw(gs::integers::<u32>().max_value(reverse_len.min(template_len - trim_f) - 1));
    (template_len, [trim_f, trim_r])
}

fn draw_quals(tc: &TestCase, params: &RegistrationParams) -> [Qual; 2] {
    let draw = || match tc.draw(gs::integers::<u8>().max_value(3)) {
        0 => Qual::Uniform(30),
        1 => Qual::Missing,
        2 => Qual::Uniform(tc.draw(
            gs::integers::<u8>().min_value(params.min_base_quality.as_byte().min(93)).max_value(93),
        )),
        _ => Qual::Uniform(tc.draw(gs::integers::<u8>().max_value(93))),
    };
    [draw(), draw()]
}

/// Qualities that pass `min_base_quality` everywhere.
fn draw_passing_quals(tc: &TestCase, params: &RegistrationParams) -> [Qual; 2] {
    let min = params.min_base_quality.as_byte();
    let draw = || {
        if min > 93 || tc.draw(gs::booleans()) {
            Qual::Missing
        } else {
            Qual::Uniform(tc.draw(gs::integers::<u8>().min_value(min).max_value(93)))
        }
    };
    [draw(), draw()]
}

fn draw_side(tc: &TestCase) -> Side {
    if tc.draw(gs::booleans()) { Side::Forward } else { Side::Reverse }
}

fn draw_edits(tc: &TestCase) -> Vec<Edit> {
    let n = tc.draw(gs::integers::<usize>().max_value(8));
    (0..n)
        .map(|_| Edit {
            side: draw_side(tc),
            at: tc.draw(gs::integers::<u32>().max_value(MAX_READ)),
            kind: match tc.draw(gs::integers::<u8>().max_value(2)) {
                0 => EditKind::Substitute(tc.draw(gs::integers::<u8>().min_value(1).max_value(3))),
                1 => EditKind::Base(tc.draw(gs::sampled_from(NOT_ACGT.to_vec()))),
                _ => EditKind::Quality(tc.draw(gs::integers::<u8>().max_value(93))),
            },
        })
        .collect()
}

fn draw_coincident(tc: &TestCase, unit: Option<u32>, indel: Option<Indel>) -> Vec<Coincident> {
    let n = tc.draw(gs::integers::<usize>().max_value(2));
    (0..n)
        .map(|_| {
            let unit = i64::from(unit.unwrap_or(1));
            let indel = i64::from(indel.map_or(1, Indel::len));
            let k = tc.draw(gs::integers::<i64>().min_value(-2).max_value(2));
            let shift = match tc.draw(gs::integers::<u8>().max_value(2)) {
                0 => k * unit,
                1 => k * indel,
                _ => tc.draw(gs::integers::<i64>().min_value(-80).max_value(80)),
            };
            Coincident {
                at: tc.draw(gs::integers::<u32>().max_value(MAX_READ)),
                shift,
                by: tc.draw(gs::integers::<u8>().min_value(1).max_value(3)),
            }
        })
        .collect()
}

/// A tract anywhere in a universe of `len` bases, its unit up to
/// `max_shift + 16` bases.
fn draw_tract(tc: &TestCase, params: &RegistrationParams, len: u32) -> Tract {
    let longest = params.max_shift.saturating_add(16).min(len).max(1);
    let unit_len = tc.draw(gs::integers::<u32>().min_value(1).max_value(longest));
    let start = tc.draw(gs::integers::<u32>().max_value(len - 1));
    let tract_len = tc.draw(gs::integers::<u32>().min_value(1).max_value(len - start));
    let diverged = tc.draw(gs::integers::<usize>().max_value(4));
    Tract {
        start,
        len: tract_len,
        unit: xorshift_bases(tc.draw(gs::integers::<u64>()), unit_len as usize),
        diverged: (0..diverged)
            .map(|_| {
                (
                    tc.draw(gs::integers::<u32>().max_value(tract_len - 1)),
                    tc.draw(gs::integers::<u8>().min_value(1).max_value(3)),
                )
            })
            .collect(),
    }
}

/// An indel anywhere in the template, or a tract-length difference of
/// `tract`: whole units inserted or deleted inside it.
fn draw_indel(
    tc: &TestCase,
    template_len: u32,
    reverse_len: u32,
    tract: Option<&Tract>,
) -> Option<Indel> {
    if template_len < 3 || !tc.draw(gs::booleans()) {
        return None;
    }
    let in_tract = tract.and_then(|t| {
        let first = t.start.max(reverse_len + 1) - reverse_len;
        let end = (t.start + t.len).min(reverse_len + template_len - 1).saturating_sub(reverse_len);
        (first < end).then_some((first, end, t.unit.len() as u32))
    });
    if let Some((first, end, unit)) = in_tract
        && tc.draw(gs::booleans())
    {
        let at = tc.draw(gs::integers::<u32>().min_value(first).max_value(end - 1));
        let len = unit * tc.draw(gs::integers::<u32>().min_value(1).max_value(2));
        return Some(if at + len < template_len && tc.draw(gs::booleans()) {
            Indel::Insertion { at, len }
        } else {
            Indel::Deletion { at, len }
        });
    }
    if tc.draw(gs::booleans()) {
        let len = tc.draw(gs::integers::<u32>().min_value(1).max_value(template_len - 2));
        let at = tc.draw(gs::integers::<u32>().min_value(1).max_value(template_len - 1 - len));
        Some(Indel::Insertion { at, len })
    } else {
        let len = tc.draw(gs::integers::<u32>().min_value(1).max_value(200));
        let at = tc.draw(gs::integers::<u32>().min_value(1).max_value(template_len - 1));
        Some(Indel::Deletion { at, len })
    }
}

fn note_case(tc: &TestCase, case: &Case, params: &RegistrationParams) {
    tc.note(&format!("{params:?}"));
    tc.note(&format!(
        "F={} R={} T={} trim={:?} d={} indel={:?} aligners={:?} quals={:?} edits={:?} coincident={:?}",
        case.forward_len,
        case.reverse_len,
        case.template_len,
        case.trim,
        case.true_offset(),
        case.indel,
        case.aligners,
        case.quals,
        case.edits,
        case.coincident
    ));
    tc.note(&format!("universe {}", ascii(&case.universe)));
}

fn note_built(tc: &TestCase, built: &Built) {
    tc.note(&format!(
        "forward {} at {} / reverse {} at {}; implied {:?}",
        crate::bam::CigarStr(&built.cigars[0]),
        built.starts[0],
        crate::bam::CigarStr(&built.cigars[1]),
        built.starts[1],
        implied_offsets(built)
    ));
    tc.note(&format!("forward seq {}", ascii(&built.seqs[0])));
    tc.note(&format!("reverse seq {}", ascii(&built.seqs[1])));
}

fn ascii(bases: &[IupacBase]) -> String {
    String::from_utf8(IupacBase::to_ascii_slice(bases)).unwrap()
}

/// The whole domain: read lengths 1..=300, random sequence or a tandem
/// repeat (unit up to `max_shift + 16`, diverged copies, tract-length
/// differences), any indel, any aligner, 5' trims, qualities from Q0 to
/// missing, N and IUPAC codes, and errors that coincide in both mates.
fn draw_case(tc: &TestCase, params: &RegistrationParams) -> Case {
    let forward_len = tc.draw(gs::integers::<u32>().min_value(1).max_value(MAX_READ));
    let reverse_len = tc.draw(gs::integers::<u32>().min_value(1).max_value(MAX_READ));
    // Mostly mates that share bases; else up to 80 bases apart.
    let longest =
        forward_len + reverse_len + if tc.draw(gs::weighted_booleans(0.25)) { 80 } else { 0 };
    let (template_len, trim) =
        draw_template_and_trims(tc, forward_len, reverse_len, 1..=longest.max(2) - 1, true);
    let total = reverse_len + template_len + forward_len;
    let mut universe = xorshift_bases(tc.draw(gs::integers::<u64>()), total as usize);
    let tract = tc.draw(gs::booleans()).then(|| draw_tract(tc, params, total));
    if let Some(t) = &tract {
        t.lay(&mut universe);
    }
    let indel = draw_indel(tc, template_len, reverse_len, tract.as_ref());
    let aligners = if tract.is_some() && tc.draw(gs::booleans()) {
        BWA
    } else {
        [draw_aligner(tc, forward_len), draw_aligner(tc, reverse_len)]
    };
    let case = Case {
        forward_len,
        reverse_len,
        template_len,
        trim,
        universe,
        indel,
        aligners,
        quals: draw_quals(tc, params),
        edits: draw_edits(tc),
        coincident: draw_coincident(tc, tract.as_ref().map(|t| t.unit.len() as u32), indel),
    };
    note_case(tc, &case, params);
    case
}

/// Clean reads (every base A/C/G/T at a passing quality) from a de Bruijn
/// universe, with any lengths, trims, indel and aligner.
fn draw_unique_case(tc: &TestCase, params: &RegistrationParams) -> Case {
    let forward_len = tc.draw(gs::integers::<u32>().min_value(1).max_value(UNIQUE - 2));
    let reverse_len =
        tc.draw(gs::integers::<u32>().min_value(1).max_value(UNIQUE - 1 - forward_len));
    let longest = UNIQUE - forward_len - reverse_len;
    let (template_len, trim) =
        draw_template_and_trims(tc, forward_len, reverse_len, 1..=longest, true);
    let mut labels = ACGT;
    for i in (1..4).rev() {
        labels.swap(i, tc.draw(gs::integers::<usize>().max_value(i)));
    }
    let universe = unique_bases(
        tc.draw(gs::integers::<usize>().max_value(255)),
        labels,
        (reverse_len + template_len + forward_len) as usize,
    );
    let case = Case {
        forward_len,
        reverse_len,
        template_len,
        trim,
        universe,
        indel: draw_indel(tc, template_len, reverse_len, None),
        aligners: [draw_aligner(tc, forward_len), draw_aligner(tc, reverse_len)],
        quals: draw_passing_quals(tc, params),
        edits: vec![],
        coincident: vec![],
    };
    note_case(tc, &case, params);
    case
}

// ---------------------------------------------------------------------------
// Properties.

// r[verify mate_registration.limits+7]
// r[verify mate_registration.best+2]
// r[verify mate_registration.ambiguity+5]
/// Soundness: a registration at a wrong offset only happens in one of the
/// stated limits — the true offset was never weighed (farther than
/// `max_shift` from every implied offset, or no overlap); it scores below
/// `rival_score` and is not implied, or is contradicted, or another implied
/// offset is registered; or the registered offset refutes it, which takes
/// base errors at `bar / 4` positions.
#[hegel::test(test_cases = crate::pinned::cases(CASES))]
fn a_wrong_registration_lies_in_a_stated_limit(tc: TestCase) {
    let params = draw_params(&tc);
    let case = draw_case(&tc, &params);
    let built = build(&case, draw_layout(&tc), &[]);
    note_built(&tc, &built);
    let MateRegistration::Registered(reg) = built.register(&params) else { return };
    let truth = case.true_offset();
    if reg.offset() != truth {
        let weighed = considered(&built, truth, &params);
        let score = evidence(&built, truth, &params).map(Evidence::score);
        let implied = implied_offsets(&built);
        let unwitnessed = !implied.contains(&truth)
            || score.is_some_and(|s| s < 0)
            || implied.contains(&reg.offset());
        let lead = lead(&built, reg.offset(), truth, &params);
        assert!(
            !weighed
                || (score.is_some_and(|s| s < i64::from(params.rival_score)) && unwitnessed)
                || lead >= bar(&params),
            "registered {} instead of {truth} (weighed, score {score:?}, lead {lead}, implied \
             {implied:?})",
            reg.offset()
        );
    }
}

// r[verify mate_registration.limits+7]
/// Over reads without an insertion or deletion error, no offset refutes the
/// true one but through base errors at `bar / 4` or more positions: each
/// position the lead counts for it is one at which the truth disagrees.
#[hegel::test(test_cases = crate::pinned::cases(CASES))]
fn refuting_the_truth_takes_base_errors(tc: TestCase) {
    let params = draw_params(&tc);
    let case = draw_case(&tc, &params);
    let built = build(&case, draw_layout(&tc), &[]);
    note_built(&tc, &built);
    let truth = case.true_offset();
    let (f, r) = (built.seqs[0].len() as i64, built.seqs[1].len() as i64);
    for d in (1 - r..f).filter(|&d| d != truth) {
        let lead = lead(&built, d, truth, &params);
        assert!(lead <= 4 * base_errors(&case), "offset {d} leads the truth by {lead}");
    }
}

// r[verify mate_registration.ambiguity+5]
/// A registered offset has no rival it does not refute: every other
/// considered offset scores below the registered score, and below
/// `rival_score` unless the registered offset refutes it.
#[hegel::test(test_cases = crate::pinned::cases(CASES))]
fn a_registered_offset_has_no_unrefuted_rival(tc: TestCase) {
    let params = draw_params(&tc);
    let case = draw_case(&tc, &params);
    let built = build(&case, draw_layout(&tc), &[]);
    note_built(&tc, &built);
    let MateRegistration::Registered(reg) = built.register(&params) else { return };
    let (f, r) = (built.seqs[0].len() as i64, built.seqs[1].len() as i64);
    let threshold = i64::from(params.rival_score).min(reg.score());
    for d in (1 - r..f).filter(|&d| d != reg.offset() && considered(&built, d, &params)) {
        let score = evidence(&built, d, &params).unwrap().score();
        let lead = lead(&built, reg.offset(), d, &params);
        assert!(
            score < reg.score() && (score < threshold || lead >= bar(&params)),
            "offset {d} scores {score} with a lead of {lead}, registered {}",
            reg.offset()
        );
    }
}

/// The spec read as plainly as possible: every offset scored in full, every
/// window of every period counted. Slow, and written from the spec's text.
fn spec_model(built: &Built, params: &RegistrationParams) -> MateRegistration {
    let (f, r) = (built.seqs[0].len() as i64, built.seqs[1].len() as i64);
    let max_shift = i64::from(params.max_shift);
    let implied = implied_offsets(built);
    let considered: Vec<(i64, i64)> = (1 - r..f)
        .filter(|d| implied.iter().any(|c| (d - c).abs() <= max_shift))
        .filter_map(|d| Some((d, evidence(built, d, params)?.score())))
        .collect();
    let best_score = considered.iter().map(|&(_, s)| s).max();
    let Some(best_score) = best_score.filter(|&s| s >= i64::from(params.min_score)) else {
        return expected_no_fit(built, params);
    };
    let best = considered.iter().find(|&&(_, s)| s == best_score).unwrap().0;
    if considered.iter().any(|&(d, s)| d != best && s == best_score) {
        return MateRegistration::Ambiguous;
    }
    let rival = i64::from(params.rival_score).min(best_score);
    let refuted = |d: i64| lead(built, best, d, params) >= bar(params);
    if considered.iter().any(|&(d, s)| d != best && s >= rival && !refuted(d)) {
        return MateRegistration::Ambiguous;
    }
    let contradicted = |d: i64| evidence(built, d, params).is_some_and(|e| e.score() < 0);
    if !implied.contains(&best) && implied.iter().any(|&d| !contradicted(d) && !refuted(d)) {
        return MateRegistration::Ambiguous;
    }
    // The template's base sets, forward coordinates `start..end`.
    let good = |q: u8| q == NO_QUAL || q >= params.min_base_quality.as_byte();
    let bit = |seq: &[IupacBase], qual: &[u8], i: i64| -> u8 {
        let Ok(i) = usize::try_from(i) else { return 0 };
        match (seq.get(i), qual.get(i)) {
            (Some(b), Some(&q)) if good(q) => {
                ACGT.iter().position(|x| x == b).map_or(0, |k| 1 << k)
            }
            _ => 0,
        }
    };
    let (start, end) = (best.min(0), f.max(best + r));
    let mates = |j: i64| {
        (bit(&built.seqs[0], &built.quals[0], j), bit(&built.seqs[1], &built.quals[1], j - best))
    };
    let sets: Vec<u8> = (start..end).map(|j| mates(j).0 | mates(j).1).collect();
    let set = |j: i64| sets[(j - start) as usize];
    let both = |j: i64| mates(j).0 != 0 && mates(j).1 != 0;
    let (s, e) = (best.max(0), f.min(best + r));
    let len = e - s;
    for p in 1..=max_shift.min(end - start) {
        let refuting = (start..end - p)
            .filter(|&i| both(i) && both(i + p) && set(i) & set(i + p) == 0)
            .count() as i64;
        if 4 * refuting >= bar(params) {
            continue;
        }
        // Prefix sums of (score, known) over comparisons `i` against `i + p`.
        let mut prefix = vec![(0i64, 0i64)];
        for i in start..end - p {
            let (a, b) = (set(i), set(i + p));
            let (score, known) = match (a, b) {
                (0, _) | (_, 0) => (0, 0),
                _ if a & b != 0 => (1, 1),
                _ => (-3, 1),
            };
            let &(ps, pk) = prefix.last().unwrap();
            prefix.push((ps + score, pk + known));
        }
        let n = (len - p).max(p);
        for a in (e - p - n).max(start)..=s.min(end - p - n) {
            let (hi, lo) = (prefix[(a + n - start) as usize], prefix[(a - start) as usize]);
            let (score, known) = (hi.0 - lo.0, hi.1 - lo.1);
            if score >= i64::from(params.rival_score).min(known) {
                return MateRegistration::Ambiguous;
            }
        }
    }
    if aligned_read_through(built, best) >= i64::from(params.min_score.max(1)) {
        return MateRegistration::Outward;
    }
    MateRegistration::Registered(Registration {
        forward: built.forward,
        reverse: built.reverse,
        offset: best,
        reverse_len: r as u32,
        overlap: s as u32..e as u32,
        reverse_start: (s - best) as u32,
        compared: evidence(built, best, params).unwrap().compared(),
        mismatches: evidence(built, best, params).unwrap().mismatches,
    })
}

// r[verify mate_registration.candidates+2]
// r[verify mate_registration.scoring+2]
// r[verify mate_registration.best+2]
// r[verify mate_registration.ambiguity+5]
// r[verify mate_registration.periodic+5]
// r[verify mate_registration.outward+3]
// r[verify mate_registration.registered]
// r[verify mate_registration.no_fit+3]
/// The whole decision equals the spec read plainly, over the whole domain.
#[hegel::test(test_cases = crate::pinned::cases(CASES))]
fn registration_is_the_spec_read_plainly(tc: TestCase) {
    let params = draw_params(&tc);
    let case = draw_case(&tc, &params);
    let built = build(&case, draw_layout(&tc), &[]);
    note_built(&tc, &built);
    assert_eq!(built.register(&params), spec_model(&built, &params));
}

// r[verify mate_registration.symmetric+1]
#[hegel::test(test_cases = crate::pinned::cases(CASES))]
fn either_mate_gives_the_same_result(tc: TestCase) {
    let params = draw_params(&tc);
    let case = draw_case(&tc, &params);
    let built = build(&case, draw_layout(&tc), &[]);
    assert_eq!(
        built.store.register_mate(built.forward, &params),
        built.store.register_mate(built.reverse, &params),
    );
}

// r[verify mate_registration.offset]
// r[verify mate_registration.pairs+3]
/// `pairs`, `partner`, `template` and `overlap` are the spec's formulas at
/// the registered offset `d`: the overlap is forward `[max(0, d), min(F, d +
/// R))`, forward `j` pairs with reverse `j - d`.
#[hegel::test(test_cases = crate::pinned::cases(CASES))]
fn pairs_partners_and_templates_follow_the_registered_offset(tc: TestCase) {
    let params = draw_params(&tc);
    let case = draw_case(&tc, &params);
    let built = build(&case, draw_layout(&tc), &[]);
    let MateRegistration::Registered(reg) = built.register(&params) else { return };
    let d = reg.offset();
    let (f, r) = (built.seqs[0].len() as i64, built.seqs[1].len() as i64);
    let q = |i: i64| QPos::new(u32::try_from(i).unwrap());
    let overlap = d.max(0)..f.min(d + r);
    assert_eq!((reg.forward(), reg.reverse()), (built.forward, built.reverse));
    assert_eq!(reg.overlap(), q(overlap.start)..q(overlap.end));
    let pairs: Vec<(QPos, QPos)> = overlap.clone().map(|j| (q(j), q(j - d))).collect();
    assert_eq!(reg.pairs().len(), pairs.len());
    assert_eq!(reg.pairs().collect::<Vec<_>>(), pairs);
    for j in 0..f {
        let partner = overlap.contains(&j).then(|| q(j - d));
        assert_eq!(reg.partner(built.forward, q(j)), partner, "forward {j}");
    }
    for k in 0..r {
        let partner = overlap.contains(&(k + d)).then(|| q(k + d));
        assert_eq!(reg.partner(built.reverse, q(k)), partner, "reverse {k}");
    }
    let stranger = ri(built.store.len() as u32);
    assert_eq!(reg.partner(stranger, QPos::ZERO), None);
    assert_eq!(reg.template(built.forward), Some(QPos::ZERO..q(f.min(d + r))));
    assert_eq!(reg.template(built.reverse), Some(q((-d).max(0))..q(r)));
    assert_eq!(reg.template(stranger), None);
}

// r[verify mate_registration.read_through+2]
/// At the true offset, each template range holds only template bases; it is
/// the whole template part of the read when neither read was 5'-trimmed.
#[hegel::test(test_cases = crate::pinned::cases(CASES))]
fn a_template_range_never_reaches_beyond_the_template(tc: TestCase) {
    let params = draw_params(&tc);
    let case = draw_case(&tc, &params);
    let built = build(&case, draw_layout(&tc), &[]);
    let MateRegistration::Registered(reg) = built.register(&params) else { return };
    if reg.offset() != case.true_offset() {
        return;
    }
    for (side, idx) in [(Side::Forward, built.forward), (Side::Reverse, built.reverse)] {
        let got = reg.template(idx).unwrap();
        let truth = case.truth_template(side);
        if case.trim == [0, 0] {
            assert_eq!(got, truth, "{side:?}");
        } else {
            assert!(
                got.is_empty() || (truth.start <= got.start && got.end <= truth.end),
                "{side:?} {got:?} {truth:?}"
            );
        }
    }
}

// r[verify mate_registration.scoring+2]
// r[verify mate_registration.pairs+3]
/// The registration's counts are the bases' at its offset: compared
/// positions, disagreements among them, and the score.
#[hegel::test(test_cases = crate::pinned::cases(CASES))]
fn the_counts_are_those_of_the_registered_offset(tc: TestCase) {
    let params = draw_params(&tc);
    let case = draw_case(&tc, &params);
    let built = build(&case, draw_layout(&tc), &[]);
    let MateRegistration::Registered(reg) = built.register(&params) else { return };
    let e = evidence(&built, reg.offset(), &params).unwrap();
    assert_eq!(
        (reg.compared(), reg.mismatches(), reg.score()),
        (e.compared(), e.mismatches, e.score())
    );
}

// r[verify mate_registration.best+2]
// r[verify mate_registration.ambiguity+5]
// r[verify mate_registration.registered]
// r[verify mate_registration.outward+3]
// r[verify mate_registration.candidates+2]
/// Completeness where nothing but the truth can score: on a de Bruijn
/// universe with clean reads, the pair is registered at the true offset
/// exactly when that offset is weighed and reaches `min_score`, unless the
/// alignments imply other offsets only and the bases leave one of them
/// standing, neither contradicted nor refuted (ambiguous), or it makes `min_score` aligned bases
/// read-through (outward). Otherwise nothing reaches `min_score` and the
/// geometry decides. However the alignments are spelled: hidden indels,
/// clips, `=`/`X`, `N`, `P`, trims.
#[hegel::test(test_cases = crate::pinned::cases(CASES))]
fn on_unique_sequence_the_truth_is_registered_exactly_when_it_can_be(tc: TestCase) {
    let params = draw_params_at_least(&tc, 7, 4);
    let case = draw_unique_case(&tc, &params);
    let built = build(&case, draw_layout(&tc), &[]);
    note_built(&tc, &built);
    let truth = case.true_offset();
    let result = built.register(&params);
    let reachable = considered(&built, truth, &params)
        && evidence(&built, truth, &params).unwrap().score() >= i64::from(params.min_score);
    let implied = implied_offsets(&built);
    let standing = |d: i64| {
        evidence(&built, d, &params).map_or(0, Evidence::score) >= 0
            && !refutes(&built, truth, d, &params)
    };
    if !reachable {
        assert_eq!(result, expected_no_fit(&built, &params));
    } else if !implied.contains(&truth) && implied.iter().any(|&d| standing(d)) {
        assert_eq!(result, MateRegistration::Ambiguous);
    } else if aligned_read_through(&built, truth) >= i64::from(params.min_score.max(1)) {
        assert_eq!(result, MateRegistration::Outward);
    } else {
        let MateRegistration::Registered(reg) = &result else { panic!("{result:?}") };
        assert_eq!(reg.offset(), truth);
    }
}

// r[verify mate_registration.no_fit+3]
/// When no offset reaches `min_score`, the geometry decides: apart, outward,
/// inconsistent or too short, in that order. On a de Bruijn universe only
/// the true offset can reach it; the forward mate's alignment is moved to
/// make every geometry.
#[hegel::test(test_cases = crate::pinned::cases(CASES))]
fn when_nothing_reaches_min_score_the_geometry_decides(tc: TestCase) {
    let params = draw_params_at_least(&tc, 7, 4);
    let case = draw_unique_case(&tc, &params);
    let moved = tc.draw(gs::integers::<i64>().min_value(-700).max_value(700));
    let built = build(&case, draw_layout(&tc), &[Tweak::MoveForward(moved)]);
    note_built(&tc, &built);
    let truth = case.true_offset();
    let truth_scores = considered(&built, truth, &params)
        && evidence(&built, truth, &params).unwrap().score() >= i64::from(params.min_score);
    if !truth_scores {
        assert_eq!(built.register(&params), expected_no_fit(&built, &params));
    }
}

/// Reads with a tandem copy around their overlap: a tract of exact copies of
/// a unit of at most `max_shift` bases, at least two units long, covering the
/// overlap and inside the two reads. Errors leave every template position
/// with its true base in one mate or with none: a substitution only inside
/// the overlap and in one mate, `N`, IUPAC codes and poor qualities anywhere
/// in one mate.
fn draw_copy_case(tc: &TestCase, params: &RegistrationParams) -> Case {
    let forward_len = tc.draw(gs::integers::<u32>().min_value(2).max_value(MAX_READ));
    let reverse_len = tc.draw(gs::integers::<u32>().min_value(1).max_value(MAX_READ));
    let (template_len, trim) = draw_template_and_trims(
        tc,
        forward_len,
        reverse_len,
        1..=forward_len + reverse_len - 1,
        true,
    );
    let mut case = Case::clean(
        forward_len,
        reverse_len,
        template_len,
        xorshift_bases(
            tc.draw(gs::integers::<u64>()),
            (reverse_len + template_len + forward_len) as usize,
        ),
    );
    case.trim = trim;
    let reach = |case: &Case, side: Side| {
        let start = case.universe_start(side);
        (start, start + case.stored_len(side))
    };
    if reach(&case, Side::Forward).1 - reach(&case, Side::Forward).0 < 2 {
        // Two untrimmed forward bases leave room for a copy of one base.
        case.trim = [0, 0];
    }
    let ((fs, fe), (rs, re)) = (reach(&case, Side::Forward), reach(&case, Side::Reverse));
    let (os, oe) = (fs.max(rs), fe.min(re));
    let (us, ue) = (fs.min(rs), fe.max(re));
    let max_unit = params.max_shift.min((ue - us) / 2);
    let unit = tc.draw(gs::integers::<u32>().min_value(1).max_value(max_unit));
    let len = tc.draw(gs::integers::<u32>().min_value((2 * unit).max(oe - os)).max_value(ue - us));
    let start = tc.draw(
        gs::integers::<u32>().min_value(us.max(oe.saturating_sub(len))).max_value(os.min(ue - len)),
    );
    Tract {
        start,
        len,
        unit: xorshift_bases(tc.draw(gs::integers::<u64>()), unit as usize),
        diverged: vec![],
    }
    .lay(&mut case.universe);
    case.indel = draw_indel(tc, template_len, reverse_len, None);
    case.aligners = if tc.draw(gs::booleans()) {
        [PLAIN, PLAIN]
    } else {
        [draw_aligner(tc, forward_len), draw_aligner(tc, reverse_len)]
    };
    case.quals = draw_quals(tc, params);
    let n = tc.draw(gs::integers::<usize>().max_value(6));
    let mut used = Vec::new();
    for _ in 0..n {
        let u = tc.draw(gs::integers::<u32>().min_value(us).max_value(ue - 1));
        if used.contains(&u) {
            continue;
        }
        used.push(u);
        let in_overlap = (os..oe).contains(&u);
        let side = if in_overlap {
            draw_side(tc)
        } else if (fs..fe).contains(&u) {
            Side::Forward
        } else {
            Side::Reverse
        };
        let min_q = params.min_base_quality.as_byte();
        let kind = match tc.draw(gs::integers::<u8>().max_value(2)) {
            0 if in_overlap => {
                EditKind::Substitute(tc.draw(gs::integers::<u8>().min_value(1).max_value(3)))
            }
            1 if (1..=93).contains(&min_q) && case.quals[side.i()] != Qual::Missing => {
                EditKind::Quality(tc.draw(gs::integers::<u8>().max_value(min_q - 1)))
            }
            _ => EditKind::Base(tc.draw(gs::sampled_from(NOT_ACGT.to_vec()))),
        };
        let at = u - case.universe_start(side);
        case.edits.push(Edit { side, at, kind });
    }
    tc.note(&format!(
        "copy: unit {unit} tract {start}..{} overlap {os}..{oe} reads {us}..{ue}",
        start + len
    ));
    note_case(tc, &case, params);
    case
}

// r[verify mate_registration.periodic+5]
// r[verify mate_registration.ambiguity+5]
/// A tandem copy around the overlap: once the true offset is weighed and
/// reaches `rival_score`, the pair is never registered (another copy count
/// explains the reads as well), and it is ambiguous once the true offset also
/// reaches `min_score` — unless the reads carry enough substitutions for a
/// lead to reach the bar, which inside a tract only errors can give.
#[hegel::test(test_cases = crate::pinned::cases(CASES))]
fn a_tandem_copy_around_the_overlap_is_never_registered(tc: TestCase) {
    let params = draw_params(&tc);
    let params = RegistrationParams { max_shift: params.max_shift.max(1), ..params };
    let case = draw_copy_case(&tc, &params);
    let built = build(&case, draw_layout(&tc), &[]);
    note_built(&tc, &built);
    let truth = case.true_offset();
    if !considered(&built, truth, &params) || 4 * base_errors(&case) >= bar(&params) {
        return;
    }
    let score = evidence(&built, truth, &params).unwrap().score();
    let result = built.register(&params);
    if score >= i64::from(params.rival_score.max(params.min_score)) {
        assert_eq!(result, MateRegistration::Ambiguous, "truth scores {score}");
    } else if score >= i64::from(params.rival_score) {
        assert!(!matches!(result, MateRegistration::Registered(_)), "{result:?}");
    }
}

/// A tract-length variant aligned the BWA way: `flank + tract + flank`, the
/// tract `tract_len` bases of `unit` repeated, the reference holding `delta`
/// copies more (or fewer, when negative), the mates of equal length cut so
/// their true overlap is `overlap` bases, or the whole template when that is
/// shorter.
fn tract_variant(
    seed: u64,
    unit: Vec<IupacBase>,
    tract_len: u32,
    flank: u32,
    overlap: u32,
    delta: i32,
) -> Case {
    let u = unit.len() as u32;
    let mut template_len = 2 * flank + tract_len;
    let overlap = overlap.min(template_len);
    template_len += (template_len + overlap) % 2;
    let read_len = (template_len + overlap) / 2;
    let mut case = Case::clean(
        read_len,
        read_len,
        template_len,
        xorshift_bases(seed, (2 * read_len + template_len) as usize),
    );
    Tract { start: read_len + flank, len: tract_len, unit, diverged: vec![] }
        .lay(&mut case.universe);
    let copies = delta.unsigned_abs();
    case.indel = Some(if delta < 0 {
        Indel::Insertion { at: flank, len: u * copies.min(tract_len / u).max(1) }
    } else {
        Indel::Deletion { at: flank, len: u * copies }
    });
    case.aligners = BWA;
    case
}

// r[verify mate_registration.limits+7]
/// Limit 1 is where it is stated: BWA-aligned tract-length variants (one
/// unit) of clean reads whose true offset reaches `rival_score`, with units
/// on both sides of `max_shift`. A wrong registration only happens once the
/// unit exceeds `max_shift`.
#[hegel::test(test_cases = crate::pinned::cases(CASES))]
fn a_tract_variant_is_misregistered_only_beyond_max_shift(tc: TestCase) {
    let max_shift = tc.draw(gs::integers::<u32>().max_value(100));
    let params = RegistrationParams { max_shift, ..draw_params(&tc) };
    let unit_len = tc.draw(gs::integers::<u32>().min_value(1).max_value(max_shift + 16));
    let unit = xorshift_bases(tc.draw(gs::integers::<u64>()), unit_len as usize);
    let tract_len = tc.draw(gs::integers::<u32>().min_value(2 * unit_len).max_value(3 * unit_len));
    let flank = tc.draw(gs::integers::<u32>().min_value(1).max_value(60));
    let overlap = tc.draw(gs::integers::<u32>().min_value(1).max_value(tract_len));
    let delta = tc.draw(gs::sampled_from(vec![-1, 1]));
    let case =
        tract_variant(tc.draw(gs::integers::<u64>()), unit, tract_len, flank, overlap, delta);
    note_case(&tc, &case, &params);
    let built = build(&case, draw_layout(&tc), &[]);
    note_built(&tc, &built);
    let truth = case.true_offset();
    let MateRegistration::Registered(reg) = built.register(&params) else { return };
    let reaches = evidence(&built, truth, &params)
        .is_some_and(|e| e.score() >= i64::from(params.rival_score));
    assert!(reg.offset() == truth || !reaches || unit_len > max_shift, "{reg:?}");
}

// r[verify mate_registration.limits+7]
/// Limit 2 is where it is stated: BWA-aligned tract-length variants whose
/// shift is within `max_shift`, the true offset weakened by a short overlap,
/// sequencing errors and errors that coincide under the implied offset. A
/// wrong registration only happens while the truth scores below
/// `rival_score`, or once those errors let the registered offset refute it.
#[hegel::test(test_cases = crate::pinned::cases(CASES))]
fn a_tract_variant_is_misregistered_only_below_rival_score(tc: TestCase) {
    let params = draw_params(&tc);
    let params = RegistrationParams { max_shift: params.max_shift.clamp(1, 100), ..params };
    let unit_len = tc.draw(gs::integers::<u32>().min_value(1).max_value(params.max_shift));
    let unit = xorshift_bases(tc.draw(gs::integers::<u64>()), unit_len as usize);
    let tract_len = tc.draw(gs::integers::<u32>().min_value(unit_len).max_value(3 * unit_len));
    let flank = tc.draw(gs::integers::<u32>().min_value(1).max_value(60));
    let overlap =
        tc.draw(gs::integers::<u32>().min_value(1).max_value(params.rival_score.min(40) + 12));
    let copies = if 2 * unit_len <= params.max_shift { 2 } else { 1 };
    let delta = tc.draw(gs::integers::<i32>().min_value(-copies).max_value(copies));
    let delta = if delta == 0 { 1 } else { delta };
    let mut case =
        tract_variant(tc.draw(gs::integers::<u64>()), unit, tract_len, flank, overlap, delta);
    case.edits = (0..tc.draw(gs::integers::<usize>().max_value(4)))
        .map(|_| Edit {
            side: draw_side(&tc),
            at: tc.draw(gs::integers::<u32>().max_value(MAX_READ)),
            kind: EditKind::Substitute(tc.draw(gs::integers::<u8>().min_value(1).max_value(3))),
        })
        .collect();
    case.coincident = (0..tc.draw(gs::integers::<usize>().max_value(2)))
        .map(|_| Coincident {
            at: tc.draw(gs::integers::<u32>().max_value(MAX_READ)),
            shift: i64::from(delta) * i64::from(unit_len),
            by: tc.draw(gs::integers::<u8>().min_value(1).max_value(3)),
        })
        .collect();
    note_case(&tc, &case, &params);
    let built = build(&case, draw_layout(&tc), &[]);
    note_built(&tc, &built);
    let truth = case.true_offset();
    let score = evidence(&built, truth, &params).map(Evidence::score);
    tc.note(&format!("truth scores {score:?}"));
    let MateRegistration::Registered(reg) = built.register(&params) else { return };
    assert!(
        reg.offset() == truth
            || score.is_none_or(|s| s < i64::from(params.rival_score))
            || refutes(&built, reg.offset(), truth, &params),
        "{reg:?}"
    );
}

/// Clean reads (A/C/G/T at passing qualities, no errors) of pseudo-random
/// sequence holding a tandem repeat that meets the overlap: a unit of at
/// most `max_shift` bases (at least 1), two to eight copies, maybe diverged
/// copies, mostly a tract-length difference of one or two units, any aligner
/// but mostly one that hides it. The template is at least as long as each
/// mate, so nothing reads through, and the mates share a base.
fn draw_repeat_case(tc: &TestCase, params: &RegistrationParams) -> Case {
    let forward_len = tc.draw(gs::integers::<u32>().min_value(2).max_value(150));
    let reverse_len = tc.draw(gs::integers::<u32>().min_value(2).max_value(150));
    let template_len = tc.draw(
        gs::integers::<u32>()
            .min_value(forward_len.max(reverse_len))
            .max_value(forward_len + reverse_len - 1),
    );
    let total = reverse_len + template_len + forward_len;
    let mut universe = xorshift_bases(tc.draw(gs::integers::<u64>()), total as usize);
    let unit_len =
        tc.draw(gs::integers::<u32>().min_value(1).max_value(params.max_shift.clamp(1, 40)));
    // The overlap is universe `template_len..reverse_len + forward_len`.
    let start = tc.draw(
        gs::integers::<u32>().min_value(reverse_len).max_value(reverse_len + forward_len - 1),
    );
    let room = reverse_len + template_len - start;
    let copies = tc.draw(gs::integers::<u32>().min_value(2).max_value(8));
    let tract = Tract {
        start,
        len: (copies * unit_len).min(room),
        unit: xorshift_bases(tc.draw(gs::integers::<u64>()), unit_len as usize),
        diverged: (0..tc.draw(gs::integers::<usize>().max_value(3)))
            .map(|_| {
                (
                    tc.draw(gs::integers::<u32>().max_value(copies * unit_len)),
                    tc.draw(gs::integers::<u8>().min_value(1).max_value(3)),
                )
            })
            .collect(),
    };
    tract.lay(&mut universe);
    let in_template = tract.start - reverse_len;
    let indel = if tc.draw(gs::weighted_booleans(0.75)) && in_template + 1 < template_len {
        let at = tc
            .draw(gs::integers::<u32>().min_value(in_template.max(1)).max_value(template_len - 1));
        let len = unit_len * tc.draw(gs::integers::<u32>().min_value(1).max_value(2));
        Some(if at + len < template_len && tc.draw(gs::booleans()) {
            Indel::Insertion { at, len }
        } else {
            Indel::Deletion { at, len }
        })
    } else {
        draw_indel(tc, template_len, reverse_len, Some(&tract))
    };
    let aligners = match tc.draw(gs::integers::<u8>().max_value(3)) {
        0 => [PLAIN, PLAIN],
        1 => BWA,
        _ => [draw_aligner(tc, forward_len), draw_aligner(tc, reverse_len)],
    };
    let case = Case {
        indel,
        aligners,
        quals: draw_passing_quals(tc, params),
        ..Case::clean(forward_len, reverse_len, template_len, universe)
    };
    note_case(tc, &case, params);
    case
}

// r[verify mate_registration.ambiguity+5]
// r[verify mate_registration.periodic+5]
// r[verify mate_registration.registered]
/// Completeness in repeats: over clean reads holding a tandem repeat, the
/// pair is registered at the true offset once the bases pin it — the overlap
/// at the truth differs from itself shifted by `q` at `bar / 4` or more
/// positions, for every `q` up to `max_shift` and up to the farthest
/// considered offset — unless the alignments imply offsets at which the mates
/// share no base and not the truth, or another offset scores as much as the
/// truth: one that pairs more of the repeat gains those agreements for free
/// and can tie it though the truth refutes it, and a tie is ambiguous. Every
/// other considered offset is then refuted or scores below `rival_score`, and
/// every tandem-copy window holds those positions as disagreements; a flank or
/// a diverged copy in the overlap is enough, however many copies surround it
/// and however the aligner hid a tract-length difference.
#[hegel::test(test_cases = crate::pinned::cases(CASES))]
fn a_truth_the_bases_pin_in_a_repeat_is_registered(tc: TestCase) {
    let params = draw_params(&tc);
    let max_shift = params.max_shift.min(tc.draw(gs::integers::<u32>().max_value(64)));
    let params = RegistrationParams { max_shift, ..params };
    let case = draw_repeat_case(&tc, &params);
    let built = build(&case, draw_layout(&tc), &[]);
    note_built(&tc, &built);
    let truth = case.true_offset();
    let (f, r) = (built.seqs[0].len() as i64, built.seqs[1].len() as i64);
    let (s, e) = (truth.max(0), f.min(truth + r));
    let seq = &built.seqs[0];
    let k = (bar(&params) + 3) / 4;
    let pinned_against = |q: i64| {
        (s..e - q).filter(|&i| seq[i as usize] != seq[(i + q) as usize]).count() as i64 >= k
    };
    let farthest = (1 - r..f)
        .filter(|&d| considered(&built, d, &params))
        .map(|d| (d - truth).abs())
        .max()
        .unwrap_or(0);
    let implied = implied_offsets(&built);
    let truth_score = evidence(&built, truth, &params).map_or(i64::MIN, Evidence::score);
    let highest = (1 - r..f)
        .filter(|&d| d != truth && considered(&built, d, &params))
        .all(|d| evidence(&built, d, &params).unwrap().score() < truth_score);
    let decided = considered(&built, truth, &params)
        && truth_score >= i64::from(params.min_score)
        && highest
        && (1..=farthest.max(i64::from(params.max_shift))).all(pinned_against)
        && (implied.contains(&truth)
            || implied.iter().all(|&d| evidence(&built, d, &params).is_some()))
        && aligned_read_through(&built, truth) < i64::from(params.min_score.max(1));
    tc.note(&format!("decided {decided}, farthest {farthest}"));
    if decided {
        let result = built.register(&params);
        let MateRegistration::Registered(reg) = &result else { panic!("{result:?}") };
        assert_eq!(reg.offset(), truth);
    }
}

// r[verify mate_registration.unpaired+2]
// r[verify mate_registration.symmetric+1]
/// Each precondition refuses with its own reason, in the spec's order when
/// several apply, whichever mate is asked.
#[hegel::test(test_cases = crate::pinned::cases(CASES))]
fn preconditions_refuse_in_order(tc: TestCase) {
    let params = draw_params(&tc);
    let case = draw_case(&tc, &params);
    let mut tweaks = Vec::new();
    if tc.draw(gs::booleans()) {
        tweaks.push(Tweak::Unlinked);
    }
    if tc.draw(gs::booleans()) {
        tweaks.push(Tweak::SameStrand { reverse: tc.draw(gs::booleans()) });
    }
    if tc.draw(gs::booleans()) {
        tweaks.push(Tweak::HardClip { side: draw_side(&tc), at_start: tc.draw(gs::booleans()) });
    }
    if tc.draw(gs::booleans()) {
        tweaks.push(Tweak::NoSequence(draw_side(&tc)));
    }
    if tc.draw(gs::booleans()) {
        tweaks.push(Tweak::NoAlignedBlock(draw_side(&tc)));
    }
    let missing = tc.draw(gs::booleans());
    let built = build(&case, draw_layout(&tc), &tweaks);
    let has = |want: fn(&Tweak) -> bool| tweaks.iter().any(want);
    let expected = if missing {
        UnpairedReason::MissingRecord
    } else if has(|t| *t == Tweak::Unlinked) {
        UnpairedReason::NoLinkedMate
    } else if has(|t| matches!(t, Tweak::SameStrand { .. })) {
        UnpairedReason::SameStrand
    } else if has(|t| matches!(t, Tweak::HardClip { .. })) {
        UnpairedReason::HardClipped
    } else if has(|t| matches!(t, Tweak::NoSequence(_))) {
        UnpairedReason::NoSequence
    } else if has(|t| matches!(t, Tweak::NoAlignedBlock(_))) {
        UnpairedReason::NoAlignedBlock
    } else {
        return;
    };
    let asked = if missing {
        vec![ri(built.store.len() as u32)]
    } else {
        vec![built.forward, built.reverse]
    };
    for of in asked {
        assert_eq!(built.store.register_mate(of, &params), MateRegistration::Unpaired(expected));
    }
}

/// The generator's universe: no four consecutive bases occur twice, which
/// is what the de Bruijn properties rely on.
#[test]
fn the_unique_universe_repeats_no_four_bases() {
    let bases = unique_bases(117, [IupacBase::G, IupacBase::T, IupacBase::A, IupacBase::C], 259);
    let ascii = IupacBase::to_ascii_slice(&bases);
    let mut words: Vec<&[u8]> = ascii.windows(DE_BRUIJN_ORDER).collect();
    let n = words.len();
    words.sort_unstable();
    words.dedup();
    assert_eq!((n, words.len()), (256, 256));
}

// ---------------------------------------------------------------------------
// Pinned cases.

fn pinned(case: &Case) -> (Built, MateRegistration) {
    let built = build(case, Layout::default(), &[]);
    let result = built.register(&RegistrationParams::default());
    (built, result)
}

fn cigar_text(cigar: &[CigarOp]) -> String {
    crate::bam::CigarStr(cigar).to_string()
}

// r[verify mate_registration.params+2]
#[test]
fn the_defaults_are_the_documented_ones() {
    let p = RegistrationParams::default();
    assert_eq!(
        (p.min_score, p.rival_score, p.min_base_quality, p.max_shift),
        (12, 8, BaseQuality::from_byte(20), 64)
    );
}

// r[verify mate_registration.candidates+2]
/// A 30 bp insertion in the overlap, the forward mate `100M50S`, the reverse
/// `50S100M`. The only block pair implies an offset 30 off the true one; the
/// scan within `max_shift` finds the true one.
#[test]
fn an_insertion_clipped_in_both_mates_is_registered_at_the_true_offset() {
    let mut case = Case::clean(150, 150, 230, xorshift_bases(0x5eed, 530));
    case.indel = Some(Indel::Insertion { at: 100, len: 30 });
    case.aligners = [
        Aligner { spelling: Spelling::ClipBeyond, anchor: Anchor::Start, ..PLAIN },
        Aligner { spelling: Spelling::ClipBeyond, anchor: Anchor::End, ..PLAIN },
    ];
    let (built, result) = pinned(&case);
    assert_eq!(cigar_text(&built.cigars[0]), "100M50S");
    assert_eq!(cigar_text(&built.cigars[1]), "50S100M");
    let MateRegistration::Registered(reg) = result else { panic!("{result:?}") };
    assert_eq!(reg.offset(), 80);
    assert_eq!(reg.overlap(), QPos::new(80)..QPos::new(150));
    assert_eq!(reg.mismatches(), 0);
}

// r[verify mate_registration.read_through+2]
/// A 100 bp fragment read by two 150 bp mates: each reads 50 adapter bases,
/// which the aligner clips, and the offset is negative.
#[test]
fn a_read_through_pair_pairs_only_template_bases() {
    let (built, result) = pinned(&Case::clean(150, 150, 100, xorshift_bases(0xadab, 400)));
    assert_eq!(cigar_text(&built.cigars[0]), "100M50S");
    assert_eq!(cigar_text(&built.cigars[1]), "50S100M");
    let MateRegistration::Registered(reg) = result else { panic!("{result:?}") };
    assert_eq!(reg.offset(), -50);
    assert_eq!(reg.overlap(), QPos::ZERO..QPos::new(100));
    assert_eq!(reg.template(built.forward), Some(QPos::ZERO..QPos::new(100)));
    assert_eq!(reg.template(built.reverse), Some(QPos::new(50)..QPos::new(150)));
    assert_eq!(reg.pairs().next(), Some((QPos::ZERO, QPos::new(50))));
    assert_eq!(reg.partner(built.reverse, QPos::new(49)), None, "adapter has no partner");
    assert_eq!(reg.partner(built.forward, QPos::new(120)), None, "adapter has no partner");
    assert_eq!(reg.partner(ri(7), QPos::ZERO), None, "not one of the mates");
}

// r[verify mate_registration.outward+3]
/// The same fragment with the adapters aligned as matches: at the true
/// offset 50 aligned bases of each mate are read-through, which a pair read
/// inward cannot produce.
#[test]
fn aligned_read_through_is_outward() {
    let mut case = Case::clean(150, 150, 100, xorshift_bases(0xadab, 400));
    case.aligners = [Aligner { adapter_aligned: 50, ..PLAIN }; 2];
    let (built, result) = pinned(&case);
    assert_eq!(cigar_text(&built.cigars[0]), "150M");
    assert_eq!(result, MateRegistration::Outward);
}

// r[verify mate_registration.periodic+5]
/// Two gapless mates overlapping inside a CA repeat with unique flanks: the
/// offset and the offset ± 2 fit equally.
#[test]
fn a_gapless_pair_overlapping_in_a_repeat_is_ambiguous() {
    let mut universe = xorshift_bases(0xca, 530);
    // The overlap is template 80..150, universe 230..300.
    for (i, b) in universe[230..300].iter_mut().enumerate() {
        *b = if i % 2 == 0 { IupacBase::C } else { IupacBase::A };
    }
    assert_eq!(pinned(&Case::clean(150, 150, 230, universe)).1, MateRegistration::Ambiguous);
}

// r[verify mate_registration.scoring+2]
/// A disagreement at a poor-quality base and an `N` count for nothing; a
/// disagreement at good bases counts; a read without qualities compares
/// every base.
#[test]
fn poor_bases_and_ns_do_not_count() {
    let mut base = Case::clean(150, 150, 230, xorshift_bases(0x9, 530));
    base.edits = vec![
        Edit { side: Side::Forward, at: 100, kind: EditKind::Substitute(1) },
        Edit { side: Side::Forward, at: 100, kind: EditKind::Quality(5) },
        Edit { side: Side::Reverse, at: 30, kind: EditKind::Base(IupacBase::N) },
    ];
    let MateRegistration::Registered(reg) = pinned(&base).1 else { panic!() };
    assert_eq!((reg.compared(), reg.mismatches()), (68, 0));

    let mut counted = base.clone();
    counted.edits.push(Edit { side: Side::Forward, at: 120, kind: EditKind::Substitute(2) });
    let MateRegistration::Registered(reg) = pinned(&counted).1 else { panic!() };
    assert_eq!((reg.compared(), reg.mismatches(), reg.score()), (68, 1, 64));

    let mut missing = counted.clone();
    missing.quals = [Qual::Missing; 2];
    let MateRegistration::Registered(reg) = pinned(&missing).1 else { panic!() };
    assert_eq!((reg.compared(), reg.mismatches()), (69, 2));
}

// r[verify mate_registration.no_fit+3]
/// Mates sharing 5 bases cannot reach `min_score`.
#[test]
fn a_tiny_overlap_is_too_short() {
    assert_eq!(
        pinned(&Case::clean(150, 150, 295, xorshift_bases(0x7, 595))).1,
        MateRegistration::TooShort
    );
}

// r[verify mate_registration.no_fit+3]
/// Mates whose alignments overlap by 70 bases but whose bases disagree
/// everywhere are inconsistent.
#[test]
fn disagreeing_bases_are_inconsistent() {
    let mut case = Case::clean(150, 150, 230, xorshift_bases(0x3, 530));
    case.edits = (0..70)
        .map(|i| Edit { side: Side::Reverse, at: i, kind: EditKind::Substitute(1) })
        .collect();
    assert_eq!(pinned(&case).1, MateRegistration::Inconsistent);
}

// r[verify mate_registration.no_fit+3]
/// Mates 100 bases apart are apart; a reverse mate wholly before its forward
/// mate faces outward.
#[test]
fn mates_that_do_not_meet_are_apart_or_outward() {
    let case = Case::clean(50, 50, 200, xorshift_bases(0x07, 300));
    assert_eq!(pinned(&case).1, MateRegistration::Apart);
    let built = build(&case, Layout::default(), &[Tweak::MoveForward(400)]);
    assert_eq!(built.register(&RegistrationParams::default()), MateRegistration::Outward);
}

// r[verify mate_registration.unpaired+2]
#[test]
fn unlinked_or_missing_records_are_refused() {
    let case = Case::clean(50, 50, 80, xorshift_bases(0x1, 180));
    let built = build(&case, Layout::default(), &[]);
    let params = RegistrationParams::default();
    assert_eq!(
        built.store.register_mate(ri(9), &params),
        MateRegistration::Unpaired(UnpairedReason::MissingRecord)
    );
    let mut unlinked = build(&case, Layout::default(), &[]);
    unlinked.store.sort_by_pos();
    for of in [ri(0), ri(1)] {
        assert_eq!(
            unlinked.store.register_mate(of, &params),
            MateRegistration::Unpaired(UnpairedReason::NoLinkedMate)
        );
    }
}

/// Two gapless 150 bp mates; the forward one aligns straight through an indel
/// at template position 40, which the reverse one does not reach, so the one
/// implied offset is off by the indel's length.
fn aligned_through(template_len: u32, indel: Indel) -> Case {
    let mut case =
        Case::clean(150, 150, template_len, xorshift_bases(0x1d, (300 + template_len) as usize));
    case.indel = Some(indel);
    case.aligners[0] = Aligner { spelling: Spelling::Ungapped, anchor: Anchor::Start, ..PLAIN };
    case
}

// r[verify mate_registration.candidates+2]
/// Both CIGARs are `150M` and imply an offset five bases off; the true one
/// is within `max_shift` and registered.
#[test]
fn a_deletion_aligned_through_is_registered_at_the_true_offset() {
    let (built, result) = pinned(&aligned_through(230, Indel::Deletion { at: 40, len: 5 }));
    assert_eq!(cigar_text(&built.cigars[0]), "150M");
    assert_eq!(cigar_text(&built.cigars[1]), "150M");
    assert_eq!(implied_offsets(&built), [85]);
    let MateRegistration::Registered(reg) = result else { panic!("{result:?}") };
    assert_eq!((reg.offset(), reg.compared()), (80, 70));
}

// r[verify mate_registration.candidates+2]
// r[verify mate_registration.ambiguity+5]
/// A 12-base true overlap reaches `min_score` however far from it the
/// implied offset is within `max_shift`: here it pairs 17 bases, or 7.
#[test]
fn a_short_overlap_aligned_through_is_registered_at_the_true_offset() {
    for (indel, implied) in
        [(Indel::Insertion { at: 40, len: 5 }, 133), (Indel::Deletion { at: 40, len: 5 }, 143)]
    {
        let (built, result) = pinned(&aligned_through(288, indel));
        assert_eq!(implied_offsets(&built), [implied]);
        let MateRegistration::Registered(reg) = result else { panic!("{result:?}") };
        assert_eq!((reg.offset(), reg.score()), (138, 12));
    }
}

// r[verify mate_registration.periodic+5]
/// A 5-base fragment read by a 20 bp and a 72 bp mate, both running on into a
/// `TTAAG` repeat in the adapter sequence. The true overlap is too short to
/// register; an offset 15 off fits the repeat, and the template it implies
/// holds the repeat.
#[test]
fn an_offset_inside_an_adapter_repeat_is_not_registered() {
    let universe = IupacBase::from_ascii_slice(
        b"AAAAAGATTGCCTTCCTCTGATCCGCAGAGTAACATCACTGAACTGTGTTTTGCTAAGTTAAGTTAAGTTAAGTTAAGTTAAGTTTCGTTAAGGTGC",
    );
    let (built, result) = pinned(&Case::clean(20, 72, 5, universe));
    assert_eq!(cigar_text(&built.cigars[0]), "5M15S");
    assert_eq!(cigar_text(&built.cigars[1]), "67S5M");
    assert!(!matches!(result, MateRegistration::Registered(_)), "{result:?}");
}

/// A linked pair from explicit reads, both `nM`, the forward mate at 1000 and
/// the reverse mate `implied` further right, so its alignments imply offset
/// `implied`; `qual` gives every base of each read its quality.
fn explicit_pair(forward: &[u8], reverse: &[u8], implied: i64, qual: [&[u8]; 2]) -> Built {
    let seqs = [IupacBase::from_ascii_slice(forward), IupacBase::from_ascii_slice(reverse)];
    let cigars = seqs.clone().map(|s| vec![CigarOp::new(CigarOpType::Match, s.len() as u32)]);
    linked_pair(seqs, cigars, [1000, 1000 + implied], qual.map(<[u8]>::to_vec))
}

/// A linked pair from SAM fields `[POS, CIGAR, SEQ, QUAL]` (1-based, Phred+33),
/// forward mate first.
fn sam_pair(forward: [&str; 4], reverse: [&str; 4]) -> Built {
    let read = |[pos, cigar, seq, qual]: [&str; 4]| {
        let mut ops = Vec::new();
        let mut len = 0u32;
        for c in cigar.bytes() {
            if c.is_ascii_digit() {
                len = 10 * len + u32::from(c - b'0');
            } else {
                ops.push(CigarOp::new(CigarOpType::from_sam_char(c).unwrap(), len));
                len = 0;
            }
        }
        let qual: Vec<u8> = qual.bytes().map(|q| q - 33).collect();
        (pos.parse::<i64>().unwrap() - 1, ops, IupacBase::from_ascii_slice(seq.as_bytes()), qual)
    };
    let ((fpos, fcigar, fseq, fqual), (rpos, rcigar, rseq, rqual)) = (read(forward), read(reverse));
    linked_pair([fseq, rseq], [fcigar, rcigar], [fpos, rpos], [fqual, rqual])
}

fn linked_pair(
    seqs: [Vec<IupacBase>; 2],
    cigars: [Vec<CigarOp>; 2],
    starts: [i64; 2],
    quals: [Vec<u8>; 2],
) -> Built {
    let pos = starts.map(|s| Pos0::new(s as u32).unwrap());
    let mut store = RecordStore::new();
    let mut push = |i: usize, flags: u16| {
        let (matching, indels) = calc_matches_indels(&cigars[i]);
        store
            .push_fields(
                pos[i],
                compute_end_pos(pos[i], &cigars[i]).unwrap(),
                BamFlags::from(flags),
                MappingQuality::from_byte(60),
                matching,
                indels,
                b"frag",
                &cigars[i],
                &seqs[i],
                &quals[i],
                &[],
                Some(tid(0)),
                MateFields { tid: Some(tid(0)), pos: Some(pos[1 - i]), template_len: None },
                &mut (),
            )
            .unwrap()
            .unwrap()
    };
    let forward = push(0, 0x1 | 0x40);
    let reverse = push(1, 0x1 | 0x10 | 0x80);
    assert_eq!(store.link_mates().pairs, 1);
    Built { store, forward, reverse, seqs, quals, cigars, starts }
}

// r[verify mate_registration.periodic+5]
// r[verify mate_registration.limits+7]
/// A molecule with seven copies of a 20-base unit between unique flanks,
/// aligned the way BWA aligns a tract-length variant: each mate gapless and
/// anchored on its own flank, so the implied offset (130) is a unit off the
/// true one (110), and offset 70 pairs 80 bases that all agree. The template
/// holds the repeat, so no offset is registered.
#[test]
fn a_tract_length_variant_of_a_twenty_base_unit_is_ambiguous() {
    let forward = b"TCGAAAATGCAACGTCGAAGATCGATTCGCGTGTGGCATAGCGGAAGTTGTGCCAGAGCATCAGAGATTGGATAAAGAGCTCAGAGATTGGATAAAGAGCTCAGAGATTGGATAAAGAGCTCAGAGATTGGATAAAGAGCTCAGAGATTG";
    let reverse = b"GATAAAGAGCTCAGAGATTGGATAAAGAGCTCAGAGATTGGATAAAGAGCTCAGAGATTGGATAAAGAGCTCAGAGATTGGATAAAGAGCTATGCGAAGATCCGGCGAGACTCACACGGTGGGAAAGTTCCCCATCGGCCGATGCCTAAC";
    let q = [30u8; 150];
    let built = explicit_pair(forward, reverse, 130, [&q, &q]);
    assert_eq!(built.register(&RegistrationParams::default()), MateRegistration::Ambiguous);
}

// r[verify mate_registration.periodic+5]
/// A `CT` repeat of 50 copies; the reference holds 48, so the implied offset
/// (66) is two units short of the true one (70). One sequencing error in each
/// mate introduces the same base, and the two pair up under offset 66, which
/// then disagrees nowhere among its good bases. The template is a two-base
/// repeat, so no offset is registered.
#[test]
fn a_tract_length_variant_with_coincident_errors_is_ambiguous() {
    let forward = b"GGTCACTTAGGAGAATATGGGCCTGAATCTCCGCATTCCAGCCCCTCCAGTCCGACCAACTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCGCTCTCTCTCTCTCTCTCTCTATCTCTCTCTCTCTCTC";
    let reverse = b"TCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCGCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCTCACGAATAGAGATCACATCTTTATTCGTAAACTATGTCCCGAGCTGGTTCCCTCAGTAGTC";
    let mut fq = [30u8; 150];
    fq[142..].fill(10);
    let mut rq = [30u8; 150];
    rq[..8].fill(10);
    let built = explicit_pair(forward, reverse, 66, [&fq, &rq]);
    assert_eq!(built.register(&RegistrationParams::default()), MateRegistration::Ambiguous);
}

// r[verify mate_registration.ambiguity+5]
/// A 12-base overlap of two 150 bp mates in pseudo-random sequence, plain
/// alignments, no errors: its 12 agreements reach `min_score`, and the shifted
/// offsets that pair only a few positions of it are no rivals.
#[test]
fn a_twelve_base_overlap_in_unique_sequence_is_registered() {
    let MateRegistration::Registered(reg) =
        pinned(&Case::clean(150, 150, 288, xorshift_bases(64, 588))).1
    else {
        panic!()
    };
    assert_eq!((reg.offset(), reg.compared(), reg.mismatches()), (138, 12, 0));
}

// r[verify mate_registration.limits+7]
/// Limit 1 happens: a 70-base unit, three copies in the molecule and two in
/// the reference. The true offset is a unit beyond `max_shift` of the one the
/// alignments imply, which pairs agreeing copies and is registered.
#[test]
fn a_tract_variant_of_a_unit_beyond_max_shift_registers_the_implied_offset() {
    let case = tract_variant(0x11, xorshift_bases(0x70, 70), 210, 20, 100, -1);
    let (built, result) = pinned(&case);
    let MateRegistration::Registered(reg) = result else { panic!("{result:?}") };
    assert_eq!(implied_offsets(&built), [case.true_offset() - 70]);
    assert_eq!(reg.offset(), case.true_offset() - 70);
}

// r[verify mate_registration.limits+7]
/// Limit 2 happens: a 66-base tract of a 30-base unit, the mates' true
/// overlap 6 bases in it, the reference one copy short. The truth scores 6,
/// below `rival_score`; the implied offset pairs a whole unit more, all
/// agreeing, and the template it implies holds 36 tract bases, less than two
/// copies.
#[test]
fn a_true_overlap_below_rival_score_registers_the_implied_offset() {
    let case = tract_variant(0x22, xorshift_bases(0x30, 30), 66, 60, 6, -1);
    let (built, result) = pinned(&case);
    assert_eq!(
        evidence(&built, case.true_offset(), &RegistrationParams::default()).unwrap().score(),
        6
    );
    let MateRegistration::Registered(reg) = result else { panic!("{result:?}") };
    assert_eq!(implied_offsets(&built), [reg.offset()]);
    assert_ne!(reg.offset(), case.true_offset());
}

/// Reads of thousands of bases, unique and repetitive: no quadratic blow-up
/// at the default `max_shift`, and the accessors agree with the offset.
#[test]
fn long_reads_register() {
    let params = RegistrationParams::default();
    let case = Case::clean(5000, 5000, 7000, xorshift_bases(0xb16, 17_000));
    let (built, result) = pinned(&case);
    let MateRegistration::Registered(reg) = &result else { panic!("{result:?}") };
    assert_eq!((reg.offset(), reg.compared(), reg.pairs().len()), (2000, 3000, 3000));
    assert_eq!(reg.clone(), *reg);
    assert!(!format!("{reg:?}").is_empty());
    assert!(reg.pairs().all(|(f, r)| reg.partner(built.forward, f) == Some(r)));
    assert_eq!(built.register(&RegistrationParams { max_shift: 1000, ..params }), result);

    let mut repeat = case.clone();
    Tract { start: 4000, len: 9000, unit: xorshift_bases(0x7, 7), diverged: vec![] }
        .lay(&mut repeat.universe);
    assert_eq!(pinned(&repeat).1, MateRegistration::Ambiguous);
}

// r[verify mate_registration.limits+7]
/// Limit 2 does not always register an implied offset. Inside a tract of a
/// 7-base unit the true offset is 7 (5 shared bases, below `rival_score`) and
/// the alignments imply -3, where the bases disagree; the two 12-base reads
/// are identical, so offset 0, which neither names, scores 12 and is
/// registered.
#[test]
fn below_rival_score_another_considered_offset_can_be_registered() {
    let read = b"GAAGTGTGAAGT";
    let q = [30u8; 12];
    let built = explicit_pair(read, read, -3, [&q, &q]);
    let params = RegistrationParams::default();
    assert_eq!(implied_offsets(&built), [-3]);
    assert!(evidence(&built, -3, &params).unwrap().score() < 0);
    let MateRegistration::Registered(reg) = built.register(&params) else { panic!() };
    assert_eq!((reg.offset(), reg.score()), (0, 12));
}

// r[verify mate_registration.ambiguity_rate]
/// Overlaps of 12 to 16 error-free bases between two 150 bp mates in
/// pseudo-random sequence, 4,000 per length: at most one in 1,000 is
/// ambiguous, and every other one is registered at the true offset.
#[test]
fn short_overlaps_in_random_sequence_are_rarely_ambiguous() {
    let mut ambiguous = 0;
    for overlap in 12..=16u32 {
        for i in 0..4000u64 {
            let seed = (u64::from(overlap) << 32) ^ i.wrapping_mul(0x9E37_79B9_7F4A_7C15);
            let template_len = 300 - overlap;
            let case =
                Case::clean(150, 150, template_len, xorshift_bases(seed, 600 - overlap as usize));
            match pinned(&case).1 {
                MateRegistration::Registered(reg) => assert_eq!(reg.offset(), case.true_offset()),
                MateRegistration::Ambiguous => ambiguous += 1,
                other => panic!("overlap {overlap}, seed {seed:#x}: {other:?}"),
            }
        }
    }
    assert!(ambiguous <= 20, "{ambiguous} of 20000 ambiguous");
}

// r[verify mate_registration.ambiguity+5]
/// Two 30-base mates of random sequence whose best offsets, 23 and 27, both
/// score 3, and whose template shows no copy. With `min_score` 3 the tie is
/// below `rival_score`, and it is still ambiguous.
#[test]
fn a_tie_for_best_is_ambiguous_below_rival_score() {
    let forward = b"ATGCTTGTTCTCCCGTGTGATCCATCGCTC";
    let reverse = b"CTCGCTCACTCTTTCTCGTAGCACCTGTCT";
    let built = explicit_pair(forward, reverse, 23, [&[30; 30], &[30; 30]]);
    let params = RegistrationParams { min_score: 3, ..RegistrationParams::default() };
    assert_eq!(evidence(&built, 23, &params).unwrap().score(), 3);
    assert_eq!(evidence(&built, 27, &params).unwrap().score(), 3);
    assert_eq!(built.register(&params), MateRegistration::Ambiguous);
}

// r[verify mate_registration.outward+3]
/// A plain 50-base overlap without read-through is registered at
/// `min_score` 0: outward needs at least one aligned read-through base.
#[test]
fn min_score_zero_is_not_outward_without_read_through() {
    let case = Case::clean(150, 150, 250, xorshift_bases(15, 400));
    let built = build(&case, Layout::default(), &[]);
    let params = RegistrationParams { min_score: 0, ..RegistrationParams::default() };
    let result = built.register(&params);
    let MateRegistration::Registered(reg) = result else { panic!("{result:?}") };
    assert_eq!(reg.offset(), 100);
}

// r[verify mate_registration.ambiguity+5]
// r[verify mate_registration.limits+7]
/// The alignments are a witness: when the true offset is an implied one and
/// the bases do not contradict it (it scores at least 0, or pairs nothing),
/// no offset the alignments do not imply is registered unless it refutes the
/// truth (limit 2, through base errors). Another implied
/// offset can be (limit 2): a forward mate spelled `1M23D2M22S` against a
/// 2-base reverse mate implies 1 (the truth, pairing only Q0 bases) and 24,
/// which pairs one agreeing base and is registered at a `min_score` of 1.
#[hegel::test(test_cases = crate::pinned::cases(CASES))]
fn an_implied_truth_the_bases_do_not_contradict_is_never_overruled(tc: TestCase) {
    let params = draw_params(&tc);
    let case = draw_case(&tc, &params);
    let built = build(&case, draw_layout(&tc), &[]);
    note_built(&tc, &built);
    let truth = case.true_offset();
    let uncontradicted = evidence(&built, truth, &params).map_or(0, Evidence::score) >= 0;
    if !(implied_offsets(&built).contains(&truth) && uncontradicted) {
        return;
    }
    if let MateRegistration::Registered(reg) = built.register(&params) {
        assert!(
            reg.offset() == truth
                || implied_offsets(&built).contains(&reg.offset())
                || refutes(&built, reg.offset(), truth, &params),
            "registered {} instead of {truth}",
            reg.offset()
        );
    }
}

/// A 294-base molecule with two copies of a 32-base unit, read 150 bases from
/// each end and aligned plainly at the truth (offset 144, a 6-base overlap).
/// Offset 112 pairs 38 agreeing bases, a unit more than the truth, but the
/// truth is implied and its 6 bases agree.
// r[verify mate_registration.ambiguity+5]
#[test]
fn a_unit_off_offset_does_not_overrule_an_uncontradicted_implied_one() {
    let t = b"AGCATGGCCCAGCGTACCACTGCGAATGAACGCGCGGGAGTGCACAAATTCGGCGATAAGCATGGCCCAGCGTACCACTGCGAATGAACGCGCGGGAGTGCACAAATTCGGTGAGGGTGGAAGTTCCTATCTAGCCAATGAAGTGAGGGTGGAAGTTCCTATCTAGCCAATGAAGTGAGGGTGGAAGTTCCTTCCTTGCAAAGTGGAAGCGAGCTACCATGACAGAGACGCGGTCCTGTTATAGACGTAGGAATCCACAGTTCTCCTAGTAAACTGATACGTTGTAACATCAAA";
    let q = [30u8; 150];
    let built = explicit_pair(&t[..150], &t[144..], 144, [&q, &q]);
    let params = RegistrationParams::default();
    assert_eq!(evidence(&built, 112, &params).unwrap().score(), 38);
    assert_eq!(built.register(&params), MateRegistration::Ambiguous);
}

/// Mates 9 bases apart in a repeat of a 54-base unit, aligned plainly at the
/// truth (offset 159, no shared base). Offset 105 pairs 45 agreeing bases,
/// but the implied offset pairs nothing and so is not contradicted.
// r[verify mate_registration.ambiguity+5]
#[test]
fn a_unit_off_offset_does_not_overrule_mates_that_do_not_meet() {
    let t = b"TTTTTTTTTTTTTTTTTTTTTTTTTTTTTAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAATTAACTCGTTATGAAAGTGCAGGTTCGGAAATGGGGGGTGGTTGGAATCTTTGCTTAATTCGTTATGAAAGTGCAGGTTCGGAAATGGGGGGTGGTTGGAATCTTTGCTTAATTCGTTATGAAAGTGCAGGTTCGGAAATGGGGGGTGTCCAAATAAAATTACATCGCGATACCTACGACCACAGTCGTTGGCTCCATTAAAGGGACAATTGAAGTAATGATAGATCATCAATCCTTTTCGAGATTTTC";
    let q = [30u8; 150];
    let built = explicit_pair(&t[..150], &t[159..], 159, [&q, &q]);
    let params = RegistrationParams::default();
    assert_eq!(evidence(&built, 105, &params).unwrap().score(), 45);
    assert_eq!(built.register(&params), MateRegistration::Ambiguous);
}

// r[verify mate_registration.limits+7]
/// Limit 3 happens: a one-base insertion error in the reverse mate, 25 bases
/// before the end of a 100-base overlap in random sequence. The offset of the
/// 75 bases before it is registered: the inserted base and the 24 after it
/// are paired with the wrong template bases, which leaves 21 disagreements
/// in `mismatches()` and a score of 16.
#[test]
fn an_insertion_error_near_the_overlap_end_is_registered_with_its_mismatches() {
    let t = ascii(&xorshift_bases(11, 200));
    let t = t.as_bytes();
    let inserted = if t[125] == b'G' { b'C' } else { b'G' };
    let reverse = [&t[50..125], &[inserted], &t[125..199]].concat();
    let q = [30u8; 150];
    let built = explicit_pair(&t[..150], &reverse, 50, [&q, &q]);
    let result = built.register(&RegistrationParams::default());
    let MateRegistration::Registered(reg) = &result else { panic!("{result:?}") };
    // Reverse index `k` reads template base `50 + k` before the insertion
    // (k < 75) and `49 + k` after it.
    let misplaced = reg.pairs().filter(|&(f, r)| r.get() >= 75 && f.get() != r.get() + 49).count();
    assert_eq!((reg.offset(), reg.compared(), reg.mismatches(), reg.score()), (50, 100, 21, 16));
    assert_eq!(misplaced, 25);
}

// r[verify mate_registration.ambiguity+5]
// r[verify mate_registration.periodic+5]
/// Real reads at chr12:100191106, an `(AC)×22` tract carrying an insertion of
/// one or more units. The reverse mate (`87S64M`) reads the tract whole, the
/// insertion and its left flank soft-clipped; the forward mate (`150M`) ends
/// in the tract. Offsets a unit or two off pair 50 or more tract bases for
/// free and score 8 or more, one of them the implied offset, but each
/// disagrees at Q20 flank bases where offset 34 agrees: offset 34 refutes
/// them, and the copy windows hold as many disagreements.
#[test]
fn a_soft_clipped_insertion_in_an_ac_tract_is_registered() {
    let built = sam_pair(
        [
            "100190987",
            "150M",
            "GCAGGCCTGGGGTGTGTAGCCATCATTTACAGAGCACTTACAATCAGTCAGGCAGTGTGCTAGGCATTTCTTATTTGTAACCTTAACAACACTCTCACTGATCCAGAGAGGGAGAGGTTTACACACACACACACACACACACACACACAC",
            "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII9IIIIIIIIIIIIIII9III",
        ],
        [
            "100191106",
            "87S64M",
            "AGCGTGCAAGAACTCACGTAGAGTGTGAGATATGTTTTGTGTGTGACCTCCAAAACACGCTCCCGGATACAGAGAGAGAGAGGGGTATACACACACACACACACACACACACACACACACACACACACACACTCCAAGAGGATATGAGGGC",
            "9-9--9-I------9--------99--99-I-9-9-9I-9-I999---9----9--99-I99-I---9-9I-IIII-I9III--9I-IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
        ],
    );
    let params = RegistrationParams::default();
    assert_eq!(implied_offsets(&built), [32]);
    assert!(evidence(&built, 32, &params).unwrap().score() >= 8);
    assert!(refutes(&built, 34, 32, &params));
    let result = built.register(&params);
    let MateRegistration::Registered(reg) = &result else { panic!("{result:?}") };
    assert_eq!(reg.offset(), 34);
}

// r[verify mate_registration.ambiguity+5]
/// Real reads at chr12:113616044, an insertion of one `A` in an `A×10` tract
/// that both alignments hide (`111M40S` and `32S117M`), so the implied offset
/// is the other allele's, one off. It scores above `rival_score` on its free
/// tract agreements, and disagrees at seven Q20 flank bases where offset 68
/// agrees.
#[test]
fn a_rival_that_is_the_implied_offset_is_refuted_by_the_flank() {
    let built = sam_pair(
        [
            "113615944",
            "111M40S",
            "ATACCGCTCGGGTGATGGGTGCACCAAAATCTCACAAATCACCACTAAAGAACTTATTCCTGTTACCAAATACCACCTGTTTCCCAAAAACCTATGGAGAGAAAAAAAAAAAGAAAAAAAAAACAAGTCCTGGGCTACCCCAGTCTTTCTT",
            "9IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII9IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII9IIIII-IIIIIIIIIII9IIIIIII--I-II9-III----I-9--999--9--9-9---999--I",
        ],
        [
            "113616043",
            "32S117M",
            "AAGCCCCCCTTTTTTCCAAAAACCCGGGGGAAAGAAAAAAAAAAGAAAAAGAAAATCAGGCCTGGGATGATCCAGTCTTTGCTTCACAGTGATAGAGGAGAAACTGTGGCTCAGAGAGCAGCACTAATACCTGGATGTCTGGCTCCTGG",
            "99---9-9I-II9I--I9IIIIII--9-II-9--IIIIIIIIIIIIII9IIIIIIIIIIIIII9I-II-IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII9IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
        ],
    );
    let params = RegistrationParams::default();
    assert_eq!(implied_offsets(&built), [67]);
    assert!(evidence(&built, 67, &params).unwrap().score() >= 8);
    assert!(refutes(&built, 68, 67, &params));
    let result = built.register(&params);
    let MateRegistration::Registered(reg) = &result else { panic!("{result:?}") };
    assert_eq!(reg.offset(), 68);
}

// r[verify mate_registration.ambiguity+5]
/// Real reads at chr12:947886, a 2-base deletion in an `A×16` tract that the
/// alignments (`132M16S`, `36S115M`) hide: they imply offset 70, which scores
/// 2, not below 0, though it disagrees at 11 Q20 bases. Offset 68 refutes it,
/// so the alignment witness stands aside.
#[test]
fn an_implied_offset_the_best_refutes_is_no_witness() {
    let built = sam_pair(
        [
            "947780",
            "132M16S",
            "GAGGAGGCTGAGATAGGAGAAGCACTTGAACCCAGGAGGTGAGGTTGCAGTGAGCCCAGATACACCATTGCACTCCACCCTGGGCAACAAGAGTGAAACTTCATCTCAAAAAAAAAAAAAAAAAAAAAAAAACACCCCCACAAACCCC",
            "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII9-IIIIIIIIIIIIIIIIIIIIII9IIIIIIIIII---IIII-I--II-9I",
        ],
        [
            "947886",
            "36S115M",
            "TGCCCCCCACCTTGGGAAAAAAGGGGAAAACTTCCCCAAAAAAAAAAAAAAAAAAAAAAAAAAACTGCCCTAAACGATACCAGACCTGAGGCCACTGAATTACCTGACCCAACCCAAGAGTTAAATGCTAGTTTCCAAAAACTTAAGTTTT",
            "9---9--I-I---9I--9I-9-9-99-99----9--9--IIIIIIIIIIIIII-IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII9IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
        ],
    );
    let params = RegistrationParams::default();
    assert_eq!(implied_offsets(&built), [70]);
    assert!((0..8).contains(&evidence(&built, 70, &params).unwrap().score()));
    assert!(refutes(&built, 68, 70, &params));
    let result = built.register(&params);
    let MateRegistration::Registered(reg) = &result else { panic!("{result:?}") };
    assert_eq!(reg.offset(), 68);
}

// r[verify mate_registration.periodic+5]
/// Real reads at chr12:102640649, a 59-base reverse mate starting in an
/// `A×18` tract. The template at the best offset holds a window of period 3
/// that scores 8 over 52 comparisons with 11 disagreements: no tandem copy.
#[test]
fn a_copy_window_with_many_disagreements_is_no_copy() {
    let built = sam_pair(
        [
            "102640557",
            "111M1D17M20S",
            "GGAAAACTACTTGAATACAGGAGGTGGAGGTTGCAGTGAGCCAAGATTGTACCACTGCACTCCAGCCTGGATGACAGAGTAAGCCTCTGTCTCAAAAAAAAAAAAAAAGGAAAAAAAAAGAAAAAAAACCCCCAAACAAAAAATGACA",
            "III9IIIII-IIIIIIIIIIIIIIIIII9IIIIIIIIIIIIIIIIIIIIIIIII9IIIII-III-IIIIIIIIIIIIIIII-I-IIIIIIIIIIII-IIIIII9I--I-IIIII99--9-99-9999999--99--999-99999-9I",
        ],
        [
            "102640652",
            "59M",
            "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAATCAACAAGCAAAAAATGACAGCCC",
            "IIIIIIIIIIIIIIIIIIIIIIIIIIII9IIIIIIIIIIIIIIIIIIIIIIIIII-III",
        ],
    );
    let params = RegistrationParams::default();
    let result = built.register(&params);
    let MateRegistration::Registered(reg) = &result else { panic!("{result:?}") };
    assert_eq!(reg.offset(), 93);
}

// r[verify mate_registration.ambiguity+5]
/// Real reads at chr12:99332689, an `A×12` tract whose bases in the forward
/// mate are mostly below Q20. Offset 81 scores 8 and trails the best one by 3
/// disagreements, a lead of 8: below the bar, so it stays a rival.
#[test]
fn a_rival_trailing_by_less_than_the_bar_stands() {
    let built = sam_pair(
        [
            "99332606",
            "115M36S",
            "AACAAGTATTGGAGACATATAAGGAAGGTGGTGATCCAGGTTTTTAGCACTGGAACAGTTTTTCTAAAGGTGAGCTGAGCTTTCAAAAAAAAAAAAGATTTTTTTCCTTTTTCCAAGGGGAACCCTGGGGCTTTTGGGAAAGACGGAAGAA",
            "-IIII-9IIIIII-III999I99IIIIIIII9I-II----IIIII-------999---99999-9--99-99-999--999-9-9-99I-99-99-9--999999--999--999---9--99----9---9-----------9--9-99I",
        ],
        [
            "99332686",
            "114M",
            "TTCCAAAAAAAAAAAAGCTTTTTGGCGTTTTTCCAGGTGGACCATGGGGCAGTGGGGGCAGGATGAAGGAAAGGGGAGAAAGAAAGGTGGACAAGGGAGAGGAAACAATCTTAA",
            "99--IIIII99III99-999-9---9--9--99-999-I9I--999I9-9--99-II9III99-I--I-I--II--II9II9II-I9I9-I99I-I9II-IIII9III9IIIII",
        ],
    );
    let params = RegistrationParams::default();
    assert_eq!(built.register(&params), MateRegistration::Ambiguous);
}

// r[verify mate_registration.ambiguity+5]
/// Real reads at chr12:130167403 in a `(CT)×13` tract whose true overlap is 4
/// to 10 bases. Offset 125, 16 from every implied one, scores 12; implied
/// offset 141 scores 2 and the best leads it by 8, so it stays a witness.
#[test]
fn an_implied_offset_the_best_does_not_refute_stays_a_witness() {
    let built = sam_pair(
        [
            "130167249",
            "151M",
            "AAATGACTGATCTTGTTTACGAATGTGAAGGGATTGTGACATGTGGCTGGGTTGGGCGCAGCTGGGTGAGTTTAACAGTGAGCAGTGCAAGGAGCAGCTGTAGAGCTTCCAAGCAAAATGCTCCAAGGTCTTCCTCTCCCTCTCTCTCTCT",
            "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII9IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII9IIIIII9III-IIIIIIIIIIIII9III",
        ],
        [
            "130167396",
            "8M2I121M4I12M",
            "CTCTCTTCCTCTCTCTCTCTCTCTCTCTCTCTCTCTACTAAGCTGAAATCTGACCCTCCCTCACATACAGACAGTGAGTTTTAGGAGAAGCATCAAGGCCTTAAGTCAGAAAGCTGGGAAAAAAAAGAAAGAAAAGAAAGAAGGGAG",
            "IIIIII9II9III-III9III9IIIIIIIII9IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII9IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
        ],
    );
    let params = RegistrationParams::default();
    assert_eq!(built.register(&params), MateRegistration::Ambiguous);
}

// r[verify mate_registration.limits+7]
/// Limit 3 happens, on real reads at chr12:118462926: an `A×16` tract that
/// the forward mate reads as `A15` (`36M1D32M`) and the reverse mate, behind
/// a junk 10-base clip, as `A16`. The two readings are a base apart, and the
/// flank after the tract refutes the offset of the reading before it.
#[test]
fn a_mate_that_slipped_in_a_homopolymer_is_registered_with_its_mismatches() {
    let built = sam_pair(
        [
            "118462891",
            "36M1D32M",
            "ACTCCAGCCTGGGTGACAAGAGTGAAACTCCATCTCAAAAAAAAAAAAAAAGAACTGGGGCTTTCCCC",
            "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII-9I---III9-II9I-I",
        ],
        [
            "118462926",
            "10S106M",
            "AACCCCCACCCAAAAAAAAAAAAAAAAGAACTGGGGCTTTCCTCAGGATTGGATACTGATAAGAAGTGGGAGGAATTCTACGATTGGGCTTCTTAATAAATCTTATCTAAAGGGAG",
            "I9-9-I-----9IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
        ],
    );
    let params = RegistrationParams::default();
    let result = built.register(&params);
    let MateRegistration::Registered(reg) = &result else { panic!("{result:?}") };
    assert_eq!((reg.offset(), reg.mismatches()), (24, 1));
}

// r[verify mate_registration.ambiguity+5]
// r[verify mate_registration.periodic+5]
/// The shape of chr12:100191106, built with its truth: a molecule with `(AC)×23`
/// between pseudo-random flanks, the reference one copy short. The reverse
/// mate reads the whole tract with both flanks and soft-clips the insertion
/// and the left flank (`14S136M`); the forward mate ends in the tract. The
/// implied offset, 46, is the other allele's and pairs the 44 tract bases of
/// the overlap for free, but disagrees across the 12 flank bases where the
/// truth, 48, agrees.
#[test]
fn an_insertion_a_spanning_mate_soft_clips_is_registered_at_the_truth() {
    let (forward_len, reverse_len, template_len) = (104, 150, 198);
    let mut case = Case::clean(
        forward_len,
        reverse_len,
        template_len,
        xorshift_bases(0xac, (forward_len + reverse_len + template_len) as usize),
    );
    let unit = IupacBase::from_ascii_slice(b"AC");
    Tract { start: reverse_len + 60, len: 46, unit, diverged: vec![] }.lay(&mut case.universe);
    case.indel = Some(Indel::Insertion { at: 60, len: 2 });
    case.aligners = [
        Aligner { spelling: Spelling::Ungapped, anchor: Anchor::Start, ..PLAIN },
        Aligner { spelling: Spelling::ClipBeyond, anchor: Anchor::End, ..PLAIN },
    ];
    let (built, result) = pinned(&case);
    let params = RegistrationParams::default();
    assert_eq!(
        (cigar_text(&built.cigars[0]), cigar_text(&built.cigars[1])),
        ("104M".into(), "14S136M".into())
    );
    assert_eq!((case.true_offset(), implied_offsets(&built)), (48, vec![46]));
    assert!(evidence(&built, 46, &params).unwrap().score() >= 8);
    let MateRegistration::Registered(reg) = &result else { panic!("{result:?}") };
    assert_eq!(reg.offset(), 48);
}

// r[verify mate_registration.periodic+5]
// r[verify mate_registration.limits+7]
/// A molecule with a 64-base unit, read 150 bases from each end, the truth
/// (146) a 4-base overlap and the alignments one unit short (82). Offset 82
/// pairs 68 tract bases that all agree; the copy windows of period 64 reach
/// into the flanks, where each read disagrees with itself, but the overlap
/// holds no disagreement, so the copy stands and the pair stays ambiguous.
#[test]
fn flanks_beyond_the_overlap_do_not_refute_a_copy() {
    let forward = b"TCTCTAAACAGATGGTTTCCAAGCTCACCTTCTGATGTATAGCGATTAGAAAATTTTGGACTCTCGACCTACACAGTACTTATGGCGTGACAGATGTTCCGCAAGATGAAGAGTGTGACATGGTCTCTCGACCTACACAGTACTTATGGC";
    let reverse = b"TGGCGTGACAGATGTTCCGCAAGATGAAGAGTGTGACATGGTCTCTCGACCTACACAGTACTTATGGCGTGACAGATGTTCCGCAAGATGTCGGATCCAGTTTAAACAAGGTGCTAAATGTTATCTTTCCCGCTCCAGAAAGCCAATCAC";
    let q = [30u8; 150];
    let built = explicit_pair(forward, reverse, 82, [&q, &q]);
    let params = RegistrationParams::default();
    assert_eq!(evidence(&built, 146, &params).unwrap().score(), 4);
    assert_eq!(evidence(&built, 82, &params).unwrap().score(), 68);
    assert_eq!(built.register(&params), MateRegistration::Ambiguous);
}

// r[verify mate_registration.periodic+5]
// r[verify mate_registration.limits+7]
/// Limit 1 happens with diverged copies: a 64-base unit whose copies differ at
/// one base in ten, error-free reads, the truth (146) a 4-base overlap and the
/// alignments two units short (18). The truth is two units, beyond
/// `max_shift`, from the implied offset and never weighed; the overlap holds
/// disagreements between the diverged copies, which refute period 64, and
/// period 128 is not checked. The implied offset is registered.
#[test]
fn diverged_copies_two_units_off_register_the_implied_offset() {
    let forward = b"GTGGTGGACAAATATCGGAACTCAGTCTGATTCTGGTGTTCCCGTCCAGCCTTATTGTACAAACCCGCAAACGACGACGCATTATCTAGTCTCATTCTGGTGTACCCATCCAGCCTTATTGGACAAACCCGCAAAAGACCACGGATCTCT";
    let reverse = b"CTCTCATTCCCATTTTGGTGGATCAATCCAGCCTTATGGGACAAACCGGCAAAAGACCACGCATCACCCAGTCTCATTCGAGTGTTCCCATCGAGCCTTATAGGACAAACACGCAAAAGACCAAGGATCACGCCCATCTCTATATGCGTG";
    let q = [30u8; 150];
    let built = explicit_pair(forward, reverse, 18, [&q, &q]);
    let params = RegistrationParams::default();
    assert_eq!(implied_offsets(&built), [18]);
    assert_eq!(evidence(&built, 146, &params).unwrap().score(), 4);
    assert!(!considered(&built, 146, &params));
    let result = built.register(&params);
    let MateRegistration::Registered(reg) = &result else { panic!("{result:?}") };
    assert_eq!(reg.offset(), 18);
}

// r[verify mate_registration.limits+7]
/// Limit 2 happens through coincident errors: an `AGCAAC` tract, the
/// alignments two units short (60) of the truth (72), and three pairs of
/// identical errors, one in each mate, that line up under offset 60. The truth
/// scores 66, but offset 60 leads it by 12, the bar, on the positions the
/// errors make it disagree, so offset 60 refutes it and is registered.
#[test]
fn three_coincident_error_pairs_register_the_offset_they_line_up_under() {
    let forward = b"CGGCCATTCCACATTAACGGCGGAGAAATTCTAACAACAAGCCACCTAGATCCCGATTCTAGCAACAGAAACAGCAACAGCAACAGCAACAGCAACAGCAACAGCAACAGCAACAGCAACAGCAACAGCAACAGCAACAACAACGGCAAC";
    let reverse = b"AGCAACAGAAACAGCAACAGCAACAGCAACAGCAACAGCAACAGCAACAGCAACAGCAACAGCAACAGCAACAGCAACAACAACGGCAACTTATTTAGCACCCGAATCGGCGCCAAGGGTAGGACGAGGCCACACCGGCTTTGCCCTCGA";
    let q = [30u8; 150];
    let built = explicit_pair(forward, reverse, 60, [&q, &q]);
    let params = RegistrationParams::default();
    assert_eq!(evidence(&built, 72, &params).unwrap().score(), 66);
    assert_eq!(lead(&built, 60, 72, &params), bar(&params));
    assert!(refutes(&built, 60, 72, &params));
    let result = built.register(&params);
    let MateRegistration::Registered(reg) = &result else { panic!("{result:?}") };
    assert_eq!(reg.offset(), 60);
}

// r[verify mate_registration.ambiguity+5]
/// Both mates start in an `AAGT` repeat: the truth (4) pairs 13 agreeing
/// bases, and offset 0 pairs four more repeat bases for free and one
/// disagreement, scoring 13 as well. The truth refutes offset 0 (lead 4, the
/// bar at `min_score` 0), but a tie is ambiguous.
#[test]
fn a_refuted_offset_that_ties_the_truth_is_ambiguous() {
    let forward = b"AAGTAAGTAAGTAAGTC";
    let reverse =
        b"AAGTAAGTAAGTCAGTCAAACATCTAGTACGGTCGATAAATACCACGTCTCAAGTCTAACACAGAGTTACTGGGAACATTCCGC";
    let built = explicit_pair(forward, reverse, 4, [&[30; 17], &[30; 84]]);
    let params =
        RegistrationParams { min_score: 0, rival_score: 0, max_shift: 4, ..Default::default() };
    assert_eq!(evidence(&built, 4, &params).unwrap().score(), 13);
    assert_eq!(evidence(&built, 0, &params).unwrap().score(), 13);
    assert!(refutes(&built, 4, 0, &params));
    assert_eq!(built.register(&params), MateRegistration::Ambiguous);
}

// r[verify mate_registration.limits+7]
/// Limit 1 happens with pure copies too, and registers neither the implied
/// offset nor the truth: two copies of a 47-base unit, error-free reads, the
/// alignments (42) two units short of the truth (136). The truth is beyond
/// `max_shift` of the implied offset and never weighed; the bases contradict
/// the implied offset, so the alignment witness stands aside, and offset 89,
/// one unit from each, is registered. The molecule holds exactly two copies,
/// so the copy check would not see this repeat at any `max_shift` either.
#[test]
fn pure_copies_two_units_off_register_an_offset_between() {
    let t = b"ACAGTACAAAGTTGGTACTTTAGACCTTCGACAAATCAGGATCTAATGCGCGTTTTTGTAGAGCTGTGGGACGTGACTGAGAGGCCACGTTGACGCCACTTAACTATCTCCGCATGAGAGTTTGGCGGCAGACCCTGAATCTGCTTCAAGTTATCTCCGCATGAGAGTTTGGCGGCAGACCCTGAATCTGCTTCAAGTCCAAGCCGAACCGCCATGACTTTGAGGTTATCACGCCACTGCTCTCCTGCAAATGACCTATCAGCTGGTACTATTTCACATCGAACGC";
    let q = [30u8; 150];
    let built = explicit_pair(&t[..150], &t[136..], 42, [&q, &q]);
    let params = RegistrationParams::default();
    assert_eq!(implied_offsets(&built), [42]);
    assert_eq!(evidence(&built, 136, &params).unwrap().score(), 14);
    assert!(!considered(&built, 136, &params));
    assert!(evidence(&built, 42, &params).unwrap().score() < 0);
    let result = built.register(&params);
    let MateRegistration::Registered(reg) = &result else { panic!("{result:?}") };
    assert_eq!((reg.offset(), reg.score(), reg.compared(), reg.mismatches()), (89, 13, 61, 12));
}

// r[verify mate_registration.ambiguity+5]
// r[verify mate_registration.limits+7]
/// A far implied offset is a witness too. In random sequence the truth is
/// 100, and the forward mate spelled `20M1000D130M` implies 130 (20 bases,
/// contradicted) and -870, a block pair a kilobase apart whose overlap is
/// empty: neither contradicted nor refuted, it keeps the best offset, which
/// is not implied, from being registered. Spelled `150M`, the same reads are
/// registered at the truth.
#[test]
fn an_implied_offset_with_an_empty_overlap_keeps_a_non_implied_best_ambiguous() {
    let t = ascii(&xorshift_bases(0xfa7, 250));
    let q = "I".repeat(150);
    let pair =
        |cigar: &str| sam_pair(["100000", cigar, &t[..150], &q], ["100130", "150M", &t[100..], &q]);
    let params = RegistrationParams::default();
    let far = pair("20M1000D130M");
    assert_eq!(implied_offsets(&far), [-870, 130]);
    assert_eq!(evidence(&far, -870, &params), None);
    assert!(evidence(&far, 130, &params).unwrap().score() < 0);
    assert_eq!(evidence(&far, 100, &params).unwrap().score(), 50);
    assert_eq!(far.register(&params), MateRegistration::Ambiguous);
    let MateRegistration::Registered(reg) = pair("150M").register(&params) else { panic!() };
    assert_eq!(reg.offset(), 100);
}
