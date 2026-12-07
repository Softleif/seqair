//! Mate registration against a generator that builds the truth: a molecule
//! (template plus the adapters a short fragment reads into), two mates cut
//! from it, a reference derived from the template, and an aligner that spells
//! each mate's alignment its own way — gapped, clipped at the indel, or
//! ungapped through it. The true offset is known from the cut, never from the
//! alignments.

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

/// Where the template starts on the reference; far enough from zero that an
/// adapter aligned leftwards stays on it.
const BASE0: i64 = 10_000;
const ACGT: [IupacBase; 4] = [IupacBase::A, IupacBase::C, IupacBase::G, IupacBase::T];
const MAX_INDEL: u32 = 30;
const GOOD_QUAL: u8 = 30;
const POOR_QUAL: u8 = 5;

/// The template's difference from the reference, in template coordinates.
/// Both kinds leave at least one reference-matching template base on each
/// side, so each mate has a base every aligner places.
#[derive(Debug, Clone, Copy)]
enum Indel {
    /// Template bases `at..at + len` are not in the reference.
    Insertion { at: u32, len: u32 },
    /// `len` reference bases are missing from the template before `at`.
    Deletion { at: u32, len: u32 },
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
    /// Align read-through adapter bases as matches instead of clipping them.
    align_adapter: bool,
    lead_clip: u32,
    trail_clip: u32,
}

const PLAIN: Aligner = Aligner {
    spelling: Spelling::Gapped,
    anchor: Anchor::Start,
    align_adapter: false,
    lead_clip: 0,
    trail_clip: 0,
};

#[derive(Debug, Clone, Copy)]
enum ErrorKind {
    /// Another base at good quality: a mismatch that counts.
    Substitution(u8),
    N,
    /// Another base at poor quality: a mismatch that must not count.
    PoorSubstitution(u8),
}

#[derive(Debug, Clone, Copy)]
struct ReadError {
    forward: bool,
    at: u32,
    kind: ErrorKind,
}

#[derive(Debug, Clone)]
struct Case {
    forward_len: u32,
    reverse_len: u32,
    template_len: u32,
    /// `[left adapter: reverse_len][template][right adapter: forward_len]`.
    /// The forward mate reads `universe[reverse_len..][..forward_len]`, the
    /// reverse mate `universe[template_len..][..reverse_len]`.
    universe: Vec<IupacBase>,
    indel: Option<Indel>,
    forward: Aligner,
    reverse: Aligner,
    errors: Vec<ReadError>,
}

impl Case {
    fn true_offset(&self) -> i64 {
        i64::from(self.template_len) - i64::from(self.reverse_len)
    }

    fn overlap_len(&self) -> i64 {
        let (f, r, t) = (
            i64::from(self.forward_len),
            i64::from(self.reverse_len),
            i64::from(self.template_len),
        );
        f.min(t) - (t - r).max(0)
    }

    fn forward_template(&self) -> Range<QPos> {
        QPos::ZERO..QPos::new(self.forward_len.min(self.template_len))
    }

    fn reverse_template(&self) -> Range<QPos> {
        QPos::new(self.reverse_len.saturating_sub(self.template_len))..QPos::new(self.reverse_len)
    }

    /// The template position of read base `i` of the mate starting at
    /// universe index `start`, `None` for an adapter base.
    fn template_pos(&self, start: u32, i: u32) -> Option<u32> {
        let u = start + i;
        (self.reverse_len..self.reverse_len + self.template_len)
            .contains(&u)
            .then(|| u - self.reverse_len)
    }

    fn positions(&self, start: u32, len: u32, al: Aligner) -> Vec<Option<i64>> {
        let t_of = |i: u32| self.template_pos(start, i);
        let gapped: Vec<Option<i64>> = (0..len).map(|i| true_ref(self.indel, t_of(i)?)).collect();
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
                }
                .expect("every mate holds a reference-matching template base");
                let p = gapped[anchor as usize].unwrap();
                (0..len).map(|i| t_of(i).map(|_| p + i64::from(i) - i64::from(anchor))).collect()
            }
        };
        let mut spelled =
            if spelled.iter().any(Option::is_some) { spelled } else { gapped.clone() };
        if al.align_adapter {
            let template: Vec<u32> = (0..len).filter(|&i| t_of(i).is_some()).collect();
            if let (Some(&first), Some(&last)) = (template.first(), template.last()) {
                for i in 0..len {
                    if t_of(i).is_some() {
                        continue;
                    }
                    let anchor = if i < first { first } else { last };
                    if let Some(p) = spelled[anchor as usize] {
                        spelled[i as usize] = Some(p + i64::from(i) - i64::from(anchor));
                    }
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
        if clipped.iter().any(Option::is_some) { clipped } else { spelled }
    }

    fn reads(&self) -> [(Vec<IupacBase>, Vec<u8>); 2] {
        let cut = |start: u32, len: u32| {
            let seq = self.universe[start as usize..(start + len) as usize].to_vec();
            (seq, vec![GOOD_QUAL; len as usize])
        };
        let mut forward = cut(self.reverse_len, self.forward_len);
        let mut reverse = cut(self.template_len, self.reverse_len);
        let rotate = |b: IupacBase, by: u8| {
            let i = ACGT.iter().position(|&x| x == b).unwrap_or(0);
            ACGT[(i + usize::from(by)) % 4]
        };
        // Errors that introduce the same base in both mates can line up under
        // a wrong offset and read as a variant the molecule carries; then the
        // bases rightly favour that offset. Sequencing errors do not conspire,
        // so the reverse mate's substitutions avoid the forward mate's bases.
        let mut introduced = Vec::new();
        let ordered = self
            .errors
            .iter()
            .filter(|e| e.forward)
            .chain(self.errors.iter().filter(|e| !e.forward));
        for e in ordered {
            let (seq, qual) = if e.forward { &mut forward } else { &mut reverse };
            let at = (e.at as usize) % seq.len();
            match e.kind {
                ErrorKind::Substitution(by) if e.forward => {
                    seq[at] = rotate(seq[at], by);
                    introduced.push(seq[at]);
                }
                ErrorKind::Substitution(by) => {
                    let original = seq[at];
                    seq[at] = [by, by % 3 + 1, (by + 1) % 3 + 1]
                        .into_iter()
                        .map(|r| rotate(original, r))
                        .find(|b| !introduced.contains(b))
                        .unwrap_or(IupacBase::N);
                }
                ErrorKind::N => seq[at] = IupacBase::N,
                ErrorKind::PoorSubstitution(by) => {
                    seq[at] = rotate(seq[at], by);
                    qual[at] = POOR_QUAL;
                }
            }
        }
        [forward, reverse]
    }
}

/// A CIGAR spelling `positions`: unplaced bases outside the placed ones are
/// soft clips, inside them insertions; jumps are deletions.
fn cigar_from_positions(positions: &[Option<i64>]) -> (i64, Vec<CigarOp>) {
    let first = positions.iter().position(Option::is_some).expect("a placed base");
    let last = positions.iter().rposition(Option::is_some).expect("a placed base");
    let mut ops = Vec::new();
    let mut push = |op: CigarOpType, len: usize| {
        if len > 0 {
            ops.push(CigarOp::new(op, len as u32));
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

/// Changes to a built pair that make it one registration must refuse.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Tweak {
    None,
    SameStrand {
        reverse: bool,
    },
    HardClip {
        forward: bool,
        at_start: bool,
    },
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
}

fn build(case: &Case, reverse_first: bool, tweak: Tweak) -> Built {
    let [(fseq, fqual), (rseq, rqual)] = case.reads();
    let fpos = case.positions(case.reverse_len, case.forward_len, case.forward);
    let rpos = case.positions(case.template_len, case.reverse_len, case.reverse);
    let (fstart, mut fcigar) = cigar_from_positions(&fpos);
    let (rstart, mut rcigar) = cigar_from_positions(&rpos);
    if let Tweak::HardClip { forward, at_start } = tweak {
        let cigar = if forward { &mut fcigar } else { &mut rcigar };
        let h = CigarOp::new(CigarOpType::HardClip, 5);
        if at_start {
            cigar.insert(0, h);
        } else {
            cigar.push(h);
        }
    }
    let (frev, rrev) = match tweak {
        Tweak::SameStrand { reverse } => (reverse, reverse),
        _ => (false, true),
    };
    let fstart = if let Tweak::MoveForward(by) = tweak { fstart + by } else { fstart };
    let fpos0 = Pos0::new(u32::try_from(fstart).unwrap()).unwrap();
    let rpos0 = Pos0::new(u32::try_from(rstart).unwrap()).unwrap();
    let mut store = RecordStore::new();
    let mut push = |pos: Pos0,
                    mate_pos: Pos0,
                    reverse: bool,
                    first: bool,
                    cigar: &[CigarOp],
                    seq: &[IupacBase],
                    qual: &[u8]| {
        let mut flags = 0x1u16 | if first { 0x40 } else { 0x80 };
        if reverse {
            flags |= 0x10;
        }
        let (matching, indels) = calc_matches_indels(cigar);
        store
            .push_fields(
                pos,
                compute_end_pos(pos, cigar).unwrap(),
                BamFlags::from(flags),
                MappingQuality::from_byte(60),
                matching,
                indels,
                b"frag",
                cigar,
                seq,
                qual,
                &[],
                Some(tid(0)),
                MateFields { tid: Some(tid(0)), pos: Some(mate_pos), template_len: None },
                &mut (),
            )
            .unwrap()
            .unwrap()
    };
    let (forward, reverse) = if reverse_first {
        let r = push(rpos0, fpos0, rrev, false, &rcigar, &rseq, &rqual);
        let f = push(fpos0, rpos0, frev, true, &fcigar, &fseq, &fqual);
        (f, r)
    } else {
        let f = push(fpos0, rpos0, frev, true, &fcigar, &fseq, &fqual);
        let r = push(rpos0, fpos0, rrev, false, &rcigar, &rseq, &rqual);
        (f, r)
    };
    assert_eq!(store.link_mates().pairs, 1, "the two mates must link");
    Built {
        store,
        forward,
        reverse,
        seqs: [fseq, rseq],
        quals: [fqual, rqual],
        cigars: [fcigar, rcigar],
    }
}

/// The score of offset `d`, computed independently of the implementation:
/// `(compared, mismatches)`, `None` when the reads do not overlap at `d`.
fn oracle_score(built: &Built, d: i64, params: &RegistrationParams) -> Option<(u32, u32)> {
    let [f, r] = &built.seqs;
    let [fq, rq] = &built.quals;
    let min_q = params.min_base_quality.as_byte();
    let (mut any, mut compared, mut mismatches) = (false, 0, 0);
    for j in 0..f.len() as i64 {
        let k = j - d;
        if k < 0 || k >= r.len() as i64 {
            continue;
        }
        any = true;
        let (a, b) = (f[j as usize], r[k as usize]);
        let good = ACGT.contains(&a)
            && ACGT.contains(&b)
            && fq[j as usize] >= min_q
            && rq[k as usize] >= min_q;
        if good {
            compared += 1;
            mismatches += u32::from(a != b);
        }
    }
    any.then_some((compared, mismatches))
}

fn fits(params: &RegistrationParams, (compared, mismatches): (u32, u32)) -> bool {
    mismatches <= params.mismatches.allowed(compared)
}

fn acceptable(params: &RegistrationParams, score: (u32, u32)) -> bool {
    score.0 >= params.min_overlap.max(1) && fits(params, score)
}

/// Whether the truth is decidable from the bases alone: the true offset is
/// acceptable, no other offset is, and the overlap tells the true offset from
/// each of its period shifts.
fn bases_decide(built: &Built, case: &Case, params: &RegistrationParams) -> bool {
    let d = case.true_offset();
    if !oracle_score(built, d, params).is_some_and(|s| acceptable(params, s)) {
        return false;
    }
    let others_unacceptable = (-i64::from(case.reverse_len) + 1..i64::from(case.forward_len))
        .filter(|&o| o != d)
        .all(|o| oracle_score(built, o, params).is_none_or(|s| !acceptable(params, s)));
    // The overlap alone must tell `d` from `d ± p`: compare the overlap with
    // itself shifted by `p`, forward base `j` against the reverse base that
    // read template position `j - p` (or `j + p`).
    let [f, r] = &built.seqs;
    let [fq, rq] = &built.quals;
    let min_q = params.min_base_quality.as_byte();
    let shared =
        case.template_len.saturating_sub(case.reverse_len)..case.forward_len.min(case.template_len);
    let partner = |j: u32| (i64::from(j) - d) as usize;
    let differs = |j: u32, other: usize| {
        let (a, b) = (f[j as usize], r[other]);
        let counted =
            ACGT.contains(&a) && ACGT.contains(&b) && fq[j as usize] >= min_q && rq[other] >= min_q;
        u32::from(counted && a != b)
    };
    let shifts_told_apart = (1..=params.max_period).all(|p| {
        [(p, 0), (0, p)].into_iter().all(|(up, down)| {
            // The shift and the truth, over the same forward positions.
            let (mut any, mut shifted, mut truth) = (false, 0u32, 0u32);
            for j in shared.start + up..shared.end.saturating_sub(down) {
                any = true;
                shifted += differs(j, partner(j + down - up));
                truth += differs(j, partner(j));
            }
            !any || shifted > truth + params.ambiguity_margin
        })
    });
    others_unacceptable && shifts_told_apart
}

/// The offsets the two CIGARs propose, one per pair of aligned blocks.
fn alignment_offsets(built: &Built) -> Vec<i64> {
    let diagonals = |idx: RecordIdx, cigar: &[CigarOp]| {
        let mut reference = i64::from(built.store.record(idx).unwrap().pos.as_u32());
        let mut query = 0i64;
        let mut out = Vec::new();
        for op in cigar {
            let len = i64::from(op.len());
            match op.op_type() {
                CigarOpType::Match => {
                    out.push(reference - query);
                    reference += len;
                    query += len;
                }
                CigarOpType::Insertion | CigarOpType::SoftClip => query += len,
                CigarOpType::Deletion => reference += len,
                _ => {}
            }
        }
        out
    };
    let forward = diagonals(built.forward, &built.cigars[0]);
    let reverse = diagonals(built.reverse, &built.cigars[1]);
    forward.iter().flat_map(|f| reverse.iter().map(move |r| r - f)).collect()
}

fn xorshift_bases(seed: u64, len: usize) -> Vec<IupacBase> {
    let mut x = seed | 1;
    (0..len)
        .map(|_| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            ACGT[(x >> 62) as usize]
        })
        .collect()
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Repeat {
    /// Pseudo-random bases only.
    None,
    /// Maybe a tandem repeat anywhere, of any length.
    Anywhere,
    /// A tandem repeat covering exactly the overlap; unique flanks.
    Overlap,
    /// A tandem repeat covering the whole template.
    Template,
}

#[derive(Debug, Clone, Copy)]
struct Shape {
    /// `Some(m)`: the mates share at least `m` template bases.
    min_overlap: Option<u32>,
    /// `Some(g)`: the mates are `g` or more template bases apart.
    apart_by: Option<u32>,
    indel: bool,
    hidden: bool,
    clips: bool,
    substitutions: bool,
    repeat: Repeat,
}

const ANY: Shape = Shape {
    min_overlap: None,
    apart_by: None,
    indel: true,
    hidden: true,
    clips: true,
    substitutions: true,
    repeat: Repeat::Anywhere,
};

fn draw_case(tc: &TestCase, shape: Shape) -> Case {
    let min_len = shape.min_overlap.unwrap_or(12).max(12);
    let forward_len = tc.draw(gs::integers::<u32>().min_value(min_len).max_value(160));
    let reverse_len = tc.draw(gs::integers::<u32>().min_value(min_len).max_value(160));
    let template_len = match (shape.apart_by, shape.min_overlap) {
        (Some(gap), _) => {
            let low = forward_len + reverse_len + gap;
            tc.draw(gs::integers::<u32>().min_value(low).max_value(low + 50))
        }
        (None, Some(m)) => {
            tc.draw(gs::integers::<u32>().min_value(m).max_value(forward_len + reverse_len - m))
        }
        (None, None) => {
            tc.draw(gs::integers::<u32>().min_value(1).max_value(forward_len + reverse_len + 80))
        }
    };
    let total = (reverse_len + template_len + forward_len) as usize;
    let mut universe = xorshift_bases(tc.draw(gs::integers::<u64>()), total);

    let mut overlay = |start: usize, len: usize, unit: &[IupacBase]| {
        for (i, b) in universe.iter_mut().skip(start).take(len).enumerate() {
            *b = unit[i % unit.len()];
        }
    };
    let draw_unit = || {
        let n = tc.draw(gs::integers::<usize>().min_value(1).max_value(8));
        (0..n).map(|_| tc.draw(gs::sampled_from(ACGT.to_vec()))).collect::<Vec<_>>()
    };
    let first_shared = template_len.saturating_sub(reverse_len);
    let last_shared = forward_len.min(template_len);
    match shape.repeat {
        Repeat::None => {}
        Repeat::Anywhere => {
            if tc.draw(gs::booleans()) {
                let unit = draw_unit();
                let start = tc.draw(gs::integers::<usize>().max_value(total - 1));
                let len = tc.draw(gs::integers::<usize>().max_value(total - start));
                overlay(start, len, &unit);
            }
        }
        Repeat::Overlap => {
            let unit = draw_unit();
            let start = (reverse_len + first_shared) as usize;
            overlay(start, last_shared.saturating_sub(first_shared) as usize, &unit);
        }
        Repeat::Template => {
            let unit = draw_unit();
            overlay(reverse_len as usize, template_len as usize, &unit);
        }
    }

    let indel = (shape.indel && template_len >= 3 && tc.draw(gs::booleans())).then(|| {
        if tc.draw(gs::booleans()) {
            let len = tc.draw(
                gs::integers::<u32>().min_value(1).max_value(MAX_INDEL.min(template_len - 2)),
            );
            let at = tc.draw(gs::integers::<u32>().min_value(1).max_value(template_len - 1 - len));
            Indel::Insertion { at, len }
        } else {
            let len = tc.draw(gs::integers::<u32>().min_value(1).max_value(MAX_INDEL));
            let at = tc.draw(gs::integers::<u32>().min_value(1).max_value(template_len - 1));
            Indel::Deletion { at, len }
        }
    });

    let draw_aligner = || Aligner {
        spelling: if shape.hidden {
            tc.draw(gs::sampled_from(vec![
                Spelling::Gapped,
                Spelling::ClipBeyond,
                Spelling::Ungapped,
            ]))
        } else {
            Spelling::Gapped
        },
        anchor: if tc.draw(gs::booleans()) { Anchor::Start } else { Anchor::End },
        align_adapter: shape.clips && tc.draw(gs::booleans()),
        lead_clip: if shape.clips { tc.draw(gs::integers::<u32>().max_value(20)) } else { 0 },
        trail_clip: if shape.clips { tc.draw(gs::integers::<u32>().max_value(20)) } else { 0 },
    };
    let forward = draw_aligner();
    let reverse = draw_aligner();

    let params = RegistrationParams::default();
    let budget = params
        .mismatches
        .allowed(u32::try_from(case_overlap(forward_len, reverse_len, template_len)).unwrap_or(0));
    let n_subs =
        if shape.substitutions { tc.draw(gs::integers::<u32>().max_value(budget)) } else { 0 };
    let n_harmless = tc.draw(gs::integers::<u32>().max_value(4));
    let mut errors = Vec::new();
    for n in 0..n_subs + n_harmless {
        let by = tc.draw(gs::integers::<u8>().min_value(1).max_value(3));
        let kind = if n < n_subs {
            ErrorKind::Substitution(by)
        } else if tc.draw(gs::booleans()) {
            ErrorKind::N
        } else {
            ErrorKind::PoorSubstitution(by)
        };
        errors.push(ReadError {
            forward: tc.draw(gs::booleans()),
            at: tc.draw(gs::integers::<u32>().max_value(200)),
            kind,
        });
    }

    let case =
        Case { forward_len, reverse_len, template_len, universe, indel, forward, reverse, errors };
    tc.note(&format!(
        "F={forward_len} R={reverse_len} T={template_len} d={} overlap={} indel={indel:?} fwd={forward:?} rev={reverse:?} errors={:?}",
        case.true_offset(),
        case.overlap_len(),
        case.errors
    ));
    tc.note(&format!(
        "universe {}",
        String::from_utf8_lossy(&IupacBase::to_ascii_slice(&case.universe))
    ));
    case
}

fn case_overlap(f: u32, r: u32, t: u32) -> i64 {
    i64::from(f.min(t)) - (i64::from(t) - i64::from(r)).max(0)
}

fn note_cigars(tc: &TestCase, built: &Built) {
    let [f, r] = &built.cigars;
    tc.note(&format!("forward {} reverse {}", crate::bam::CigarStr(f), crate::bam::CigarStr(r)));
}

// r[verify mate_registration.offset]
// r[verify mate_registration.candidates]
// r[verify mate_registration.search+2]
// r[verify mate_registration.best]
/// Soundness: whatever the bases and however the aligner spelled the mates,
/// a registration carries the true offset.
#[hegel::test]
fn a_registration_is_never_a_wrong_offset(tc: TestCase) {
    let case = draw_case(&tc, ANY);
    let built = build(&case, tc.draw(gs::booleans()), Tweak::None);
    note_cigars(&tc, &built);
    let result =
        built.store.register_mates(built.forward, built.reverse, &RegistrationParams::default());
    if let MateRegistration::Registered(reg) = result {
        assert_eq!(reg.offset(), case.true_offset(), "{reg:?}");
        assert_eq!((reg.forward(), reg.reverse()), (built.forward, built.reverse));
    }
}

// r[verify mate_registration.scoring]
// r[verify mate_registration.search+2]
// r[verify mate_registration.best]
/// Completeness: when the bases alone decide the offset (checked by brute
/// force over every offset), registration finds it, however the alignments
/// are spelled — an indel hidden under a clip or aligned through included.
///
/// Except where the search is not allowed to run: two unclipped, gapless
/// alignments whose one proposed offset overlaps by fewer than `min_overlap`
/// compared positions are not searched, so when an indel aligned through
/// with mismatches makes that offset wrong, the result is a refusal.
#[hegel::test]
fn decidable_overlaps_are_registered(tc: TestCase) {
    let params = RegistrationParams::default();
    let case = draw_case(
        &tc,
        Shape { min_overlap: Some(params.min_overlap), repeat: Repeat::None, ..ANY },
    );
    let built = build(&case, tc.draw(gs::booleans()), Tweak::None);
    note_cigars(&tc, &built);
    tc.assume(bases_decide(&built, &case, &params));
    let proposed = alignment_offsets(&built);
    if !proposed.contains(&case.true_offset()) {
        let plain =
            built.cigars.iter().all(|c| c.iter().all(|op| op.op_type() == CigarOpType::Match));
        if plain {
            let overlapping = proposed.iter().any(|&d| {
                oracle_score(&built, d, &params).is_some_and(|(c, _)| c >= params.min_overlap)
            });
            tc.assume(overlapping);
        }
        // The search tries at most `4 * (2 * max_shift + 1)` offsets here (two
        // blocks per mate at most), so it asks for at most five more compared
        // positions than `min_overlap`.
        let (compared, _) = oracle_score(&built, case.true_offset(), &params).unwrap();
        tc.assume(compared >= params.min_overlap + 5);
    }
    let result = built.store.register_mates(built.forward, built.reverse, &params);
    let MateRegistration::Registered(reg) = result else {
        panic!("expected a registration, got {result:?}");
    };
    assert_eq!(reg.offset(), case.true_offset());
    let (compared, mismatches) = oracle_score(&built, case.true_offset(), &params).unwrap();
    assert_eq!((reg.compared(), reg.mismatches()), (compared, mismatches));
}

// r[verify mate_registration.periodic+2]
// r[verify mate_registration.ambiguity]
/// An overlap that is periodic with a unit of at most `max_period` cannot
/// tell the offset from a shift by the unit, so it is never registered —
/// whatever the CIGARs say, and with unique flanks outside the overlap.
#[hegel::test]
fn periodic_overlaps_are_never_registered(tc: TestCase) {
    let params = RegistrationParams::default();
    let repeat = if tc.draw(gs::booleans()) { Repeat::Overlap } else { Repeat::Template };
    let case = draw_case(
        &tc,
        Shape { min_overlap: Some(params.min_overlap), substitutions: false, repeat, ..ANY },
    );
    let built = build(&case, tc.draw(gs::booleans()), Tweak::None);
    note_cigars(&tc, &built);
    let result = built.store.register_mates(built.forward, built.reverse, &params);
    assert!(!matches!(result, MateRegistration::Registered(_)), "{result:?}");
}

/// The brief's tandem-repeat case: a pure repeat around a long overlap, plain
/// alignments, and the result is `Ambiguous` rather than any other refusal.
// r[verify mate_registration.periodic+2]
#[hegel::test]
fn a_long_overlap_inside_a_repeat_is_ambiguous(tc: TestCase) {
    let params = RegistrationParams::default();
    let case = draw_case(
        &tc,
        Shape {
            min_overlap: Some(params.min_overlap + params.max_period),
            indel: false,
            hidden: false,
            clips: false,
            substitutions: false,
            repeat: Repeat::Template,
            ..ANY
        },
    );
    let built = build(&case, tc.draw(gs::booleans()), Tweak::None);
    let result = built.store.register_mates(built.forward, built.reverse, &params);
    assert_eq!(result, MateRegistration::Ambiguous);
}

// r[verify mate_registration.symmetric]
#[hegel::test]
fn argument_order_does_not_matter(tc: TestCase) {
    let case = draw_case(&tc, ANY);
    let built = build(&case, tc.draw(gs::booleans()), Tweak::None);
    let params = RegistrationParams::default();
    assert_eq!(
        built.store.register_mates(built.forward, built.reverse, &params),
        built.store.register_mates(built.reverse, built.forward, &params),
    );
}

// r[verify mate_registration.pairs]
// r[verify mate_registration.read_through]
/// The pairs are exactly the template positions both mates read, and
/// read-through is in neither template range.
#[hegel::test]
fn pairs_are_the_shared_template_positions(tc: TestCase) {
    let params = RegistrationParams::default();
    let case = draw_case(
        &tc,
        Shape { min_overlap: Some(params.min_overlap), repeat: Repeat::None, ..ANY },
    );
    let built = build(&case, tc.draw(gs::booleans()), Tweak::None);
    let MateRegistration::Registered(reg) =
        built.store.register_mates(built.forward, built.reverse, &params)
    else {
        return;
    };
    let (f, r, t) = (case.forward_len, case.reverse_len, case.template_len);
    // Template position `p` is forward index `p` and reverse index `p + r - t`.
    let expected: Vec<(QPos, QPos)> =
        (t.saturating_sub(r)..f.min(t)).map(|p| (QPos::new(p), QPos::new(p + r - t))).collect();
    assert_eq!(reg.pairs().collect::<Vec<_>>(), expected);
    assert_eq!(reg.pairs().len(), expected.len());
    for &(fq, rq) in &expected {
        assert_eq!(reg.partner(built.forward, fq), Some(rq));
        assert_eq!(reg.partner(built.reverse, rq), Some(fq));
    }
    let template_f = reg.template(built.forward).unwrap();
    let template_r = reg.template(built.reverse).unwrap();
    assert_eq!(template_f, case.forward_template());
    assert_eq!(template_r, case.reverse_template());
    for i in t..f {
        assert!(!template_f.contains(&QPos::new(i)), "forward read-through {i}");
        assert_eq!(reg.partner(built.forward, QPos::new(i)), None);
    }
    for i in 0..r.saturating_sub(t) {
        assert!(!template_r.contains(&QPos::new(i)), "reverse read-through {i}");
        assert_eq!(reg.partner(built.reverse, QPos::new(i)), None);
    }
}

// r[verify mate_registration.no_fit]
/// Mates that do not reach each other, aligned plainly, are `Apart`.
#[hegel::test]
fn plain_mates_that_do_not_meet_are_apart(tc: TestCase) {
    let case = draw_case(
        &tc,
        Shape { apart_by: Some(0), indel: false, hidden: false, clips: false, ..ANY },
    );
    let built = build(&case, tc.draw(gs::booleans()), Tweak::None);
    let result =
        built.store.register_mates(built.forward, built.reverse, &RegistrationParams::default());
    assert_eq!(result, MateRegistration::Apart);
}

// r[verify mate_registration.no_fit]
/// Mates further apart than any hidden indel and the search can bridge are
/// `Apart` however they are aligned.
#[hegel::test]
fn mates_far_apart_are_apart(tc: TestCase) {
    let params = RegistrationParams::default();
    let case =
        draw_case(&tc, Shape { apart_by: Some(params.max_shift + 2 * MAX_INDEL + 1), ..ANY });
    let built = build(&case, tc.draw(gs::booleans()), Tweak::None);
    note_cigars(&tc, &built);
    assert_eq!(
        built.store.register_mates(built.forward, built.reverse, &params),
        MateRegistration::Apart
    );
}

// r[verify mate_registration.unpaired]
#[hegel::test]
fn same_strand_and_hard_clipped_pairs_are_refused(tc: TestCase) {
    let case = draw_case(&tc, ANY);
    let tweak = if tc.draw(gs::booleans()) {
        Tweak::SameStrand { reverse: tc.draw(gs::booleans()) }
    } else {
        Tweak::HardClip { forward: tc.draw(gs::booleans()), at_start: tc.draw(gs::booleans()) }
    };
    let built = build(&case, tc.draw(gs::booleans()), tweak);
    let expected = match tweak {
        Tweak::SameStrand { .. } => UnpairedReason::SameStrand,
        _ => UnpairedReason::HardClipped,
    };
    let params = RegistrationParams::default();
    for (a, b) in [(built.forward, built.reverse), (built.reverse, built.forward)] {
        assert_eq!(built.store.register_mates(a, b, &params), MateRegistration::Unpaired(expected));
    }
}

fn pinned(case: &Case) -> (Built, MateRegistration) {
    let built = build(case, false, Tweak::None);
    let result =
        built.store.register_mates(built.forward, built.reverse, &RegistrationParams::default());
    (built, result)
}

fn cigar_text(cigar: &[CigarOp]) -> String {
    crate::bam::CigarStr(cigar).to_string()
}

// r[verify mate_registration.search+2]
/// The reviewer's counterexample: a 30 bp insertion in the overlap, the
/// forward mate `100M50S`, the reverse `50S100M`. The only block pair implies
/// an offset 30 off the true one; the search finds the true one.
#[test]
fn an_insertion_clipped_in_both_mates_is_registered_at_the_true_offset() {
    let case = Case {
        forward_len: 150,
        reverse_len: 150,
        template_len: 230,
        universe: xorshift_bases(0x5eed, 530),
        indel: Some(Indel::Insertion { at: 100, len: 30 }),
        forward: Aligner { spelling: Spelling::ClipBeyond, anchor: Anchor::Start, ..PLAIN },
        reverse: Aligner { spelling: Spelling::ClipBeyond, anchor: Anchor::End, ..PLAIN },
        errors: vec![],
    };
    let (built, result) = pinned(&case);
    assert_eq!(cigar_text(&built.cigars[0]), "100M50S");
    assert_eq!(cigar_text(&built.cigars[1]), "50S100M");
    let MateRegistration::Registered(reg) = result else { panic!("{result:?}") };
    assert_eq!(reg.offset(), 80);
    assert_eq!(reg.overlap(), QPos::new(80)..QPos::new(150));
    assert_eq!(reg.mismatches(), 0);
}

// r[verify mate_registration.read_through]
/// A 100 bp fragment read by two 150 bp mates: each reads 50 adapter bases,
/// which the aligner clips, and the offset is negative.
#[test]
fn a_read_through_pair_pairs_only_template_bases() {
    let case = Case {
        forward_len: 150,
        reverse_len: 150,
        template_len: 100,
        universe: xorshift_bases(0xadab, 400),
        indel: None,
        forward: PLAIN,
        reverse: PLAIN,
        errors: vec![],
    };
    let (built, result) = pinned(&case);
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

/// Two gapless mates with one candidate, overlapping inside a CA repeat with
/// unique flanks: the offset and the offset ± 2 fit equally.
// r[verify mate_registration.periodic+2]
#[test]
fn a_gapless_pair_overlapping_in_a_repeat_is_ambiguous() {
    let mut universe = xorshift_bases(0xca, 400);
    // Overlap is template 80..150, universe 230..300.
    for (i, b) in universe[230..300].iter_mut().enumerate() {
        *b = if i % 2 == 0 { IupacBase::C } else { IupacBase::A };
    }
    let case = Case {
        forward_len: 150,
        reverse_len: 150,
        template_len: 230,
        universe,
        indel: None,
        forward: PLAIN,
        reverse: PLAIN,
        errors: vec![],
    };
    assert_eq!(pinned(&case).1, MateRegistration::Ambiguous);
}

// r[verify mate_registration.scoring]
/// A mismatch at a poor-quality base and an `N` count for nothing; a good
/// mismatch counts.
#[test]
fn poor_bases_and_ns_do_not_count() {
    let base = Case {
        forward_len: 150,
        reverse_len: 150,
        template_len: 230,
        universe: xorshift_bases(0x9, 530),
        indel: None,
        forward: PLAIN,
        reverse: PLAIN,
        errors: vec![
            ReadError { forward: true, at: 100, kind: ErrorKind::PoorSubstitution(1) },
            ReadError { forward: false, at: 30, kind: ErrorKind::N },
        ],
    };
    let MateRegistration::Registered(reg) = pinned(&base).1 else { panic!() };
    assert_eq!((reg.compared(), reg.mismatches(), reg.low_quality_mismatches()), (68, 0, 1));

    let mut counted = base.clone();
    counted.errors.push(ReadError { forward: true, at: 120, kind: ErrorKind::Substitution(2) });
    let MateRegistration::Registered(reg) = pinned(&counted).1 else { panic!() };
    assert_eq!((reg.compared(), reg.mismatches()), (68, 1));
}

// r[verify mate_registration.no_fit]
/// Mates sharing fewer than `min_overlap` bases are too short to check.
#[test]
fn a_tiny_overlap_is_too_short() {
    let case = Case {
        forward_len: 150,
        reverse_len: 150,
        template_len: 295,
        universe: xorshift_bases(0x7, 600),
        indel: None,
        forward: PLAIN,
        reverse: PLAIN,
        errors: vec![],
    };
    assert_eq!(pinned(&case).1, MateRegistration::TooShort);
}

// r[verify mate_registration.no_fit]
/// Mates whose alignments overlap by 70 bases but whose bases disagree
/// everywhere are inconsistent.
#[test]
fn disagreeing_bases_are_inconsistent() {
    let case = Case {
        forward_len: 150,
        reverse_len: 150,
        template_len: 230,
        universe: xorshift_bases(0x3, 530),
        indel: None,
        forward: PLAIN,
        reverse: PLAIN,
        errors: (0..70)
            .map(|i| ReadError { forward: false, at: i, kind: ErrorKind::Substitution(1) })
            .collect(),
    };
    assert_eq!(pinned(&case).1, MateRegistration::Inconsistent);
}

// r[verify mate_registration.unpaired]
#[test]
fn unlinked_or_missing_records_are_refused() {
    let case = Case {
        forward_len: 50,
        reverse_len: 50,
        template_len: 80,
        universe: xorshift_bases(0x1, 180),
        indel: None,
        forward: PLAIN,
        reverse: PLAIN,
        errors: vec![],
    };
    let built = build(&case, false, Tweak::None);
    let params = RegistrationParams::default();
    assert_eq!(
        built.store.register_mates(built.forward, ri(9), &params),
        MateRegistration::Unpaired(UnpairedReason::MissingRecord)
    );
    assert_eq!(
        built.store.register_mates(built.forward, built.forward, &params),
        MateRegistration::Unpaired(UnpairedReason::NotMates)
    );
    let mut unlinked = build(&case, false, Tweak::None);
    unlinked.store.sort_by_pos();
    assert_eq!(
        unlinked.store.register_mates(ri(0), ri(1), &params),
        MateRegistration::Unpaired(UnpairedReason::NotMates)
    );
}

// r[verify mate_registration.params]
#[test]
fn the_default_allowance_is_ten_percent_but_at_least_one() {
    let allowance = RegistrationParams::default().mismatches;
    assert_eq!(allowance.allowed(0), 1);
    assert_eq!(allowance.allowed(19), 1);
    assert_eq!(allowance.allowed(20), 2);
    assert_eq!(allowance.allowed(130), 13);
}

// r[verify mate_registration.no_fit]
// r[verify mate_registration.unpaired]
/// A reverse mate wholly before its forward mate faces outward.
#[test]
fn an_outward_pair_is_refused() {
    let case = Case {
        forward_len: 50,
        reverse_len: 50,
        template_len: 80,
        universe: xorshift_bases(0x07, 180),
        indel: None,
        forward: PLAIN,
        reverse: PLAIN,
        errors: vec![],
    };
    let built = build(&case, false, Tweak::MoveForward(200));
    assert_eq!(
        built.store.register_mates(built.reverse, built.forward, &RegistrationParams::default()),
        MateRegistration::Unpaired(UnpairedReason::Outward)
    );
}

/// Two gapless 150 bp mates; the forward one aligns straight through an indel
/// at template position 40, which the reverse one does not reach, so the one
/// proposed offset is off by the indel's length.
fn aligned_through(template_len: u32, indel: Indel) -> Case {
    Case {
        forward_len: 150,
        reverse_len: 150,
        template_len,
        universe: xorshift_bases(0x1d, (300 + template_len) as usize),
        indel: Some(indel),
        forward: Aligner { spelling: Spelling::Ungapped, anchor: Anchor::Start, ..PLAIN },
        reverse: PLAIN,
        errors: vec![],
    }
}

// r[verify mate_registration.search+2]
/// A 70-base overlap carries the extra evidence the search asks for: the true
/// offset is registered although both CIGARs are `150M` and propose an offset
/// five bases off.
#[test]
fn a_deletion_aligned_through_is_registered_at_the_true_offset() {
    let (built, result) = pinned(&aligned_through(230, Indel::Deletion { at: 40, len: 5 }));
    assert_eq!(cigar_text(&built.cigars[0]), "150M");
    assert_eq!(cigar_text(&built.cigars[1]), "150M");
    assert_eq!(alignment_offsets(&built), [85]);
    let MateRegistration::Registered(reg) = result else { panic!("{result:?}") };
    assert_eq!(reg.offset(), 80);
    assert_eq!(reg.compared(), 70);
}

// r[verify mate_registration.search+2]
// r[verify mate_registration.no_fit]
/// A 12-base true overlap is too short for the evidence a search asks for
/// (`min_overlap` + 4 here): with the proposed offset overlapping by 17 the
/// pair is inconsistent; with it overlapping by 7 it is too short to search.
#[test]
fn a_short_overlap_aligned_through_is_refused() {
    let (built, result) = pinned(&aligned_through(288, Indel::Insertion { at: 40, len: 5 }));
    assert_eq!(cigar_text(&built.cigars[0]), "150M");
    assert_eq!(alignment_offsets(&built), [133]);
    assert_eq!(result, MateRegistration::Inconsistent);

    let (built, result) = pinned(&aligned_through(288, Indel::Deletion { at: 40, len: 5 }));
    assert_eq!(alignment_offsets(&built), [143]);
    assert_eq!(result, MateRegistration::TooShort);
}

// r[verify mate_registration.periodic+2]
/// A 5-base fragment read by a 20 bp and a 72 bp mate, both reads running on
/// into a `TTAAG` repeat in the adapter sequence. The true overlap is too short
/// to register; the search finds an offset 15 off that fits the repeat with two
/// mismatches. Its period shifts must be compared with it on the same
/// positions: judged against the mismatch allowance instead, they were ruled
/// out and the wrong offset was registered.
#[test]
fn a_search_hit_inside_a_repeat_is_not_registered() {
    let universe = IupacBase::from_ascii_slice(
        b"AAAAAGATTGCCTTCCTCTGATCCGCAGAGTAACATCACTGAACTGTGTTTTGCTAAGTTAAGTTAAGTTAAGTTAAGTTAAGTTTCGTTAAGGTGC",
    );
    let case = Case {
        forward_len: 20,
        reverse_len: 72,
        template_len: 5,
        universe,
        indel: None,
        forward: PLAIN,
        reverse: PLAIN,
        errors: vec![],
    };
    let (built, result) = pinned(&case);
    assert_eq!(cigar_text(&built.cigars[0]), "5M15S");
    assert_eq!(cigar_text(&built.cigars[1]), "67S5M");
    assert!(!matches!(result, MateRegistration::Registered(_)), "{result:?}");
}

/// A linked pair from explicit reads, both `nM`, the forward mate at 1000 and
/// the reverse mate `implied` further right, so its alignments imply offset
/// `implied`; `qual` gives every base of each read its quality.
fn explicit_pair(forward: &[u8], reverse: &[u8], implied: u32, qual: [&[u8]; 2]) -> Built {
    let fseq = IupacBase::from_ascii_slice(forward);
    let rseq = IupacBase::from_ascii_slice(reverse);
    let fcigar = vec![CigarOp::new(CigarOpType::Match, fseq.len() as u32)];
    let rcigar = vec![CigarOp::new(CigarOpType::Match, rseq.len() as u32)];
    let (fpos, rpos) = (Pos0::new(1000).unwrap(), Pos0::new(1000 + implied).unwrap());
    let mut store = RecordStore::new();
    let mut push = |pos: Pos0, mate: Pos0, flags: u16, cigar: &[CigarOp], seq: &[IupacBase], q: &[u8]| {
        let (matching, indels) = calc_matches_indels(cigar);
        store
            .push_fields(
                pos,
                compute_end_pos(pos, cigar).unwrap(),
                BamFlags::from(flags),
                MappingQuality::from_byte(60),
                matching,
                indels,
                b"frag",
                cigar,
                seq,
                q,
                &[],
                Some(tid(0)),
                MateFields { tid: Some(tid(0)), pos: Some(mate), template_len: None },
                &mut (),
            )
            .unwrap()
            .unwrap()
    };
    let f = push(fpos, rpos, 0x1 | 0x40, &fcigar, &fseq, qual[0]);
    let r = push(rpos, fpos, 0x1 | 0x10 | 0x80, &rcigar, &rseq, qual[1]);
    assert_eq!(store.link_mates().pairs, 1);
    Built {
        store,
        forward: f,
        reverse: r,
        seqs: [fseq, rseq],
        quals: [qual[0].to_vec(), qual[1].to_vec()],
        cigars: [fcigar, rcigar],
    }
}

// r[verify mate_registration.periodic+3]
// r[verify mate_registration.limits]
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
    let result =
        built.store.register_mates(built.forward, built.reverse, &RegistrationParams::default());
    assert_eq!(result, MateRegistration::Ambiguous);
}

// r[verify mate_registration.periodic+3]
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
    let result =
        built.store.register_mates(built.forward, built.reverse, &RegistrationParams::default());
    assert_eq!(result, MateRegistration::Ambiguous);
}

// r[verify mate_registration.ambiguity+2]
/// A 12-base overlap of two 150 bp mates in pseudo-random sequence, plain
/// alignments, no errors: its 12 agreements reach `min_score`, and the shifted
/// offsets that pair only a few positions of it are no rivals.
#[test]
fn a_twelve_base_overlap_in_unique_sequence_is_registered() {
    let case = Case {
        forward_len: 150,
        reverse_len: 150,
        template_len: 288,
        universe: xorshift_bases(64, 588),
        indel: None,
        forward: PLAIN,
        reverse: PLAIN,
        errors: vec![],
    };
    let MateRegistration::Registered(reg) = pinned(&case).1 else { panic!() };
    assert_eq!((reg.offset(), reg.compared(), reg.mismatches()), (138, 12, 0));
}
