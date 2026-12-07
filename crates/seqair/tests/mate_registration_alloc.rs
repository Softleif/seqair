//! Registration allocates nothing for reads of up to 300 bases and CIGARs of
//! up to four aligned blocks (`r[mate_registration.cost+3]`). Its own test
//! binary: the allocator counts every allocation of the process.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    clippy::cast_possible_truncation,
    reason = "test code"
)]

#[path = "../src/pinned.rs"]
mod pinned;

use hegel::prelude::*;
use seqair::bam::cigar::{CigarOp, CigarOpType, calc_matches_indels, compute_end_pos};
use seqair::bam::{BamHeader, MateFields, MateRegistration, RecordStore, RegistrationParams};
use seqair::reader::ResolveTid;
use seqair_types::{BamFlags, BaseQuality, IupacBase, MappingQuality, Pos0, QPos};
use std::alloc::{GlobalAlloc, Layout, System};
use std::cell::Cell;

/// The system allocator, counting the allocations the current thread makes
/// while it measures.
struct Counting;

thread_local! {
    static MEASURING: Cell<bool> = const { Cell::new(false) };
    static COUNT: Cell<usize> = const { Cell::new(0) };
}

fn note() {
    if MEASURING.with(Cell::get) {
        COUNT.with(|c| c.set(c.get() + 1));
    }
}

// SAFETY: every call is passed on to `System` unchanged.
unsafe impl GlobalAlloc for Counting {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        note();
        // SAFETY: the caller's contract is `System`'s.
        unsafe { System.alloc(layout) }
    }
    unsafe fn alloc_zeroed(&self, layout: Layout) -> *mut u8 {
        note();
        // SAFETY: the caller's contract is `System`'s.
        unsafe { System.alloc_zeroed(layout) }
    }
    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
        note();
        // SAFETY: the caller's contract is `System`'s.
        unsafe { System.realloc(ptr, layout, new_size) }
    }
    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        // SAFETY: the caller's contract is `System`'s.
        unsafe { System.dealloc(ptr, layout) }
    }
}

#[global_allocator]
static ALLOCATOR: Counting = Counting;

/// How many allocations `f` makes on this thread.
fn allocations<T>(f: impl FnOnce() -> T) -> (usize, T) {
    COUNT.with(|c| c.set(0));
    MEASURING.with(|m| m.set(true));
    let out = f();
    MEASURING.with(|m| m.set(false));
    (COUNT.with(Cell::get), out)
}

/// A CIGAR of `blocks` aligned blocks over `len` query bases, separated by
/// insertions, deletions or skips, with optional soft clips.
fn draw_cigar(tc: &TestCase, len: u32) -> Vec<CigarOp> {
    let clips = [
        tc.draw(gs::integers::<u32>().max_value(len / 4)),
        tc.draw(gs::integers::<u32>().max_value(len / 4)),
    ];
    let inner = len - clips[0] - clips[1];
    let blocks = tc.draw(gs::integers::<u32>().min_value(1).max_value(4.min(inner.max(1))));
    let mut ops = vec![CigarOp::new(CigarOpType::SoftClip, clips[0])];
    let mut left = inner;
    for b in 0..blocks {
        let take = if b + 1 == blocks {
            left
        } else {
            tc.draw(gs::integers::<u32>().min_value(1).max_value(left - (blocks - b - 1)))
        };
        let ty = tc.draw(gs::sampled_from(vec![
            CigarOpType::Match,
            CigarOpType::SeqMatch,
            CigarOpType::SeqMismatch,
        ]));
        ops.push(CigarOp::new(ty, take));
        left -= take;
        if b + 1 < blocks {
            let gap = tc.draw(gs::sampled_from(vec![CigarOpType::Deletion, CigarOpType::RefSkip]));
            ops.push(CigarOp::new(gap, tc.draw(gs::integers::<u32>().min_value(1).max_value(40))));
        }
    }
    ops.push(CigarOp::new(CigarOpType::SoftClip, clips[1]));
    ops.retain(|op| op.len() > 0);
    ops
}

// r[verify mate_registration.cost+3]
#[hegel::test(test_cases = pinned::cases(1000))]
fn registration_does_not_allocate(tc: TestCase) {
    let header = BamHeader::synthetic(1, 1_000_000);
    let tid = 0u32.resolve_tid(&header).unwrap();
    let mut params = RegistrationParams::default();
    params.min_score = tc.draw(gs::integers::<u32>().max_value(40));
    params.rival_score = tc.draw(gs::integers::<u32>().max_value(40));
    params.min_base_quality = BaseQuality::from_byte(tc.draw(gs::integers::<u8>()));
    params.max_shift = tc.draw(gs::sampled_from(vec![0, 64, 300, u32::MAX]));
    let unit = tc.draw(gs::integers::<usize>().min_value(1).max_value(80));
    let seed = tc.draw(gs::integers::<u64>());
    let template: Vec<IupacBase> = (0..700)
        .map(|i| {
            let x = (seed ^ (i % unit) as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 62;
            [IupacBase::A, IupacBase::C, IupacBase::G, IupacBase::T][x as usize]
        })
        .collect();
    let mut store = RecordStore::new();
    let mut lens = [0u32; 2];
    let mut pos = [Pos0::new(1000).unwrap(); 2];
    let shift = tc.draw(gs::integers::<u32>().max_value(400));
    pos[1] = Pos0::new(1000 + shift).unwrap();
    let mut idx = Vec::new();
    for (i, flags) in [(0usize, 0x1u16 | 0x40), (1, 0x1 | 0x10 | 0x80)] {
        let len = tc.draw(gs::integers::<u32>().min_value(1).max_value(300));
        lens[i] = len;
        let cigar = draw_cigar(&tc, len);
        let start = (pos[i].as_u32() - 1000) as usize;
        let seq = &template[start..start + len as usize];
        let qual =
            if tc.draw(gs::booleans()) { vec![0xFF; len as usize] } else { vec![30; len as usize] };
        let (matching, indels) = calc_matches_indels(&cigar);
        idx.push(
            store
                .push_fields(
                    pos[i],
                    compute_end_pos(pos[i], &cigar).unwrap(),
                    BamFlags::from(flags),
                    MappingQuality::from_byte(60),
                    matching,
                    indels,
                    b"frag",
                    &cigar,
                    seq,
                    &qual,
                    &[],
                    Some(tid),
                    MateFields { tid: Some(tid), pos: Some(pos[1 - i]), template_len: None },
                    &mut (),
                )
                .unwrap()
                .unwrap(),
        );
    }
    assert_eq!(store.link_mates().pairs, 1);
    let (count, _) = allocations(|| {
        let result = store.register_mates(idx[0], idx[1], &params);
        if let MateRegistration::Registered(reg) = &result {
            let walked: u32 = reg.pairs().map(|(f, r)| f.get() ^ r.get()).fold(0, |a, b| a ^ b);
            let partner = reg.partner(idx[0], QPos::new(lens[0] - 1));
            let template = reg.template(idx[1]);
            std::hint::black_box((walked, partner, template, reg.score()));
        }
        result
    });
    assert_eq!(count, 0, "registration allocated");
}
