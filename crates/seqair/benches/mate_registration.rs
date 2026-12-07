//! Mate registration on the common case: two gapless, unclipped 150 bp mates
//! with one candidate offset, overlapping by 20, 75 and 130 bases.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing, reason = "benches")]
#![allow(clippy::arithmetic_side_effects, clippy::cast_possible_truncation, reason = "benches")]

use criterion::{BenchmarkId, Criterion, criterion_group, criterion_main};
use seqair::bam::cigar::{CigarOp, CigarOpType};
use seqair::bam::{BamHeader, MateFields, RecordIdx, RecordStore, RegistrationParams};
use seqair::reader::ResolveTid;
use seqair_types::{BamFlags, IupacBase, MappingQuality, Pos0};
use std::hint::black_box;

const READ_LEN: u32 = 150;

/// A linked pair cut from a pseudo-random template `300 - overlap` long.
fn pair(overlap: u32) -> (RecordStore, RecordIdx, RecordIdx) {
    let header = BamHeader::synthetic(1, 1_000_000);
    let tid = 0u32.resolve_tid(&header).unwrap();
    let template_len = 2 * READ_LEN - overlap;
    let mut x: u64 = 0x9E37_79B9_7F4A_7C15;
    let template: Vec<IupacBase> = (0..template_len)
        .map(|_| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            [IupacBase::A, IupacBase::C, IupacBase::G, IupacBase::T][(x >> 62) as usize]
        })
        .collect();
    let cigar = [CigarOp::new(CigarOpType::Match, READ_LEN)];
    let qual = vec![30u8; READ_LEN as usize];
    let forward_pos = Pos0::new(1_000).unwrap();
    let reverse_pos = Pos0::new(1_000 + template_len - READ_LEN).unwrap();
    let mut store = RecordStore::new();
    let mut push = |pos: Pos0, mate: Pos0, flags: u16, seq: &[IupacBase]| {
        store
            .push_fields(
                pos,
                Pos0::new(pos.as_u32() + READ_LEN - 1).unwrap(),
                BamFlags::from(flags),
                MappingQuality::from_byte(60),
                READ_LEN,
                0,
                b"frag",
                &cigar,
                seq,
                &qual,
                &[],
                Some(tid),
                MateFields { tid: Some(tid), pos: Some(mate), template_len: None },
                &mut (),
            )
            .unwrap()
            .unwrap()
    };
    let forward = push(forward_pos, reverse_pos, 0x1 | 0x20 | 0x40, &template[..READ_LEN as usize]);
    let reverse = push(
        reverse_pos,
        forward_pos,
        0x1 | 0x10 | 0x80,
        &template[(template_len - READ_LEN) as usize..],
    );
    assert_eq!(store.link_mates().pairs, 1);
    (store, forward, reverse)
}

// r[verify mate_registration.cost]
fn register_mates(c: &mut Criterion) {
    let mut group = c.benchmark_group("register_mates");
    let params = RegistrationParams::default();
    for overlap in [20u32, 75, 130] {
        let (store, forward, reverse) = pair(overlap);
        assert!(matches!(
            store.register_mates(forward, reverse, &params),
            seqair::bam::MateRegistration::Registered(_)
        ));
        group.bench_with_input(BenchmarkId::new("gapless_150bp", overlap), &overlap, |b, _| {
            b.iter(|| store.register_mates(black_box(forward), black_box(reverse), &params));
        });
    }
    group.finish();
}

criterion_group!(benches, register_mates);
criterion_main!(benches);
