//! Mate registration on two gapless, unclipped 150 bp mates with one implied
//! offset: pseudo-random sequence overlapping by 20, 75 and 130 bases (every
//! offset scored, every period checked, then registered), the same at
//! `max_shift` 150, and a 20-base tandem repeat covering a 75-base overlap
//! (ambiguous).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing, reason = "benches")]
#![allow(clippy::arithmetic_side_effects, clippy::cast_possible_truncation, reason = "benches")]

use criterion::{BenchmarkId, Criterion, criterion_group, criterion_main};
use seqair::bam::cigar::{CigarOp, CigarOpType};
use seqair::bam::{
    BamHeader, MateFields, MateRegistration, RecordIdx, RecordStore, RegistrationParams,
};
use seqair::reader::ResolveTid;
use seqair_types::{BamFlags, IupacBase, MappingQuality, Pos0};
use std::hint::black_box;

const READ_LEN: u32 = 150;

/// A pseudo-random template `300 - overlap` long.
fn random_template(overlap: u32) -> Vec<IupacBase> {
    let mut x: u64 = 0x9E37_79B9_7F4A_7C15;
    (0..2 * READ_LEN - overlap)
        .map(|_| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            [IupacBase::A, IupacBase::C, IupacBase::G, IupacBase::T][(x >> 62) as usize]
        })
        .collect()
}

/// A linked pair reading `template` from both ends.
fn pair(template: &[IupacBase]) -> (RecordStore, RecordIdx, RecordIdx) {
    let header = BamHeader::synthetic(1, 1_000_000);
    let tid = 0u32.resolve_tid(&header).unwrap();
    let template_len = template.len() as u32;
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

fn register_mates(c: &mut Criterion) {
    let mut group = c.benchmark_group("register_mates");
    let mut wide = RegistrationParams::default();
    wide.max_shift = 150;
    let mut repeat = random_template(75);
    let unit = repeat[..20].to_vec();
    for (i, b) in repeat.iter_mut().enumerate().skip(50).take(125) {
        *b = unit[i % 20];
    }
    let cases = [
        ("random", 20, RegistrationParams::default(), random_template(20)),
        ("random", 75, RegistrationParams::default(), random_template(75)),
        ("random", 130, RegistrationParams::default(), random_template(130)),
        ("random_max_shift_150", 75, wide, random_template(75)),
        ("random_max_shift_150", 130, wide, random_template(130)),
        ("repeat_unit_20", 75, RegistrationParams::default(), repeat),
    ];
    for (name, overlap, params, template) in cases {
        let (store, forward, reverse) = pair(&template);
        let result = store.register_mates(forward, reverse, &params);
        let registered = matches!(result, MateRegistration::Registered(_));
        assert_eq!(registered, name != "repeat_unit_20", "{name} {overlap}: {result:?}");
        group.bench_with_input(BenchmarkId::new(name, overlap), &overlap, |b, _| {
            b.iter(|| store.register_mates(black_box(forward), black_box(reverse), &params));
        });
    }
    group.finish();
}

criterion_group!(benches, register_mates);
criterion_main!(benches);
