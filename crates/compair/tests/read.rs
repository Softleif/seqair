//! What `Read` and `Haplotype` accept, and what they say when they do not.

#![allow(clippy::arithmetic_side_effects, reason = "test code")]

use compair::{
    Band, Base, BaseQuality, Error, Haplotype, Read, StandardEmission, Strand, align_banded,
    align_banded_f64, align_full, align_strips_simd,
};
use hegel::TestCase;
use hegel::generators as gs;

fn q(byte: u8) -> BaseQuality {
    BaseQuality::from_byte(byte)
}

/// Every quality track has to be as long as the read, and the error names the
/// track and both lengths so that a caller can see which one it got wrong.
#[test]
fn a_quality_track_of_the_wrong_length_names_itself() {
    let bases = vec![Base::A, Base::C, Base::G];
    let three = [q(30); 3];
    let two = [q(30); 2];
    let four = [q(30); 4];
    for (field, base_quals, insertion, deletion, gap, actual) in [
        ("base_quals", &two[..], &three[..], &three[..], &three[..], 2),
        ("insertion_quals", &three[..], &four[..], &three[..], &three[..], 4),
        ("deletion_quals", &three[..], &three[..], &two[..], &three[..], 2),
        ("gap_quals", &three[..], &three[..], &three[..], &[][..], 0),
    ] {
        let got = Read::new(bases.clone(), base_quals, insertion, deletion, gap, Strand::OT);
        assert_eq!(
            got.map(|_| ()),
            Err(Error::ReadLengthMismatch { field, expected: 3, actual }),
            "{field}"
        );
    }
    for (field, insertion_gap, deletion_gap, actual) in [
        ("insertion_gap_quals", &two[..], &three[..], 2),
        ("deletion_gap_quals", &three[..], &four[..], 4),
    ] {
        let got = Read::with_split_gaps(
            bases.clone(),
            &three,
            &three,
            &three,
            insertion_gap,
            deletion_gap,
            Strand::OT,
        );
        assert_eq!(
            got.map(|_| ()),
            Err(Error::ReadLengthMismatch { field, expected: 3, actual }),
            "{field}"
        );
    }
    // `uniform` fills the three indel tracks itself, so only the base
    // qualities can be wrong.
    let got = Read::uniform(bases, &two, q(45), q(45), q(10), Strand::OT);
    assert_eq!(
        got.map(|_| ()),
        Err(Error::ReadLengthMismatch { field: "base_quals", expected: 3, actual: 2 })
    );
}

/// `BaseQuality::UNAVAILABLE` has no Phred value, so no track may carry it,
/// and the error says where it was.
#[test]
fn an_unavailable_quality_is_rejected_with_its_position() {
    let bases = vec![Base::A, Base::C, Base::G];
    let good = [q(30); 3];
    let mut bad = good;
    if let Some(slot) = bad.get_mut(1) {
        *slot = BaseQuality::UNAVAILABLE;
    }
    for (field, base_quals, insertion, deletion, gap) in [
        ("base_quals", &bad, &good, &good, &good),
        ("insertion_quals", &good, &bad, &good, &good),
        ("deletion_quals", &good, &good, &bad, &good),
        ("gap_quals", &good, &good, &good, &bad),
    ] {
        let got = Read::new(bases.clone(), base_quals, insertion, deletion, gap, Strand::OT);
        assert_eq!(got.map(|_| ()), Err(Error::MissingQuality { field, index: 1 }), "{field}");
    }
    let got = Read::uniform(bases, &good, BaseQuality::UNAVAILABLE, q(45), q(10), Strand::OT);
    assert_eq!(got.map(|_| ()), Err(Error::MissingQuality { field: "insertion_quals", index: 0 }));
}

/// A soft-masked reference base is still that base: lowercase is not `N`.
#[test]
fn from_ascii_reads_lowercase_as_the_same_base() {
    let haplotype = Haplotype::from_ascii(b"acgtACGTnN.-RYK");
    assert_eq!(
        haplotype.bases(),
        &[
            Base::A,
            Base::C,
            Base::G,
            Base::T,
            Base::A,
            Base::C,
            Base::G,
            Base::T,
            Base::Unknown,
            Base::Unknown,
            Base::Unknown,
            Base::Unknown,
            Base::Unknown,
            Base::Unknown,
            Base::Unknown,
        ]
    );
    // And so a lowercase `cg` is a CpG.
    assert_eq!(
        Haplotype::from_ascii(b"acgt").site(1).map(|site| site.cpg),
        Haplotype::from_ascii(b"ACGT").site(1).map(|site| site.cpg),
    );
}

/// Any byte string builds a haplotype, and the case of a letter never
/// changes the base.
#[hegel::test]
fn from_ascii_is_case_insensitive(tc: TestCase) {
    let len = tc.draw(gs::integers::<usize>().max_value(63));
    let sequence: Vec<u8> = tc.draw(gs::vecs(gs::integers::<u8>()).min_size(len).max_size(len));
    let lower = Haplotype::from_ascii(&sequence.to_ascii_lowercase());
    let upper = Haplotype::from_ascii(&sequence.to_ascii_uppercase());
    assert_eq!(lower.len(), sequence.len());
    assert_eq!(lower, upper);
}

/// Every observation of a well-formed read carries its own error
/// probability, and the transitions a `Read` precomputes are what the
/// qualities say -- checked here with `powf` as the oracle, since a
/// `Read` never calls it again after construction.
#[hegel::test]
fn a_read_precomputes_what_its_qualities_say(tc: TestCase) {
    let n = tc.draw(gs::integers::<usize>().min_value(1).max_value(39));
    let bases: Vec<u8> =
        tc.draw(gs::vecs(gs::integers::<u8>().max_value(4)).min_size(n).max_size(n));
    let quals: Vec<u8> =
        tc.draw(gs::vecs(gs::integers::<u8>().max_value(93)).min_size(40).max_size(40));
    let bases: Vec<Base> = bases
        .iter()
        .map(|code| *Base::KNOWN.get(usize::from(*code)).unwrap_or(&Base::Unknown))
        .collect();
    let track = |offset: usize| -> Vec<BaseQuality> {
        (0..n).map(|index| q(*quals.get((index + offset) % quals.len()).unwrap_or(&30))).collect()
    };
    let base_quals = track(0);
    let read = Read::new(bases.clone(), &base_quals, &track(1), &track(2), &track(3), Strand::OB)
        .expect("valid by construction");
    assert_eq!(read.len(), n);
    assert_eq!(read.strand(), Strand::OB);
    for (index, (base, qual)) in bases.iter().zip(&base_quals).enumerate() {
        let observation = read.observation(index).expect("in range");
        assert_eq!(observation.base, *base);
        assert_eq!(observation.index.get(), u32::try_from(index).unwrap_or(0));
        let want = 10f64.powf(-f64::from(qual.as_byte()) / 10.0);
        assert_eq!(observation.error_probability.to_bits(), want.to_bits());
    }
    assert!(read.observation(n).is_none());
}

/// A read whose insertions and deletions continue at the same qualities is
/// the read with one shared continuation, so every kernel scores the two
/// alike, bit for bit, at every quality a read accepts.
#[hegel::test]
fn equal_gap_tracks_are_the_shared_track(tc: TestCase) {
    let n = tc.draw(gs::integers::<usize>().min_value(1).max_value(60));
    let h = tc.draw(gs::integers::<usize>().min_value(1).max_value(80));
    let draw_bases = |len: usize| -> Vec<Base> {
        let codes: Vec<u8> =
            tc.draw(gs::vecs(gs::integers::<u8>().max_value(4)).min_size(len).max_size(len));
        codes
            .iter()
            .map(|code| *Base::KNOWN.get(usize::from(*code)).unwrap_or(&Base::Unknown))
            .collect()
    };
    let (bases, haplotype) = (draw_bases(n), Haplotype::new(draw_bases(h)));
    let [base_quals, insertion, deletion, gap] = [0; 4].map(|_| {
        let bytes: Vec<u8> =
            tc.draw(gs::vecs(gs::integers::<u8>().max_value(254)).min_size(n).max_size(n));
        bytes.into_iter().map(q).collect::<Vec<_>>()
    });
    let offset = tc.draw(gs::integers::<i32>().min_value(-20).max_value(60));
    let shared = Read::new(bases.clone(), &base_quals, &insertion, &deletion, &gap, Strand::OT)
        .expect("valid by construction");
    let split =
        Read::with_split_gaps(bases, &base_quals, &insertion, &deletion, &gap, &gap, Strand::OT)
            .expect("valid by construction");
    assert_eq!(shared, split);
    let emission = StandardEmission::default();
    let band = Band::anchored(offset);
    for read in [&shared, &split] {
        assert_eq!(read.insertion_gap_quals(), gap.as_slice());
        assert_eq!(read.deletion_gap_quals(), gap.as_slice());
    }
    let score = |read: &Read| {
        [
            align_full(&haplotype, read, &emission),
            align_banded_f64(&haplotype, read, &emission, band),
            align_banded(&haplotype, read, &emission, band),
            align_strips_simd(&haplotype, read, &emission, band),
        ]
        .map(|score| score.get().to_bits())
    };
    assert_eq!(score(&shared), score(&split));
}

/// An allele applied after the anchor base, with the `CpGs` of the new sequence:
/// inserting `G` after a `C` makes one, deleting the base between `C` and `G`
/// makes one, and a deletion running off the end is no haplotype.
#[test]
fn an_allele_is_applied_after_its_anchor_with_its_own_cpgs() {
    let window = Haplotype::from_ascii(b"ACTGA");
    let inserted = window.with_insertion(1, &[Base::G]).expect("fits");
    assert_eq!(inserted, Haplotype::from_ascii(b"ACGTGA"));
    assert_eq!(inserted.site(1).map(|s| s.cpg), Some(compair::CpgRole::TopC));
    let deleted = window.with_deletion(1, 1).expect("fits");
    assert_eq!(deleted, Haplotype::from_ascii(b"ACGA"));
    assert_eq!(deleted.site(2).map(|s| s.cpg), Some(compair::CpgRole::BottomG));

    assert_eq!(window.with_deletion(1, 3), Some(Haplotype::from_ascii(b"AC")));
    assert_eq!(window.with_deletion(1, 4), None);
    assert_eq!(window.with_insertion(4, &[Base::T]), Some(Haplotype::from_ascii(b"ACTGAT")));
    assert_eq!(window.with_insertion(5, &[Base::T]), None);
    assert_eq!(window.with_deletion(usize::MAX, 1), None);
}
