//! A BCF record cut short makes the reader allocate about what the input
//! holds, not what the record claims (`r[vcf_reader.limits.growth]`). Its
//! own test binary: the allocator counts every allocation of the process.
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
use seqair::io::BgzfError;
use seqair::io::BgzfWriter;
use seqair::vcf::{
    Locus, OpenError, OutputFormat, Raw, RecordError, VcfFile, VcfHeaderError, VcfReadError, Writer,
};
use std::alloc::{GlobalAlloc, Layout, System};
use std::cell::Cell;
use std::io::Read as _;

/// The system allocator, noting the largest allocation the current thread
/// asks for while it measures.
struct Largest;

thread_local! {
    static MEASURING: Cell<bool> = const { Cell::new(false) };
    static LARGEST: Cell<usize> = const { Cell::new(0) };
}

fn note(size: usize) {
    if MEASURING.with(Cell::get) {
        LARGEST.with(|largest| largest.set(largest.get().max(size)));
    }
}

// SAFETY: every call is passed on to `System` unchanged.
unsafe impl GlobalAlloc for Largest {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        note(layout.size());
        // SAFETY: the caller's contract is `System`'s.
        unsafe { System.alloc(layout) }
    }
    unsafe fn alloc_zeroed(&self, layout: Layout) -> *mut u8 {
        note(layout.size());
        // SAFETY: the caller's contract is `System`'s.
        unsafe { System.alloc_zeroed(layout) }
    }
    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
        note(new_size);
        // SAFETY: the caller's contract is `System`'s.
        unsafe { System.realloc(ptr, layout, new_size) }
    }
    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        // SAFETY: the caller's contract is `System`'s.
        unsafe { System.dealloc(ptr, layout) }
    }
}

#[global_allocator]
static ALLOCATOR: Largest = Largest;

/// The largest allocation `f` makes on this thread, and its result.
fn largest_allocation<T>(f: impl FnOnce() -> T) -> (usize, T) {
    LARGEST.with(|largest| largest.set(0));
    MEASURING.with(|m| m.set(true));
    let result = f();
    MEASURING.with(|m| m.set(false));
    (LARGEST.with(Cell::get), result)
}

/// A BCF with one sample whose only record claims `l_shared` and
/// `l_indiv` bytes and holds `held` of them.
fn cut_short(l_shared: u32, l_indiv: u32, held: usize) -> Vec<u8> {
    let header = VcfFile::from_bytes(
        b"##fileformat=VCFv4.3\n##contig=<ID=chr1,length=100>\n\
          #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS0\n"
            .to_vec(),
        None,
    )
    .unwrap();
    let writer = Writer::new(Vec::new(), OutputFormat::Bcf).write_header(header.header()).unwrap();
    let (bgzf, _) = writer.finish().unwrap();
    let mut bcf = Vec::new();
    noodles::bgzf::io::Reader::new(bgzf.as_slice()).read_to_end(&mut bcf).unwrap();
    bcf.extend_from_slice(&l_shared.to_le_bytes());
    bcf.extend_from_slice(&l_indiv.to_le_bytes());
    bcf.extend((0..held).map(|i| i as u8));
    let mut out = BgzfWriter::new(Vec::new());
    out.write_all(&bcf).unwrap();
    out.finish().unwrap()
}

/// What reading allocates besides the record's buffer: decompressed
/// blocks and the reader's own state.
const SLACK: usize = 512 << 10;

// r[verify vcf_reader.limits.growth]
// r[verify vcf_reader.limits+2]
/// A record that claims up to the 256 MiB limit and holds less fails as
/// cut short, whether its samples are read or only its shared section,
/// and reading it allocates no more than twice what it holds, nor more
/// than it claims.
#[hegel::test(test_cases = pinned::cases(30))]
fn a_record_cut_short_allocates_what_it_holds(tc: TestCase) {
    let most = if tc.draw(gs::booleans()) { 4 << 20 } else { 200 << 20 };
    let l_shared = tc.draw(gs::integers::<u32>().min_value(24).max_value(most));
    let l_indiv = tc.draw(gs::integers::<u32>().max_value(most.min((256 << 20) - l_shared)));
    let claimed = l_shared as usize + l_indiv as usize;
    let held = tc.draw(gs::integers::<usize>().max_value((claimed - 1).min(4 << 20)));
    let file = VcfFile::from_bytes(cut_short(l_shared, l_indiv, held), None).unwrap();
    let sites_only = tc.draw(gs::booleans());
    let (largest, read) = if sites_only {
        let mut reader = file.reader::<Locus>().open().unwrap();
        largest_allocation(|| reader.read().map(|r| r.is_some()))
    } else {
        let mut reader = file.reader::<Raw>().open().unwrap();
        largest_allocation(|| reader.read().map(|r| r.is_some()))
    };
    let error = read.unwrap_err();
    assert!(
        matches!(&error, VcfReadError::Record { source: RecordError::Truncated, .. }),
        "{error:?}"
    );
    let bound = (2 * held).min(claimed + 8) + SLACK;
    assert!(largest <= bound, "{largest} bytes allocated for {held} held of {claimed}");
}

/// The case from the report: a record claiming 200 MiB, a few bytes of it
/// there.
#[test]
fn a_record_claiming_200_mib_allocates_little() {
    let file = VcfFile::from_bytes(cut_short(200 << 20, 0, 16), None).unwrap();
    let mut reader = file.reader::<Raw>().open().unwrap();
    let (largest, read) = largest_allocation(|| reader.read().map(|r| r.is_some()));
    let error = read.unwrap_err();
    assert!(
        matches!(&error, VcfReadError::Record { source: RecordError::Truncated, .. }),
        "{error:?}"
    );
    assert!(largest < 1 << 20, "{largest} bytes allocated");
}

// r[verify vcf_reader.limits.growth]
/// A record all there but its last byte grows its buffer to no more than
/// its length, as a whole one does: doubling stops at the length claimed.
#[test]
fn a_buffer_grows_to_the_record_and_no_further() {
    let claimed = (3 << 20) + 1;
    let file = VcfFile::from_bytes(cut_short(claimed, 0, claimed as usize - 1), None).unwrap();
    let mut reader = file.reader::<Raw>().open().unwrap();
    let (largest, read) = largest_allocation(|| reader.read().map(|r| r.is_some()));
    assert!(read.is_err());
    assert!(largest <= claimed as usize + 8 + SLACK, "{largest} bytes allocated for {claimed}");
}

/// A BCF whose header text claims `l_text` bytes and holds `held` of them.
fn header_cut_short(l_text: u32, held: usize) -> Vec<u8> {
    let mut bcf = b"BCF\x02\x02".to_vec();
    bcf.extend_from_slice(&l_text.to_le_bytes());
    bcf.extend((0..held).map(|i| b"##x\n"[i % 4]));
    let mut out = BgzfWriter::new(Vec::new());
    out.write_all(&bcf).unwrap();
    out.finish().unwrap()
}

// r[verify vcf_reader.limits.growth]
// r[verify vcf_reader.limits+2]
/// A BCF header that claims up to the 256 MiB limit and holds less fails
/// to open as input cut short, as before, and opening it allocates no more
/// than twice what it holds, nor more than it claims; one past the limit
/// is refused as too large.
#[hegel::test(test_cases = pinned::cases(30))]
fn a_header_cut_short_allocates_what_it_holds(tc: TestCase) {
    let max = 256u32 << 20;
    let most = if tc.draw(gs::booleans()) { 4 << 20 } else { max };
    let l_text = tc.draw(gs::integers::<u32>().min_value(1).max_value(most));
    let held = tc.draw(gs::integers::<usize>().max_value((l_text as usize - 1).min(4 << 20)));
    let bytes = header_cut_short(l_text, held);
    let (largest, opened) = largest_allocation(|| VcfFile::from_bytes(bytes, None).map(drop));
    let error = opened.unwrap_err();
    assert!(
        matches!(
            &error,
            VcfReadError::Open { source: OpenError::Bgzf(BgzfError::UnexpectedEof), .. }
        ),
        "{error:?}"
    );
    let bound = (2 * held).min(l_text as usize) + SLACK;
    assert!(largest <= bound, "{largest} bytes allocated for {held} held of {l_text}");

    let too_large = VcfFile::from_bytes(header_cut_short(max + 1, held), None).unwrap_err();
    assert!(
        matches!(
            &too_large,
            VcfReadError::Open {
                source: OpenError::Header(VcfHeaderError::TextTooLarge { .. }),
                ..
            }
        ),
        "{too_large:?}"
    );
}
