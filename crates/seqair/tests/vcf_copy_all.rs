//! `Writer::copy_all` (`docs/spec/5-vcf-passthrough.md`, "Copying a whole
//! file"): every record of a reader copied on rayon jobs. The oracle is the
//! loop over `copy_record` the spec names, run with the same closure.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    clippy::format_push_string,
    clippy::format_collect,
    clippy::cast_possible_truncation,
    reason = "test code building VCF text"
)]

#[path = "../src/pinned.rs"]
mod pinned;
#[allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    clippy::format_push_string,
    clippy::format_collect,
    dead_code,
    reason = "test code building VCF text; each includer uses its part"
)]
#[path = "support/vcf_text.rs"]
mod vcf_text;

use hegel::prelude::*;
use rayon_core::{ThreadPool, ThreadPoolBuilder};
use seqair::vcf::record_encoder::InfoKey;
use seqair::vcf::{
    FilterStatus, InfoInt, Keep, Locus, OutputFormat, Raw, RecordEdit, Site, Str, VcfError,
    VcfFile, VcfHeader, Writer,
};
use std::num::NonZeroUsize;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, OnceLock};

const FORMATS: [OutputFormat; 3] = [OutputFormat::Vcf, OutputFormat::VcfGz, OutputFormat::Bcf];

/// Pools of one to four threads, shared by every case.
fn pools() -> &'static [Arc<ThreadPool>] {
    static POOLS: OnceLock<Vec<Arc<ThreadPool>>> = OnceLock::new();
    POOLS.get_or_init(|| {
        (1..=4)
            .map(|n| Arc::new(ThreadPoolBuilder::new().num_threads(n).build().unwrap()))
            .collect()
    })
}

fn n(n: usize) -> NonZeroUsize {
    NonZeroUsize::new(n).unwrap()
}

/// Where a copy runs its jobs, or its BGZF compression.
#[derive(Debug, Clone)]
enum Threads {
    /// The calling thread.
    Inline,
    /// `threads(n)`: the calling thread's pool, else the global one.
    Current(NonZeroUsize),
    /// `threads_in(n, pool)`.
    Given(NonZeroUsize, Arc<ThreadPool>),
}

#[hegel::composite]
fn arb_threads(tc: &TestCase) -> Threads {
    let count = n(tc.draw(gs::integers::<usize>().min_value(1).max_value(8)));
    match tc.draw(gs::integers::<u8>().max_value(2)) {
        0 => Threads::Inline,
        1 => Threads::Current(count),
        _ => Threads::Given(count, tc.draw(gs::sampled_from(pools().to_vec()))),
    }
}

/// What the closure does with each record.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Each {
    /// Copy it.
    All,
    /// Copy only the records that pass.
    Pass,
    /// Copy every record with INFO DP set to 7 and INFO S1 removed.
    Edit,
}

/// The keys `Each::Edit` edits with.
struct Keys {
    dp: InfoInt,
    s1: InfoKey<Str>,
}

impl Keys {
    fn of(header: &VcfHeader) -> Self {
        Self { dp: header.info_key("DP").unwrap(), s1: header.info_key("S1").unwrap() }
    }
}

fn decide(
    each: Each,
    keys: &Keys,
    site: &Site,
    edit: &mut RecordEdit<'_>,
) -> Result<Keep, VcfError> {
    match each {
        Each::All => Ok(Keep::Yes),
        Each::Pass => Ok(match site.filters().status() {
            FilterStatus::Pass => Keep::Yes,
            _ => Keep::No,
        }),
        Each::Edit => {
            keys.dp.encode(edit, 7)?;
            edit.remove_info(&keys.s1)?;
            Ok(Keep::Yes)
        }
    }
}

/// What a copy left: the bytes written (all of them, or what a failed
/// copy's dropped writer left), and the index or the error.
#[derive(Debug, PartialEq, Eq)]
struct Outcome {
    bytes: Vec<u8>,
    end: Result<Vec<u8>, String>,
}

type Record = ((Locus, Site), Raw);

/// The loop over `copy_record` the spec holds `copy_all` to.
fn sequential<E>(file: &VcfFile, format: OutputFormat, compression: &Threads, each: E) -> Outcome
where
    E: Fn(&Locus, &Site, &mut RecordEdit<'_>) -> Result<Keep, VcfError>,
{
    let mut bytes = Vec::new();
    let end = (|| {
        let writer = compressed(Writer::new(&mut bytes, format), compression);
        let mut writer = writer.write_header(file.header())?;
        let mut reader = file.reader::<Record>().open()?;
        while let Some(((locus, site), raw)) = reader.next_record()? {
            let mut edit = writer.copy_record(raw)?;
            if each(locus, site, &mut edit)? == Keep::Yes {
                edit.emit()?;
            }
        }
        index_bytes(writer.finish()?.1)
    })();
    Outcome { bytes, end: end.map_err(|e: VcfError| e.to_string()) }
}

/// The same copy with `copy_all`.
fn parallel<E>(
    file: &VcfFile,
    format: OutputFormat,
    compression: &Threads,
    threads: &Threads,
    batch: Option<usize>,
    each: E,
) -> Outcome
where
    E: Fn(&Locus, &Site, &mut RecordEdit<'_>) -> Result<Keep, VcfError> + Sync,
{
    let mut bytes = Vec::new();
    let end = (|| {
        let writer = compressed(Writer::new(&mut bytes, format), compression);
        let writer = writer.write_header(file.header())?;
        let copy = writer.copy_all(file.reader::<Record>().open()?);
        let copy = match threads {
            Threads::Inline => copy,
            Threads::Current(n) => copy.threads(*n),
            Threads::Given(n, pool) => copy.threads_in(*n, Arc::clone(pool)),
        };
        let copy = match batch {
            Some(bytes) => copy.batch_bytes(bytes),
            None => copy,
        };
        let calls = AtomicUsize::new(0);
        let (_, index) = copy.run(
            || calls.fetch_add(1, Ordering::Relaxed),
            |_, (locus, site), edit| each(locus, site, edit),
        )?;
        index_bytes(index)
    })();
    Outcome { bytes, end: end.map_err(|e: VcfError| e.to_string()) }
}

fn compressed<W: std::io::Write>(writer: Writer<W>, threads: &Threads) -> Writer<W> {
    match threads {
        Threads::Inline => writer,
        Threads::Current(n) => writer.compression_threads(n.get()),
        Threads::Given(n, pool) => writer.compression_threads_in(n.get(), Arc::clone(pool)),
    }
}

fn index_bytes(index: Option<seqair::vcf::CoordinateIndex>) -> Result<Vec<u8>, VcfError> {
    let mut bytes = Vec::new();
    if let Some(index) = index {
        index.write(&mut bytes)?;
    }
    Ok(bytes)
}

/// `n` simple records on two contigs, sorted, some failing q10, from `seed`:
/// many of them, where `vcf_text` makes few with every kind of field.
fn many_records(n: usize, n_samples: usize, mut seed: u64) -> String {
    let mut next = move |m: u64| {
        seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
        (seed >> 33) % m
    };
    let mut text = String::from(
        "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=10000000>\n\
         ##contig=<ID=chr2,length=10000000>\n##FILTER=<ID=q10,Description=\"low\">\n\
         ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
         ##INFO=<ID=S1,Number=1,Type=String,Description=\"s\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    );
    if n_samples > 0 {
        text.push_str("\tFORMAT");
        for s in 0..n_samples {
            text.push_str(&format!("\ts{s}"));
        }
    }
    text.push('\n');
    let mut pos = 0;
    for i in 0..n {
        let contig = if i < n / 2 { "chr1" } else { "chr2" };
        if i == n / 2 {
            pos = 0;
        }
        pos += 1 + next(400);
        let filter = if next(3) == 0 { "q10" } else { "PASS" };
        let s1 = "abcdefgh".get(..1 + next(8) as usize).unwrap();
        text.push_str(&format!(
            "{contig}\t{pos}\t.\tA\tC\t{}\t{filter}\tDP={};S1={s1}",
            next(99),
            next(500)
        ));
        if n_samples > 0 {
            text.push_str("\tGT:DP");
            for _ in 0..n_samples {
                text.push_str(&format!("\t{}/{}:{}", next(2), next(2), next(60)));
            }
        }
        text.push('\n');
    }
    text
}

/// `text` as VCF text and as seqair's BCF of it.
fn inputs(text: &str) -> Vec<VcfFile> {
    let file = VcfFile::from_bytes(text.as_bytes().to_vec(), None).unwrap();
    let bcf = sequential(&file, OutputFormat::Bcf, &Threads::Inline, |_, _, _| Ok(Keep::Yes));
    assert!(bcf.end.is_ok(), "{:?}", bcf.end);
    vec![file, VcfFile::from_bytes(bcf.bytes, None).unwrap()]
}

// r[verify vcf_passthrough.copy_all]
// r[verify vcf_passthrough.copy_all.threads]
// r[verify bgzf.writer.parallel+3]
/// Every record copied by `copy_all` — inline, on the current or the global
/// pool, or on a given pool of one to four threads, in batches of any size,
/// with or without a closure that filters or edits, compressing inline or on
/// a pool — is byte for byte the `copy_record` loop's copy, index included,
/// in every format, from VCF text and from BCF.
#[hegel::test(test_cases = pinned::cases(40))]
fn copy_all_is_the_copy_record_loop(tc: TestCase) {
    let text = if tc.draw(gs::booleans()) {
        vcf_text::vcf_text(&tc)
    } else {
        let n = tc.draw(gs::integers::<usize>().max_value(600));
        let n_samples = tc.draw(gs::integers::<usize>().max_value(2));
        many_records(n, n_samples, tc.draw(gs::integers::<u64>()))
    };
    let threads = tc.draw(arb_threads());
    let compression = tc.draw(arb_threads());
    let batch = tc.draw(gs::optional(gs::integers::<usize>().min_value(1).max_value(4096)));
    let each = tc.draw(gs::sampled_from(vec![Each::All, Each::Pass, Each::Edit]));
    for file in inputs(&text) {
        let keys = Keys::of(file.header());
        let rule =
            |_: &Locus, site: &Site, edit: &mut RecordEdit<'_>| decide(each, &keys, site, edit);
        for format in FORMATS {
            let expected = sequential(&file, format, &Threads::Inline, rule);
            let got = parallel(&file, format, &compression, &threads, batch, rule);
            assert_eq!(got, expected, "{format:?} {threads:?} {compression:?} {batch:?} {each:?}");
        }
    }
}

// r[verify bgzf.writer.parallel+3]
// r[verify bgzf.writer.parallel.identical_output]
// r[verify record_encoder.compression_threads+3]
/// The `copy_record` loop compressing on the current pool, the global pool
/// or a given one of one to four threads, with any number of blocks in
/// flight — and from the only thread of a pool — writes the bytes and the
/// index of the loop compressing inline.
#[hegel::test(test_cases = pinned::cases(30))]
fn compressed_output_is_the_same_on_every_pool(tc: TestCase) {
    let records = tc.draw(gs::integers::<usize>().max_value(3000));
    let text = many_records(records, 1, tc.draw(gs::integers::<u64>()));
    let file = VcfFile::from_bytes(text.into_bytes(), None).unwrap();
    let compression = tc.draw(arb_threads());
    let inside = tc.draw(gs::booleans());
    let all = |_: &Locus, _: &Site, _: &mut RecordEdit<'_>| Ok(Keep::Yes);
    for format in [OutputFormat::VcfGz, OutputFormat::Bcf] {
        let expected = sequential(&file, format, &Threads::Inline, all);
        let got = if inside {
            pools()[0].install(|| sequential(&file, format, &compression, all))
        } else {
            sequential(&file, format, &compression, all)
        };
        assert_eq!(got, expected, "{format:?} {compression:?} inside={inside}");
    }
}

// r[verify vcf_passthrough.copy_all.threads]
// r[verify bgzf.writer.parallel+3]
/// `copy_all` called from the only thread of a pool — copying and
/// compressing on that pool, named or current — and from a job on a pool
/// of one thread finishes, with the loop's bytes.
#[test]
fn copy_all_from_a_pool_thread_does_not_deadlock() {
    let file = VcfFile::from_bytes(many_records(2000, 1, 7).into_bytes(), None).unwrap();
    let one = Arc::clone(&pools()[0]);
    let all = |_: &Locus, _: &Site, _: &mut RecordEdit<'_>| Ok(Keep::Yes);
    let current = Threads::Current(n(4));
    let given = Threads::Given(n(4), Arc::clone(&one));
    for format in FORMATS {
        let expected = sequential(&file, format, &Threads::Inline, all);
        for (copying, compressing) in [(&current, &current), (&given, &given), (&given, &current)] {
            let got = one.install(|| parallel(&file, format, compressing, copying, Some(512), all));
            assert_eq!(got, expected, "{format:?} {copying:?} {compressing:?} installed");
            let (tx, rx) = std::sync::mpsc::channel();
            let (file, copying, compressing) = (file.clone(), copying.clone(), compressing.clone());
            one.spawn(move || {
                let outcome = parallel(&file, format, &compressing, &copying, Some(512), all);
                tx.send(outcome).unwrap();
            });
            assert_eq!(rx.recv().unwrap(), expected, "{format:?} spawned");
        }
        // A job of the global pool, copying on the global pool.
        let (got, ()) =
            rayon_core::join(|| parallel(&file, format, &current, &current, Some(512), all), || ());
        assert_eq!(got, expected, "{format:?} joined");
    }
}

// r[verify vcf_passthrough.copy_all.failure]
/// An error `each` returns for one record ends the copy with that error,
/// the records before it written as the loop that stops there writes them
/// (what the dropped writer leaves, the same bytes), whatever the threads.
#[test]
fn an_error_ends_the_copy_where_the_loop_ends() {
    let file = VcfFile::from_bytes(many_records(800, 1, 11).into_bytes(), None).unwrap();
    let fail_at = {
        let mut reader = file.reader::<Locus>().open().unwrap();
        let mut loci = Vec::new();
        while let Some(locus) = reader.read().unwrap() {
            loci.push(locus);
        }
        loci.swap_remove(517)
    };
    let failing = |locus: &Locus, _: &Site, _: &mut RecordEdit<'_>| {
        if *locus == fail_at {
            return Err(VcfError::Io(std::io::ErrorKind::InvalidData.into()));
        }
        Ok(Keep::Yes)
    };
    let threads = [
        Threads::Inline,
        Threads::Current(n(4)),
        Threads::Given(n(3), Arc::clone(&pools()[2])),
        Threads::Given(n(8), Arc::clone(&pools()[0])),
    ];
    for format in FORMATS {
        let expected = sequential(&file, format, &Threads::Inline, failing);
        assert!(expected.end.is_err());
        assert!(!expected.bytes.is_empty(), "the records before it are written");
        for copying in &threads {
            for compressing in [&Threads::Inline, copying] {
                let got = parallel(&file, format, compressing, copying, Some(300), failing);
                assert_eq!(got, expected, "{format:?} {copying:?} {compressing:?}");
            }
        }
    }
}

// r[verify vcf_passthrough.copy_all.failure]
/// A read error part-way through the input ends the copy as it ends the
/// loop: the records read before it written, and its error returned.
#[test]
fn a_read_error_ends_the_copy_where_the_loop_ends() {
    let file = VcfFile::from_bytes(many_records(3000, 1, 5).into_bytes(), None).unwrap();
    let bcf = sequential(&file, OutputFormat::Bcf, &Threads::Inline, |_, _, _| Ok(Keep::Yes));
    // Cut short in its second half: the header and the first blocks read.
    let cut = bcf.bytes[..bcf.bytes.len() * 3 / 4].to_vec();
    let cut = VcfFile::from_bytes(cut, None).unwrap();
    let all = |_: &Locus, _: &Site, _: &mut RecordEdit<'_>| Ok(Keep::Yes);
    for format in FORMATS {
        let expected = sequential(&cut, format, &Threads::Inline, all);
        assert!(expected.end.is_err(), "{expected:?}");
        for copying in [Threads::Current(n(4)), Threads::Given(n(2), Arc::clone(&pools()[1]))] {
            let got = parallel(&cut, format, &Threads::Inline, &copying, Some(700), all);
            assert_eq!(got, expected, "{format:?} {copying:?}");
        }
    }
}

// r[verify vcf_passthrough.copy_all.failure]
/// A panic in `each` reaches the caller of `run`, and does not hang it.
#[test]
fn a_panic_in_each_reaches_the_caller() {
    let file = VcfFile::from_bytes(many_records(500, 0, 3).into_bytes(), None).unwrap();
    let calls = AtomicUsize::new(0);
    let panicking = |_: &Locus, _: &Site, _: &mut RecordEdit<'_>| {
        assert!(calls.fetch_add(1, Ordering::Relaxed) != 321, "each gave up");
        Ok(Keep::Yes)
    };
    for copying in [
        Threads::Inline,
        Threads::Current(n(4)),
        Threads::Given(n(4), Arc::clone(&pools()[0])),
        Threads::Given(n(4), Arc::clone(&pools()[3])),
    ] {
        calls.store(0, Ordering::Relaxed);
        let caught = catch_unwind(AssertUnwindSafe(|| {
            parallel(&file, OutputFormat::Bcf, &copying, &copying, Some(100), panicking)
        }));
        let payload = caught.expect_err("the panic reaches the caller");
        let message = payload
            .downcast_ref::<&str>()
            .copied()
            .or_else(|| payload.downcast_ref::<String>().map(String::as_str));
        assert_eq!(message, Some("each gave up"), "{copying:?}");
    }
}

/// Counts WARN events, from every thread it is the default of.
struct WarnCounter(Arc<AtomicUsize>);

impl tracing::Subscriber for WarnCounter {
    fn enabled(&self, _: &tracing::Metadata<'_>) -> bool {
        true
    }
    fn new_span(&self, _: &tracing::span::Attributes<'_>) -> tracing::span::Id {
        tracing::span::Id::from_u64(1)
    }
    fn record(&self, _: &tracing::span::Id, _: &tracing::span::Record<'_>) {}
    fn record_follows_from(&self, _: &tracing::span::Id, _: &tracing::span::Id) {}
    fn event(&self, event: &tracing::Event<'_>) {
        if *event.metadata().level() == tracing::Level::WARN {
            self.0.fetch_add(1, Ordering::Relaxed);
        }
    }
    fn enter(&self, _: &tracing::span::Id) {}
    fn exit(&self, _: &tracing::span::Id) {}
}

// r[verify vcf_passthrough.copy_all.threads]
/// A key held twice in every record is warned of once per file by the
/// loop, and once by `copy_all` on four threads.
#[test]
fn a_warning_of_the_file_is_logged_once() {
    let text = many_records(400, 0, 9).replace(";S1=", ";DP=1;S1=");
    let warnings = Arc::new(AtomicUsize::new(0));
    let counted = Arc::clone(&warnings);
    let pool = ThreadPoolBuilder::new()
        .num_threads(4)
        .spawn_handler(move |thread| {
            let counter = WarnCounter(Arc::clone(&counted));
            std::thread::Builder::new()
                .spawn(move || tracing::subscriber::with_default(counter, || thread.run()))?;
            Ok(())
        })
        .build()
        .unwrap();
    let threads = Threads::Given(n(4), Arc::new(pool));
    let all = |_: &Locus, _: &Site, _: &mut RecordEdit<'_>| Ok(Keep::Yes);
    let count = |copy: &dyn Fn(&VcfFile) -> Outcome| {
        warnings.store(0, Ordering::Relaxed);
        let file = VcfFile::from_bytes(text.as_bytes().to_vec(), None).unwrap();
        let outcome =
            tracing::subscriber::with_default(WarnCounter(Arc::clone(&warnings)), || copy(&file));
        assert!(outcome.end.is_ok(), "{:?}", outcome.end);
        warnings.load(Ordering::Relaxed)
    };
    let loop_warnings = count(&|file| sequential(file, OutputFormat::Bcf, &Threads::Inline, all));
    let copy_all_warnings =
        count(&|file| parallel(file, OutputFormat::Bcf, &threads, &threads, Some(64), all));
    assert_eq!(loop_warnings, 1);
    assert_eq!(copy_all_warnings, 1);
}
