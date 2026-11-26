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

#[allow(
    clippy::unwrap_used,
    clippy::arithmetic_side_effects,
    clippy::format_push_string,
    clippy::cast_possible_truncation,
    clippy::print_stderr,
    clippy::exit,
    dead_code,
    reason = "test helpers; each includer uses its part"
)]
#[path = "support/copy_all.rs"]
mod copy_all;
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

use copy_all::{
    Outcome, Record, Threads, Watchdog, compressed, index_bytes, many_records, many_records_with,
    n, pools, sequential,
};

use hegel::prelude::*;
use rayon_core::ThreadPoolBuilder;
use seqair::vcf::record_encoder::InfoKey;
use seqair::vcf::{
    FilterStatus, InfoInt, Keep, Locus, OutputFormat, Raw, RecordEdit, Site, Str, VcfError,
    VcfFile, VcfHeader, Writer,
};
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};

const FORMATS: [OutputFormat; 3] = [OutputFormat::Vcf, OutputFormat::VcfGz, OutputFormat::Bcf];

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
/// pool, or on a given pool of one to four threads, with one to eight
/// batches per thread in flight, in batches of any size (mostly small),
/// from a pool thread or not, with or without a closure that filters or
/// edits, compressing inline, on threads of the writer's own or on a given
/// pool, records longer than a BGZF block among them — is byte for byte
/// the `copy_record` loop's copy, index included, in every format, from
/// VCF text and from BCF.
#[hegel::test(test_cases = pinned::cases(40))]
fn copy_all_is_the_copy_record_loop(tc: TestCase) {
    let text = if tc.draw(gs::booleans()) {
        vcf_text::vcf_text(&tc)
    } else {
        let n = tc.draw(gs::integers::<usize>().max_value(600));
        let n_samples = tc.draw(gs::integers::<usize>().max_value(2));
        let big = tc.draw(gs::booleans());
        many_records_with(n, n_samples, tc.draw(gs::integers::<u64>()), big)
    };
    let threads = tc.draw(arb_threads());
    let compression = tc.draw(arb_threads());
    // Mostly small, so a case has many batches; now and then the default.
    let batch = match tc.draw(gs::integers::<u8>().max_value(4)) {
        0 => None,
        _ => Some(tc.draw(gs::integers::<usize>().min_value(1).max_value(4096))),
    };
    let each = tc.draw(gs::sampled_from(vec![Each::All, Each::Pass, Each::Edit]));
    // Some cases run on a thread of a pool, which `Current` then names.
    let inside = tc.draw(gs::optional(gs::sampled_from(pools().to_vec())));
    for file in inputs(&text) {
        let keys = Keys::of(file.header());
        let rule =
            |_: &Locus, site: &Site, edit: &mut RecordEdit<'_>| decide(each, &keys, site, edit);
        for format in FORMATS {
            let expected = sequential(&file, format, &Threads::Inline, rule);
            let copy = || parallel(&file, format, &compression, &threads, batch, rule);
            let got = match &inside {
                Some(pool) => pool.install(copy),
                None => copy(),
            };
            assert_eq!(
                got, expected,
                "{format:?} {threads:?} {compression:?} {batch:?} {each:?} inside={inside:?}"
            );
        }
    }
}

// r[verify bgzf.writer.parallel+3]
// r[verify bgzf.writer.parallel.identical_output]
// r[verify record_encoder.compression_threads+3]
/// The `copy_record` loop compressing on one to eight threads of the
/// writer's own, or with one to eight blocks' worth in flight on a given
/// pool of one to four threads — and from the only thread of a pool —
/// writes the bytes and the index of the loop compressing inline.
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
/// `copy_all` called from the only thread of a pool — copying on that pool,
/// named or current, compressing on it or on threads of the writer's own —
/// from a job on a pool of
/// one thread, and from a thread of another pool finishes, with the loop's
/// bytes.
#[test]
fn copy_all_from_a_pool_thread_does_not_deadlock() {
    let _watchdog = Watchdog::new(std::time::Duration::from_secs(120));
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
        // From a thread of pool A, copying and compressing on pool B.
        let b = Threads::Given(n(3), Arc::clone(&pools()[1]));
        let got = pools()[2].install(|| parallel(&file, format, &b, &b, Some(512), all));
        assert_eq!(got, expected, "{format:?} from pool A on pool B");
        // A job of the global pool, copying on the global pool.
        let (got, ()) =
            rayon_core::join(|| parallel(&file, format, &current, &current, Some(512), all), || ());
        assert_eq!(got, expected, "{format:?} joined");
    }
}

// r[verify vcf_passthrough.copy_all.failure+2]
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
        let mut expected = sequential(&file, format, &Threads::Inline, failing);
        assert!(!expected.bytes.is_empty(), "the records before it are written");
        // r[verify vcf_passthrough.error_position]
        // `copy_all` names the record `each` failed on; the loop above is
        // the caller's own, which names nothing.
        let (chrom, pos) = (fail_at.contig().name(), fail_at.start());
        expected.end = Err(format!("{chrom}:{pos}: {}", expected.end.unwrap_err()));
        for copying in &threads {
            for compressing in [&Threads::Inline, copying] {
                let got = parallel(&file, format, compressing, copying, Some(300), failing);
                assert_eq!(got, expected, "{format:?} {copying:?} {compressing:?}");
            }
        }
    }
}

// r[verify vcf_passthrough.copy_all.failure+2]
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

/// What a closure that panics at the `nth` record leaves: the bytes, and
/// the panic's message.
fn panicked(copy: impl FnOnce(&mut Vec<u8>)) -> (Vec<u8>, String) {
    let mut bytes = Vec::new();
    let caught = catch_unwind(AssertUnwindSafe(|| copy(&mut bytes)));
    let payload = caught.expect_err("the panic reaches the caller");
    let message = payload
        .downcast_ref::<&str>()
        .map(|m| (*m).to_owned())
        .or_else(|| payload.downcast_ref::<String>().cloned())
        .unwrap_or_default();
    (bytes, message)
}

// r[verify vcf_passthrough.copy_all.failure+2]
/// A panic in `each` at one record reaches the caller of `run` without
/// hanging it, the records before it written as the loop that panics there
/// writes them, compressing inline or on threads (whose writer is dropped
/// while the panic unwinds).
#[test]
fn a_panic_in_each_reaches_the_caller_and_leaves_what_the_loop_leaves() {
    let _watchdog = Watchdog::new(std::time::Duration::from_secs(120));
    let file = VcfFile::from_bytes(many_records(900, 1, 3).into_bytes(), None).unwrap();
    let loci: Vec<Locus> =
        file.reader::<Locus>().open().unwrap().records().map(Result::unwrap).collect();
    let at = loci[611].clone();
    let panicking = |locus: &Locus, _: &Site, _: &mut RecordEdit<'_>| {
        assert!(*locus != at, "each gave up");
        Ok(Keep::Yes)
    };
    let compressions =
        [Threads::Inline, Threads::Current(n(2)), Threads::Given(n(3), Arc::clone(&pools()[1]))];
    for (format, compression) in
        FORMATS.into_iter().flat_map(|f| compressions.clone().map(|c| (f, c)))
    {
        let (expected, message) = panicked(|out| {
            let writer = compressed(Writer::new(out, format), &compression);
            let mut writer = writer.write_header(file.header()).unwrap();
            let mut reader = file.reader::<Record>().open().unwrap();
            while let Some(((locus, site), raw)) = reader.next_record().unwrap() {
                let mut edit = writer.copy_record(raw).unwrap();
                if panicking(locus, site, &mut edit).unwrap() == Keep::Yes {
                    edit.emit().unwrap();
                }
            }
        });
        assert_eq!(message, "each gave up");
        for copying in [
            Threads::Inline,
            Threads::Current(n(4)),
            Threads::Given(n(4), Arc::clone(&pools()[0])),
            Threads::Given(n(4), Arc::clone(&pools()[3])),
        ] {
            let (bytes, message) = panicked(|out| {
                let writer = compressed(Writer::new(out, format), &compression);
                let writer = writer.write_header(file.header()).unwrap();
                let copy =
                    writer.copy_all(file.reader::<Record>().open().unwrap()).batch_bytes(100);
                let copy = match &copying {
                    Threads::Inline => copy,
                    Threads::Current(n) => copy.threads(*n),
                    Threads::Given(n, pool) => copy.threads_in(*n, Arc::clone(pool)),
                };
                let result =
                    copy.run(|| (), |(), (locus, site), edit| panicking(locus, site, edit));
                assert!(result.is_ok());
            });
            assert_eq!(message, "each gave up", "{format:?} {copying:?} {compression:?}");
            assert_eq!(bytes, expected, "{format:?} {copying:?} {compression:?}");
        }
    }
}

// r[verify vcf_passthrough.copy_all.failure+2]
/// A panic in `init` reaches the caller of `run` without hanging it, and
/// leaves the header only: every state is made before a batch is written.
#[test]
fn a_panic_in_init_reaches_the_caller() {
    let _watchdog = Watchdog::new(std::time::Duration::from_secs(120));
    let file = VcfFile::from_bytes(many_records(900, 0, 4).into_bytes(), None).unwrap();
    let (header, _) = panicked(|out| {
        let writer = Writer::new(out, OutputFormat::Bcf).write_header(file.header()).unwrap();
        drop(writer);
        panic!("header only");
    });
    for copying in
        [Threads::Inline, Threads::Current(n(4)), Threads::Given(n(3), Arc::clone(&pools()[1]))]
    {
        let inits = AtomicUsize::new(0);
        let (bytes, message) = panicked(|out| {
            let writer = Writer::new(out, OutputFormat::Bcf).write_header(file.header()).unwrap();
            let copy = writer.copy_all(file.reader::<Raw>().open().unwrap()).batch_bytes(100);
            let copy = match &copying {
                Threads::Inline => copy,
                Threads::Current(n) => copy.threads(*n),
                Threads::Given(n, pool) => copy.threads_in(*n, Arc::clone(pool)),
            };
            // The inline copy makes one state; a threaded one a few.
            let last = if matches!(copying, Threads::Inline) { 0 } else { 2 };
            let init = || assert!(inits.fetch_add(1, Ordering::Relaxed) != last, "init gave up");
            let result = copy.run(init, |(), (), _| Ok(Keep::Yes));
            assert!(result.is_ok());
        });
        assert_eq!(message, "init gave up", "{copying:?}");
        assert_eq!(bytes, header, "{copying:?}");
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
