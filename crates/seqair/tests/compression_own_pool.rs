//! `compression_threads(n)` compresses on threads of the writer's own
//! (`r[bgzf.writer.parallel+3]`). This test blocks every thread of rayon's
//! global pool, so it has a test binary of its own: under plain
//! `cargo test` it would stall the global-pool work of the tests beside it.
#![allow(clippy::unwrap_used, reason = "test code")]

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

use copy_all::{Threads, Watchdog, many_records, n, sequential};
use seqair::vcf::{Keep, Locus, OutputFormat, RecordEdit, Site, VcfFile};
use std::sync::{Arc, Mutex, mpsc};
use std::time::Duration;

// r[verify bgzf.writer.parallel+3]
// r[verify record_encoder.compression_threads+3]
/// A writer outside any pool finishes while every thread of rayon's global
/// pool is blocked until it has (as producers on a bounded channel to the
/// writing thread are), with the bytes and index of inline compression.
#[test]
fn compression_threads_do_not_wait_for_the_global_pool() {
    // Fails instead of hanging: compression queued behind the blocked
    // global pool would never run.
    let _watchdog = Watchdog::new(Duration::from_secs(120));
    let file = VcfFile::from_bytes(many_records(20_000, 1, 8).into_bytes(), None).unwrap();
    let all = |_: &Locus, _: &Site, _: &mut RecordEdit<'_>| Ok(Keep::Yes);
    let expected = sequential(&file, OutputFormat::Bcf, &Threads::Inline, all);
    let (release, blocked) = mpsc::channel::<()>();
    let blocked = Arc::new(Mutex::new(blocked));
    let (started, running) = mpsc::channel::<()>();
    let threads = rayon_core::current_num_threads();
    for _ in 0..threads {
        let (blocked, started) = (Arc::clone(&blocked), started.clone());
        rayon_core::spawn(move || {
            started.send(()).unwrap();
            // Every global thread waits here until the write is done.
            let wait = blocked.lock().unwrap();
            assert!(wait.recv().is_err(), "released by dropping the sender");
        });
    }
    for _ in 0..threads {
        running.recv().unwrap();
    }
    let got = sequential(&file, OutputFormat::Bcf, &Threads::Current(n(2)), all);
    drop(release);
    assert_eq!(got, expected);
}
