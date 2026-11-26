//! `compression_threads(n)` compresses on threads of the writer's own
//! (`r[bgzf.writer.parallel+3]`). This test blocks every thread of rayon's
//! global pool, so it has a test binary of its own: under plain
//! `cargo test` it would stall the global-pool work of the tests beside it.
#![allow(
    clippy::unwrap_used,
    clippy::print_stderr,
    clippy::exit,
    clippy::format_push_string,
    clippy::arithmetic_side_effects,
    reason = "test code"
)]

use seqair::vcf::{OutputFormat, VcfFile, Writer};
use std::sync::{Arc, Mutex, mpsc};
use std::time::Duration;

/// A sorted VCF of `n` records.
fn records(n: u32) -> VcfFile {
    let mut text = String::from(
        "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=100000000>\n\
         ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    );
    for i in 1..=n {
        text.push_str(&format!("chr1\t{}\t.\tA\tC\t{}\tPASS\tDP={}\n", i * 7, i % 97, i % 501));
    }
    VcfFile::from_bytes(text.into_bytes(), None).unwrap()
}

/// The file copied into BCF with `threads` compression threads, and its index.
fn copied(file: &VcfFile, threads: usize) -> (Vec<u8>, Vec<u8>) {
    let mut bytes = Vec::new();
    let writer = Writer::new(&mut bytes, OutputFormat::Bcf).compression_threads(threads);
    let mut writer = writer.write_header(file.header()).unwrap();
    let mut reader = file.reader::<seqair::vcf::Raw>().open().unwrap();
    while let Some(raw) = reader.next_record().unwrap() {
        writer.copy_record(raw).unwrap().emit().unwrap();
    }
    let mut index = Vec::new();
    writer.finish().unwrap().1.unwrap().write(&mut index).unwrap();
    (bytes, index)
}

// r[verify bgzf.writer.parallel+3]
// r[verify record_encoder.compression_threads+3]
/// A writer outside any pool finishes while every thread of rayon's global
/// pool is blocked until it has (as producers on a bounded channel to the
/// writing thread are), with the bytes and index of inline compression.
#[test]
fn compression_threads_do_not_wait_for_the_global_pool() {
    // Fails instead of hanging: compression queued behind the blocked
    // global pool would never run.
    let (done, watch) = mpsc::channel::<()>();
    std::thread::spawn(move || {
        if watch.recv_timeout(Duration::from_secs(120)) == Err(mpsc::RecvTimeoutError::Timeout) {
            eprintln!("still running after 120 s: deadlocked");
            std::process::exit(101);
        }
    });
    let file = records(60_000);
    let expected = copied(&file, 0);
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
    let got = copied(&file, 2);
    drop(release);
    drop(done);
    assert_eq!(got, expected);
}
