// Helpers shared by the `copy_all` and compression tests: the loop over
// `copy_record` they hold copies to, the records they copy, the pools and
// thread settings they draw, and a watchdog. Included with `#[path]`, so
// it carries no inner attributes.

use rayon_core::{ThreadPool, ThreadPoolBuilder};
use seqair::vcf::{Keep, Locus, OutputFormat, Raw, RecordEdit, Site, VcfError, VcfFile, Writer};
use std::num::NonZeroUsize;
use std::sync::{Arc, OnceLock};

/// Pools of one to four threads, shared by every case.
pub fn pools() -> &'static [Arc<ThreadPool>] {
    static POOLS: OnceLock<Vec<Arc<ThreadPool>>> = OnceLock::new();
    POOLS.get_or_init(|| {
        (1..=4)
            .map(|n| Arc::new(ThreadPoolBuilder::new().num_threads(n).build().unwrap()))
            .collect()
    })
}

/// Fails the test process if it is still alive after `limit`: a deadlock
/// would otherwise hang the run instead of failing it. nextest runs each
/// test in a process of its own; under plain `cargo test` the tests share
/// one, so a watchdog that fires ends them all and their results are lost.
pub struct Watchdog(Option<std::sync::mpsc::Sender<()>>);

impl Watchdog {
    #[allow(clippy::print_stderr, clippy::exit, reason = "the watchdog's whole job")]
    pub fn new(limit: std::time::Duration) -> Self {
        let (done, wait) = std::sync::mpsc::channel::<()>();
        std::thread::spawn(move || {
            if wait.recv_timeout(limit) == Err(std::sync::mpsc::RecvTimeoutError::Timeout) {
                eprintln!("still running after {limit:?}: deadlocked");
                std::process::exit(101);
            }
        });
        Self(Some(done))
    }
}

impl Drop for Watchdog {
    fn drop(&mut self) {
        // Dropping the sender ends the watch.
        drop(self.0.take());
    }
}

pub fn n(n: usize) -> NonZeroUsize {
    NonZeroUsize::new(n).unwrap()
}

/// Where a copy runs its jobs, or its BGZF compression.
#[derive(Debug, Clone)]
pub enum Threads {
    /// The calling thread.
    Inline,
    /// For `copy_all`, `threads(n)`: the calling thread's pool, else the
    /// global one. For compression, `compression_threads(n)`: `n` threads
    /// of the writer's own.
    Current(NonZeroUsize),
    /// `threads_in(n, pool)`, `compression_threads_in(n, pool)`.
    Given(NonZeroUsize, Arc<ThreadPool>),
}

/// What a copy left: the bytes written (all of them, or what a failed
/// copy's dropped writer left), and the index or the error.
#[derive(Debug, PartialEq, Eq)]
pub struct Outcome {
    pub bytes: Vec<u8>,
    pub end: Result<Vec<u8>, String>,
}

pub type Record = ((Locus, Site), Raw);

/// The loop over `copy_record` the spec holds `copy_all` to.
pub fn sequential<E>(
    file: &VcfFile,
    format: OutputFormat,
    compression: &Threads,
    each: E,
) -> Outcome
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

pub fn compressed<W: std::io::Write>(writer: Writer<W>, threads: &Threads) -> Writer<W> {
    match threads {
        Threads::Inline => writer,
        Threads::Current(n) => writer.compression_threads(n.get()),
        Threads::Given(n, pool) => writer.compression_threads_in(n.get(), Arc::clone(pool)),
    }
}

pub fn index_bytes(index: Option<seqair::vcf::CoordinateIndex>) -> Result<Vec<u8>, VcfError> {
    let mut bytes = Vec::new();
    if let Some(index) = index {
        index.write(&mut bytes)?;
    }
    Ok(bytes)
}

/// `n` simple records on two contigs, sorted, some failing q10, from `seed`:
/// many of them, where `vcf_text` makes few with every kind of field.
pub fn many_records(n: usize, n_samples: usize, seed: u64) -> String {
    many_records_with(n, n_samples, seed, false)
}

/// [`many_records`], with one record in about forty longer than a 64 KiB
/// BGZF block where `big`.
pub fn many_records_with(n: usize, n_samples: usize, mut seed: u64, big: bool) -> String {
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
        let s1 = if big && next(40) == 0 {
            "x".repeat(70_000 + next(5_000) as usize)
        } else {
            "abcdefgh".get(..1 + next(8) as usize).unwrap().to_owned()
        };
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
