//! [`Writer::copy_all`]: every record of a reader copied, the copying done
//! in rayon jobs (`r[vcf_passthrough.copy_all]`).
//!
//! The calling thread reads records into batches. A job copies a batch with
//! an encoder of its own ([`Job`]) whose output is a [`Chunk`]:
//! the bytes `emit` would have written and each record's span. The calling
//! thread writes the chunks in record order through [`Out::record`], the
//! call every `emit` writes through, so the BGZF blocks are cut and the
//! index entries made as in the loop over `copy_record`.

use super::{Encoding, Out, Ready, RecordEdit, RecordOut, RecordState, Writer, WriterInner};
use crate::bam::bgzf::{Pool, Workers};
use crate::vcf::header::HeaderId;
use crate::vcf::passthrough::FieldMap;
use crate::vcf::reader::{Fields, Raw, Reader};
use crate::vcf::record_encoder::ContigId;
use crate::vcf::{CoordinateIndex, VcfError};
use rayon_core::ThreadPool;
use seqair_types::SmolStr;
use std::any::Any;
use std::collections::VecDeque;
use std::io::Write;
use std::num::NonZeroUsize;
use std::panic::{AssertUnwindSafe, catch_unwind, resume_unwind};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, mpsc};

/// Uncompressed record bytes per batch: few enough jobs that spawning one
/// costs nothing next to its copying, small enough that a few per thread
/// keep every thread busy without holding much memory.
const BATCH_BYTES: usize = 256 << 10;

/// Batches in flight per thread asked for: one being copied, one copied and
/// waiting for the calling thread, as the reader's `BATCHES_PER_THREAD`.
const BATCHES_PER_THREAD: usize = 2;

/// What [`CopyAll::run`]'s closure decides for a record.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Keep {
    /// Write the copy, with the closure's edits.
    Yes,
    /// Leave the record out.
    No,
}

/// A record type [`Writer::copy_all`] copies: [`Raw`], or `(F, Raw)`, whose
/// components `F` the closure decides by.
pub trait Copied: Fields {
    /// What the closure is handed: `()` for [`Raw`], `F` for `(F, Raw)`.
    type Decided;

    /// The components the closure decides by, and the record to copy.
    fn parts(&self) -> (&Self::Decided, &Raw);
}

impl Copied for Raw {
    type Decided = ();

    fn parts(&self) -> (&(), &Raw) {
        (&(), self)
    }
}

impl<F: Fields> Copied for (F, Raw) {
    type Decided = F;

    fn parts(&self) -> (&F, &Raw) {
        (&self.0, &self.1)
    }
}

// r[impl vcf_passthrough.copy_all]
/// A copy of every record of a reader into a writer, configured by
/// [`Writer::copy_all`] and done by [`run`](Self::run).
#[must_use = "nothing is copied until `run`"]
pub struct CopyAll<W: Write, R: Copied> {
    writer: Writer<W, Ready>,
    reader: Reader<R>,
    workers: Workers,
    batch_bytes: usize,
}

impl<W: Write, R: Copied> std::fmt::Debug for CopyAll<W, R> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("CopyAll")
            .field("reader", &self.reader)
            .field("workers", &self.workers)
            .finish_non_exhaustive()
    }
}

impl<W: Write> Writer<W, Ready> {
    // r[impl vcf_passthrough.copy_all]
    /// Copy every record `reader` yields into this writer and finish it,
    /// as [`copy_record`](Self::copy_record) of each record, a closure's
    /// edits, `emit` and [`finish`](Self::finish) would — on rayon threads
    /// with [`CopyAll::threads`]. The output and its index are byte for
    /// byte that loop's.
    ///
    /// Read [`Raw`] to copy everything, or `(F, Raw)` to decide by the
    /// components `F`:
    ///
    /// ```
    /// use seqair::vcf::{FilterStatus, Keep, OutputFormat, Raw, Site, VcfFile, Writer};
    /// use std::num::NonZeroUsize;
    ///
    /// # fn main() -> Result<(), Box<dyn std::error::Error>> {
    /// # let dir = tempfile::tempdir()?;
    /// # let input = dir.path().join("in.vcf");
    /// # std::fs::write(&input, "##fileformat=VCFv4.3\n##contig=<ID=chr1>\n\
    /// # ##FILTER=<ID=q10,Description=\"low\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
    /// # chr1\t1\t.\tA\tC\t.\tPASS\t.\nchr1\t2\t.\tA\tC\t.\tq10\t.\n")?;
    /// let file = VcfFile::open(&input)?;
    /// let reader = file.reader::<(Site, Raw)>().open()?;
    /// let writer = Writer::new(Vec::new(), OutputFormat::Vcf).write_header(file.header())?;
    /// let four = NonZeroUsize::new(4).expect("4 is not 0");
    /// let (vcf, _) = writer.copy_all(reader).threads(four).run(
    ///     || (),
    ///     |(), site, _edit| {
    ///         let pass = matches!(site.filters().status(), FilterStatus::Pass);
    ///         Ok(if pass { Keep::Yes } else { Keep::No })
    ///     },
    /// )?;
    /// assert_eq!(String::from_utf8(vcf)?.lines().last(), Some("chr1\t1\t.\tA\tC\t.\tPASS\t."));
    /// # Ok(())
    /// # }
    /// ```
    pub fn copy_all<R: Copied>(self, reader: Reader<R>) -> CopyAll<W, R> {
        CopyAll { writer: self, reader, workers: Workers::Inline, batch_bytes: BATCH_BYTES }
    }

    /// A job's encoder: this writer's format and header, writing into a
    /// [`Chunk`].
    fn job(&self) -> Job {
        Job {
            inner: self.inner.like(Chunk::default()),
            record: self.record.detached(),
            header: self.header,
        }
    }

    /// Write the records `job` copied of `records`, in order, as their
    /// `emit`s would have. A garbled chunk names the contig of the record
    /// it lost track of, or with none to name, `batch`'s: where its batch
    /// starts.
    fn append<R: Copied>(
        &mut self,
        job: &mut Job,
        records: &[R],
        batch: &ContigId,
    ) -> Result<(), VcfError> {
        match job.inner.output().replay(&mut self.inner.output().out()) {
            Ok(()) => Ok(()),
            // r[impl vcf_passthrough.error_position]
            Err(Replay::Write(record, e)) => Err(match records.get(record) {
                Some(record) => e.at_record(|| record.parts().1.place()),
                None => e,
            }),
            Err(Replay::Garbled(tid)) => {
                let header = self.record.implicit.output();
                let named = tid.and_then(|tid| {
                    header?.contig_map().name(usize::try_from(tid).ok()?).map(SmolStr::from)
                });
                Err(VcfError::NotTransferred {
                    contig: named.unwrap_or_else(|| batch.name().clone()),
                })
            }
        }
    }
}

/// What a `copy_all` job copies with: a writer's buffers and record state,
/// writing into a [`Chunk`] instead of an output.
pub(crate) struct Job {
    inner: WriterInner<Chunk>,
    record: RecordState,
    header: Option<HeaderId>,
}

impl Job {
    fn encoding(&mut self) -> Encoding<'_, Chunk> {
        Encoding { inner: &mut self.inner, record: &mut self.record, header: self.header }
    }
}

impl<W: Write, R: Copied> CopyAll<W, R> {
    // r[impl vcf_passthrough.copy_all.threads]
    /// Copy with up to a few times `n` batches of records in flight on the
    /// rayon pool the calling thread runs in, else rayon's global pool. `n`
    /// counts up to 255, as a reader's [`threads`](crate::vcf::ReaderBuilder::threads)
    /// does; more is 255. Without this (or [`threads_in`](Self::threads_in)),
    /// the calling thread copies.
    pub fn threads(mut self, n: NonZeroUsize) -> Self {
        self.workers = Workers::count(n.get(), None);
        self
    }

    // r[impl vcf_passthrough.copy_all.threads]
    /// [`threads`](Self::threads) on `pool` (`n` up to 255 too).
    pub fn threads_in(mut self, n: NonZeroUsize, pool: impl Into<Arc<ThreadPool>>) -> Self {
        self.workers = Workers::count(n.get(), Some(pool.into()));
        self
    }

    /// Batches of about `bytes` of records instead of 256 KiB (at least one
    /// record each): for tests that need many batches. Not part of the
    /// public API: it may change or go in any release.
    #[doc(hidden)]
    pub fn batch_bytes(mut self, bytes: usize) -> Self {
        self.batch_bytes = bytes;
        self
    }

    // r[impl vcf_passthrough.copy_all]
    // r[impl vcf_passthrough.copy_all.failure+2]
    /// Copy every record, handing each copy to `each` with the record's
    /// components and a state from `init`: [`Keep::Yes`] writes it, with
    /// the edits `each` made, [`Keep::No`] leaves it out. Then finish the
    /// writer, as [`Writer::finish`].
    ///
    /// `init` runs on the calling thread, once per batch in flight (at most
    /// a few times the threads asked for), all while the first batches are
    /// queued, before any is written; each state is reused for the batches
    /// after: it sees the records of one batch at a time, in order, and
    /// holds scratch, never what one record decides for another (that needs
    /// the loop over `copy_record`).
    ///
    /// # Errors
    /// The first error in record order: reading, what
    /// [`copy_record`](Writer::copy_record) and `emit` fail with, what
    /// `each` returns, writing. An error about a record names it, as
    /// `copy_record`'s do, and so does every error `each` returns
    /// ([`VcfError::record_at`]). The records before it are written and none
    /// after; the writer is dropped unfinished, so the output has no BGZF
    /// EOF marker and no index. A panic in `each` reaches the caller once
    /// the jobs in flight have ended, the records before it written (as far
    /// as writing them succeeds: a failure to is dropped for the panic); one
    /// in `init` leaves the header only.
    pub fn run<S, I, E>(self, init: I, each: E) -> Result<(W, Option<CoordinateIndex>), VcfError>
    where
        S: Send,
        I: Fn() -> S,
        E: Fn(&mut S, &R::Decided, &mut RecordEdit<'_>) -> Result<Keep, VcfError> + Sync,
    {
        let Self { mut writer, mut reader, workers, batch_bytes } = self;
        match workers.pool() {
            None => copy_inline(&mut writer, &mut reader, &init, &each)?,
            Some((pool, n)) => {
                let cancel = AtomicBool::new(false);
                let copy = Threaded {
                    pool: &pool,
                    depth: n.saturating_mul(BATCHES_PER_THREAD),
                    batch_bytes,
                    init: &init,
                    each: &each,
                    cancel: &cancel,
                };
                pool.scope(|scope| copy.run(scope, &mut writer, &mut reader))?;
            }
        }
        writer.finish()
    }
}

/// The loop over `copy_record`, on the calling thread.
fn copy_inline<W, R, S, I, E>(
    writer: &mut Writer<W, Ready>,
    reader: &mut Reader<R>,
    init: &I,
    each: &E,
) -> Result<(), VcfError>
where
    W: Write,
    R: Copied,
    I: Fn() -> S,
    E: Fn(&mut S, &R::Decided, &mut RecordEdit<'_>) -> Result<Keep, VcfError>,
{
    let mut state = None;
    while let Some(record) = reader.next_record()? {
        let (decided, raw) = record.parts();
        let mut edit = writer.copy_record(raw)?;
        let state = state.get_or_insert_with(init);
        // r[impl vcf_passthrough.error_position]
        let keep = each(state, decided, &mut edit).map_err(|e| e.naming(|| raw.place()))?;
        if keep == Keep::Yes {
            edit.emit()?;
        }
    }
    Ok(())
}

/// A job's writer and the state `init` made for it.
struct Worker<S> {
    job: Job,
    state: S,
}

impl<S> Worker<S> {
    /// Copy `records` into the writer's chunk, up to the first error.
    fn copy<R, E>(&mut self, records: &[R], map: &FieldMap, each: &E) -> Result<(), VcfError>
    where
        R: Copied,
        E: Fn(&mut S, &R::Decided, &mut RecordEdit<'_>) -> Result<Keep, VcfError>,
    {
        self.job.inner.output().clear();
        for (i, record) in records.iter().enumerate() {
            let (decided, raw) = record.parts();
            self.job.inner.output().current = i;
            let mut edit = self.job.encoding().copy_record_with(map, raw)?;
            // r[impl vcf_passthrough.error_position]
            let keep =
                each(&mut self.state, decided, &mut edit).map_err(|e| e.naming(|| raw.place()))?;
            if keep == Keep::Yes {
                edit.emit()?;
            }
        }
        Ok(())
    }
}

/// A batch back from its job: the worker, whose chunk holds the copies,
/// the records' buffers for reuse, and where the job stopped: at an error,
/// or at a panic in `each`, raised again on the calling thread once the
/// copies before it are written.
struct Done<R, S> {
    worker: Worker<S>,
    batch: Vec<R>,
    result: Result<(), VcfError>,
    panic: Option<Box<dyn Any + Send>>,
}

/// Cancels the jobs not yet started when the calling thread unwinds (a
/// panic in `init`, or one raised again from a job).
struct CancelOnUnwind<'c>(&'c AtomicBool);

impl Drop for CancelOnUnwind<'_> {
    fn drop(&mut self) {
        if std::thread::panicking() {
            self.0.store(true, Ordering::Relaxed);
        }
    }
}

/// What every job of a threaded copy shares.
struct Threaded<'c, I, E> {
    pool: &'c Pool,
    depth: usize,
    batch_bytes: usize,
    init: &'c I,
    each: &'c E,
    /// Set once the copy has failed: jobs not yet started skip their batch.
    cancel: &'c AtomicBool,
}

impl<'c, I, E> Threaded<'c, I, E> {
    // r[impl vcf_passthrough.copy_all.threads]
    // r[impl vcf_passthrough.copy_all.failure+2]
    /// Read batches and hand them to jobs, and write the copies back in
    /// order, until the reader ends or something fails.
    fn run<'s, W, R, S>(
        &self,
        scope: &rayon_core::Scope<'s>,
        writer: &mut Writer<W, Ready>,
        reader: &mut Reader<R>,
    ) -> Result<(), VcfError>
    where
        'c: 's,
        W: Write,
        R: Copied + 's,
        S: Send + 's,
        I: Fn() -> S,
        E: Fn(&mut S, &R::Decided, &mut RecordEdit<'_>) -> Result<Keep, VcfError> + Sync,
    {
        let _cancel = CancelOnUnwind(self.cancel);
        let mut in_flight = VecDeque::new();
        let (mut spare_batches, mut spare_workers) = (Vec::new(), Vec::new());
        let mut map: Option<FieldMap> = None;
        let mut input = Input::More;
        loop {
            while matches!(input, Input::More) && in_flight.len() < self.depth {
                let mut batch: Vec<R> = spare_batches.pop().unwrap_or_default();
                let n;
                (n, input) = read_batch(reader, &mut batch, self.batch_bytes);
                let Some(first) = batch.get(..n).and_then(<[R]>::first) else { break };
                let contig = first.parts().1.contig().clone();
                let map = match &map {
                    Some(map) => map.share(),
                    None => {
                        let (_, raw) = first.parts();
                        match writer.record.implicit.map_for(raw.header_id(), raw.file()) {
                            Ok(built) => map.insert(built.share()).share(),
                            Err(e) => {
                                input = Input::Failed(e);
                                break;
                            }
                        }
                    }
                };
                let worker = match spare_workers.pop() {
                    Some(worker) => worker,
                    None => Worker { job: writer.job(), state: (self.init)() },
                };
                let (reply, receiver) = mpsc::sync_channel(1);
                let (each, cancel) = (self.each, self.cancel);
                scope.spawn(move |_| {
                    let mut worker = worker;
                    let copied = if cancel.load(Ordering::Relaxed) {
                        Ok(Ok(()))
                    } else {
                        let records = batch.get(..n).unwrap_or_default();
                        catch_unwind(AssertUnwindSafe(|| worker.copy(records, &map, each)))
                    };
                    let (result, panic) = match copied {
                        Ok(result) => (result, None),
                        Err(panic) => (Ok(()), Some(panic)),
                    };
                    // A failed send: the copy has stopped, nobody wants the batch.
                    if reply.send(Done { worker, batch, result, panic }).is_err() {}
                });
                in_flight.push_back((receiver, contig));
            }
            let Some((receiver, contig)) = in_flight.pop_front() else { break };
            // r[impl vcf_passthrough.copy_all.threads]
            let Ok(Done { mut worker, batch, result, panic }) = self.pool.wait(&receiver) else {
                // Every job answers, its panics caught; one that did not
                // panicked outside `catch_unwind`, which the scope raises.
                resume_unwind(Box::new("a copy_all job ended without its records"));
            };
            let appended = writer.append(&mut worker.job, batch.as_slice(), &contig);
            if appended.is_err() || result.is_err() || panic.is_some() {
                self.cancel.store(true, Ordering::Relaxed);
            }
            // A panic reaches the caller even where writing the records
            // before it failed: that error is dropped.
            if let Some(panic) = panic {
                resume_unwind(panic);
            }
            appended?;
            result?;
            spare_batches.push(batch);
            spare_workers.push(worker);
        }
        match input {
            Input::Failed(e) => Err(e),
            Input::More | Input::End => Ok(()),
        }
    }
}

/// Where the reader stands after a batch.
enum Input {
    More,
    End,
    /// Reading failed, or the first record cannot be copied through any map.
    Failed(VcfError),
}

/// Read records into `batch` (reusing its records' buffers) until they
/// hold `budget` bytes, at least one record: how many it read, and whether
/// more follow.
fn read_batch<R: Copied>(
    reader: &mut Reader<R>,
    batch: &mut Vec<R>,
    budget: usize,
) -> (usize, Input) {
    let (mut n, mut bytes) = (0usize, 0usize);
    while n == 0 || bytes < budget {
        let read = match batch.get_mut(n) {
            Some(record) => reader.read_into(record),
            None => reader.read().map(|record| record.map(|r| batch.push(r)).is_some()),
        };
        match read {
            Ok(true) => {}
            Ok(false) => return (n, Input::End),
            Err(e) => return (n, Input::Failed(e.into())),
        }
        let len = batch.get(n).map_or(0, |record| record.parts().1.raw_bytes().len());
        bytes = bytes.saturating_add(len);
        n = n.saturating_add(1);
    }
    (n, Input::More)
}

/// A record a job copied: its index in the batch, its length in the chunk
/// and its span.
#[derive(Debug, Clone, Copy)]
struct Placed {
    record: usize,
    len: usize,
    tid: u32,
    beg: u64,
    end: u64,
}

/// The records a `copy_all` job wrote, as [`Out::record`] was handed them.
#[derive(Debug, Default)]
pub(crate) struct Chunk {
    bytes: Vec<u8>,
    records: Vec<Placed>,
    /// The index in the batch of the record being copied.
    current: usize,
}

impl RecordOut for Chunk {
    fn out(&mut self) -> Out<'_> {
        Out::Chunk(self)
    }
}

impl Chunk {
    pub(crate) fn push(&mut self, parts: &[&[u8]], tid: u32, beg: u64, end: u64) {
        let start = self.bytes.len();
        for part in parts {
            self.bytes.extend_from_slice(part);
        }
        let len = self.bytes.len().saturating_sub(start);
        self.records.push(Placed { record: self.current, len, tid, beg, end });
    }

    fn clear(&mut self) {
        self.bytes.clear();
        self.records.clear();
    }

    /// Write every record to `out`, in order. `push` placed every byte the
    /// chunk holds in a record, so a record past the end, or bytes left
    /// over, are a bug in seqair; a record cut short is not written.
    fn replay(&self, out: &mut Out<'_>) -> Result<(), Replay> {
        let mut rest = self.bytes.as_slice();
        for &Placed { record, len, tid, beg, end } in &self.records {
            let (bytes, after) = rest.split_at_checked(len).ok_or(Replay::Garbled(Some(tid)))?;
            out.record(&[bytes], tid, beg, end).map_err(|e| Replay::Write(record, e))?;
            rest = after;
        }
        if rest.is_empty() {
            Ok(())
        } else {
            Err(Replay::Garbled(self.records.last().map(|last| last.tid)))
        }
    }
}

/// Why a chunk was not written whole.
#[derive(Debug)]
enum Replay {
    /// Writing the record of this index in the batch failed.
    Write(usize, VcfError),
    /// A bug in seqair: the chunk's bytes and records disagree, after the
    /// record of this contig tid, if any.
    Garbled(Option<u32>),
}

#[cfg(test)]
#[allow(clippy::unwrap_used, reason = "tests")]
mod tests {
    use super::{Chunk, Placed, Replay};
    use crate::vcf::encoder::Out;

    fn replayed(bytes: &[u8], lens: &[usize]) -> (Result<(), Replay>, Vec<u8>) {
        let records =
            lens.iter().map(|&len| Placed { record: 0, len, tid: 7, beg: 0, end: 1 }).collect();
        let chunk = Chunk { bytes: bytes.to_vec(), records, current: 0 };
        let mut out = Vec::new();
        let result = chunk.replay(&mut Out::Plain(&mut out));
        (result, out)
    }

    // r[verify vcf_passthrough.copy_all.threads]
    /// A chunk replays its records whole; a record past its end, bytes left
    /// over, or bytes with no record are a garbled chunk, named by the
    /// record it lost track of, and a record cut short is not written.
    #[test]
    fn a_garbled_chunk_is_refused() {
        let (result, out) = replayed(b"abcdef", &[2, 4]);
        assert!(result.is_ok());
        assert_eq!(out, b"abcdef");

        let (result, out) = replayed(b"abcdef", &[2, 5]);
        assert!(matches!(result, Err(Replay::Garbled(Some(7)))), "{result:?}");
        assert_eq!(out, b"ab", "the record cut short is not written");

        let (result, out) = replayed(b"abcdef", &[2, 3]);
        assert!(matches!(result, Err(Replay::Garbled(Some(7)))), "{result:?}");
        assert_eq!(out, b"abcde");

        let (result, out) = replayed(b"abc", &[]);
        assert!(matches!(result, Err(Replay::Garbled(None))), "{result:?}");
        assert!(out.is_empty());
    }
}
