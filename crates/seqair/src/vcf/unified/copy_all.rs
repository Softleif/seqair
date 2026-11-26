//! [`Writer::copy_all`]: every record of a reader copied, the copying done
//! in rayon jobs (`r[vcf_passthrough.copy_all]`).
//!
//! The calling thread reads records into batches. A job copies a batch with
//! a writer of its own ([`Writer::detached`]) whose output is a [`Chunk`]:
//! the bytes `emit` would have written and each record's span. The calling
//! thread writes the chunks in record order through [`Out::record`], the
//! call every `emit` writes through, so the BGZF blocks are cut and the
//! index entries made as in the loop over `copy_record`.

use super::{Out, Ready, RecordEdit, Writer};
use crate::bam::bgzf::{Pool, Workers};
use crate::vcf::passthrough::FieldMap;
use crate::vcf::reader::{Fields, Raw, Reader};
use crate::vcf::{CoordinateIndex, VcfError};
use rayon_core::ThreadPool;
use std::collections::VecDeque;
use std::io::{Sink, Write};
use std::num::NonZeroUsize;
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

    /// A writer of this one's format and header that writes into a [`Chunk`].
    fn detached(&self) -> Writer<Sink, Ready> {
        let output = super::Output::Chunk { chunk: Chunk::default(), inner: std::io::sink() };
        let inner = match &self.inner {
            super::WriterInner::Vcf { n_samples, .. } => {
                super::WriterInner::vcf(output, *n_samples)
            }
            super::WriterInner::Bcf { n_samples, .. } => {
                super::WriterInner::bcf(output, *n_samples)
            }
        };
        Writer {
            inner,
            contig_names: Vec::new(),
            header: self.header,
            compression: super::Compression::default(),
            index_kind: self.index_kind,
            record: self.record.detached(),
            _state: std::marker::PhantomData,
        }
    }

    /// Write the records `job` copied, in order, as their `emit`s would have.
    fn append(&mut self, job: &mut Writer<Sink, Ready>) -> Result<(), VcfError> {
        match job.inner.output() {
            super::Output::Chunk { chunk, .. } => chunk.replay(&mut self.inner.output().out()),
            _ => Ok(()),
        }
    }
}

impl Writer<Sink, Ready> {
    fn clear_chunk(&mut self) {
        if let super::Output::Chunk { chunk, .. } = self.inner.output() {
            chunk.clear();
        }
    }
}

impl<W: Write, R: Copied> CopyAll<W, R> {
    // r[impl vcf_passthrough.copy_all.threads]
    /// Copy with up to a few times `n` batches of records in flight on the
    /// rayon pool the calling thread runs in, else rayon's global pool.
    /// Without this (or [`threads_in`](Self::threads_in)), the calling
    /// thread copies.
    pub fn threads(mut self, n: NonZeroUsize) -> Self {
        self.workers = Workers::count(n.get(), None);
        self
    }

    // r[impl vcf_passthrough.copy_all.threads]
    /// [`threads`](Self::threads) on `pool`.
    pub fn threads_in(mut self, n: NonZeroUsize, pool: impl Into<Arc<ThreadPool>>) -> Self {
        self.workers = Workers::count(n.get(), Some(pool.into()));
        self
    }

    /// Batches of about `bytes` of records instead of 256 KiB (at least one
    /// record each): for tests that need many batches.
    #[doc(hidden)]
    pub fn batch_bytes(mut self, bytes: usize) -> Self {
        self.batch_bytes = bytes;
        self
    }

    // r[impl vcf_passthrough.copy_all]
    // r[impl vcf_passthrough.copy_all.failure]
    /// Copy every record, handing each copy to `each` with the record's
    /// components and a state from `init`: [`Keep::Yes`] writes it, with
    /// the edits `each` made, [`Keep::No`] leaves it out. Then finish the
    /// writer, as [`Writer::finish`].
    ///
    /// A state serves the records of one batch at a time, in order, and
    /// other batches before and after: it holds scratch, never what one
    /// record decides for another (that needs the loop over `copy_record`).
    ///
    /// # Errors
    /// The first error in record order: reading, what
    /// [`copy_record`](Writer::copy_record) and `emit` fail with, what
    /// `each` returns, writing. The records before it are written and none
    /// after; the writer is dropped unfinished, so the output has no BGZF
    /// EOF marker and no index. A panic in `init` or `each` reaches the
    /// caller once the jobs in flight have ended.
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
        if each(state, decided, &mut edit)? == Keep::Yes {
            edit.emit()?;
        }
    }
    Ok(())
}

/// A job's writer and the state `init` made for it.
struct Worker<S> {
    writer: Writer<Sink, Ready>,
    state: S,
}

impl<S> Worker<S> {
    /// Copy `records` into the writer's chunk, up to the first error.
    fn copy<R, E>(&mut self, records: &[R], map: &FieldMap, each: &E) -> Result<(), VcfError>
    where
        R: Copied,
        E: Fn(&mut S, &R::Decided, &mut RecordEdit<'_>) -> Result<Keep, VcfError>,
    {
        self.writer.clear_chunk();
        for record in records {
            let (decided, raw) = record.parts();
            let mut edit = self.writer.copy_record_with(map, raw)?;
            if each(&mut self.state, decided, &mut edit)? == Keep::Yes {
                edit.emit()?;
            }
        }
        Ok(())
    }
}

/// A batch back from its job: the worker, whose chunk holds the copies,
/// the records' buffers for reuse, and where the job stopped.
struct Done<R, S> {
    worker: Worker<S>,
    batch: Vec<R>,
    result: Result<(), VcfError>,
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
    // r[impl vcf_passthrough.copy_all.failure]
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
                    None => Worker { writer: writer.detached(), state: (self.init)() },
                };
                let (reply, receiver) = mpsc::sync_channel(1);
                let (each, cancel) = (self.each, self.cancel);
                scope.spawn(move |_| {
                    let mut worker = worker;
                    let result = if cancel.load(Ordering::Relaxed) {
                        Ok(())
                    } else {
                        worker.copy(batch.get(..n).unwrap_or_default(), &map, each)
                    };
                    // A failed send: the copy has stopped, nobody wants the batch.
                    if reply.send(Done { worker, batch, result }).is_err() {}
                });
                in_flight.push_back(receiver);
            }
            let Some(receiver) = in_flight.pop_front() else { break };
            // r[impl vcf_passthrough.copy_all.threads]
            // A job that sent nothing panicked; the scope raises its panic.
            let Done { mut worker, batch, result } =
                self.pool.wait(&receiver).map_err(|_| VcfError::CopyJobLost)?;
            if let Err(e) = writer.append(&mut worker.writer).and(result) {
                self.cancel.store(true, Ordering::Relaxed);
                return Err(e);
            }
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

/// A record a job copied: its length in the chunk and its span.
#[derive(Debug, Clone, Copy)]
struct Placed {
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
}

impl Chunk {
    pub(crate) fn push(&mut self, parts: &[&[u8]], tid: u32, beg: u64, end: u64) {
        let start = self.bytes.len();
        for part in parts {
            self.bytes.extend_from_slice(part);
        }
        let len = self.bytes.len().saturating_sub(start);
        self.records.push(Placed { len, tid, beg, end });
    }

    fn clear(&mut self) {
        self.bytes.clear();
        self.records.clear();
    }

    /// Write every record to `out`, in order.
    fn replay(&self, out: &mut Out<'_>) -> Result<(), VcfError> {
        let mut rest = self.bytes.as_slice();
        for &Placed { len, tid, beg, end } in &self.records {
            let split = rest.split_at_checked(len);
            debug_assert!(split.is_some(), "a chunk holds every record it placed");
            let (record, after) = split.unwrap_or((rest, &[]));
            out.record(&[record], tid, beg, end)?;
            rest = after;
        }
        Ok(())
    }
}
