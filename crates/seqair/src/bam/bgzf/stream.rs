//! Front-to-back BGZF decoding from any [`Read`], with optional read-ahead
//! inflation on worker threads. See `r[bgzf.stream]`.

use super::{BgzfError, DataBlock, Frame, VirtualOffset, inflate_into, read_frame, resize_uninit};
use rayon_core::ThreadPool;
use std::{
    cell::RefCell,
    collections::VecDeque,
    io::{self, BufRead, Read},
    num::NonZeroU8,
    panic::{self, AssertUnwindSafe},
    sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
        mpsc,
    },
};
use tracing::warn;

/// Blocks inflated per batch: about 1 MiB of output. A rayon `spawn` plus the
/// reply round trip costs about 5% of throughput at 8 blocks (M4, 4 threads,
/// a 51 MB BAM: 59.8 ms against 57.0 ms at 16), so batches are this large.
const BLOCKS_PER_BATCH: usize = 16;

/// What to do when the input ends without the BGZF EOF marker block.
///
/// See `r[bgzf.stream.eof_marker]`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum EofMarker {
    /// Fail with [`BgzfError::MissingEofMarker`]: the input was probably cut
    /// short. The default.
    #[default]
    Required,
    /// Accept the end of input at a block boundary as the end of the stream.
    Optional,
}

/// Configures a [`BgzfStream`].
#[derive(Debug)]
pub struct BgzfStreamBuilder<R> {
    inner: R,
    workers: Workers,
    eof_marker: EofMarker,
    start: u64,
}

/// Where a stream's batches are inflated.
#[derive(Debug, Clone)]
pub(crate) enum Workers {
    /// On the thread that reads.
    Inline,
    /// On a rayon pool — the reading thread's (else the global one) when
    /// `pool` is `None` — with at most `n` batches in flight.
    Threads { n: NonZeroU8, pool: Option<SharedPool> },
}

/// A rayon pool a reader or writer runs jobs on: a caller's, or a writer's
/// own.
///
/// `ThreadPool` is not unwind-safe, and holding one would take
/// `UnwindSafe` and `RefUnwindSafe` from every reader and writer configured
/// with a pool; nothing of the pool that a panic could leave half-updated
/// is read by them, so this asserts both. It is the one place that does.
#[derive(Debug, Clone)]
pub(crate) struct SharedPool(pub(crate) Arc<ThreadPool>);

impl std::panic::UnwindSafe for SharedPool {}
impl std::panic::RefUnwindSafe for SharedPool {}

impl<R: Read> BgzfStreamBuilder<R> {
    // r[impl bgzf.stream.current_pool]
    /// Inflate up to `n` batches at once on the rayon pool the reading thread
    /// runs in — the one a caller's `pool.install(..)` or parallel iterator
    /// put it in — or, read from any other thread, rayon's global pool. A
    /// rayon program shares its threads without naming its pool. Without this
    /// (or [`Self::threads_in`]) the stream inflates on the reading thread.
    #[must_use]
    pub fn threads(mut self, n: NonZeroU8) -> Self {
        self.workers = Workers::Threads { n, pool: None };
        self
    }

    // r[impl bgzf.stream.shared_pool]
    /// Inflate up to `n` batches at once on `pool`, a rayon pool shared with
    /// other work (rastair's pileup workers, say).
    #[must_use]
    pub fn threads_in(mut self, n: NonZeroU8, pool: impl Into<Arc<ThreadPool>>) -> Self {
        self.workers = Workers::Threads { n, pool: Some(SharedPool(pool.into())) };
        self
    }

    /// Where to inflate, as chosen on another builder that forwards here.
    #[must_use]
    pub(crate) fn workers(mut self, workers: Workers) -> Self {
        self.workers = workers;
        self
    }

    /// The file offset `inner` starts at, when it was seeked into a BGZF
    /// file, so [`BgzfStream::virtual_offset`] names offsets in that file.
    #[must_use]
    pub(crate) fn start_offset(mut self, offset: u64) -> Self {
        self.start = offset;
        self
    }

    /// How to treat input that ends without an EOF marker block.
    #[must_use]
    pub fn eof_marker(mut self, eof_marker: EofMarker) -> Self {
        self.eof_marker = eof_marker;
        self
    }

    /// Configure the stream. Reads nothing yet, and starts no threads: a
    /// rayon pool starts its own (the global one on first use).
    pub fn build(self) -> BgzfStream<R> {
        let (pool, depth) = match self.workers.pool() {
            None => (None, 1),
            Some((pool, n)) => (Some(pool), n.saturating_mul(BATCHES_PER_THREAD)),
        };
        let mut stream = BgzfStream::with(self.inner, self.eof_marker, pool, depth);
        stream.consumed = self.start;
        stream
    }
}

/// How far the compressed input has been read.
#[derive(Debug, Clone, Copy)]
enum Input {
    /// More blocks may follow. `last_was_empty` tells whether the block read
    /// last was an empty one, which is what an EOF marker is.
    Open { last_was_empty: bool },
    /// Every block has been read (or reading failed; the failure is queued).
    Done,
}

/// What a batch yields, in stream order: the bytes of every block before the
/// first that failed, then that failure (or a read error that followed the
/// batch's blocks).
struct Batch {
    bytes: Vec<u8>,
    error: Option<BgzfError>,
}

impl Batch {
    fn failed(error: BgzfError) -> Self {
        Self { bytes: Vec::new(), error: Some(error) }
    }
}

/// A batch's output and the compressed buffer it came from, which goes back to
/// the stream for reuse.
struct Inflated {
    batch: Batch,
    compressed: Vec<u8>,
}

/// One batch, in stream order.
enum Pending {
    Ready(Batch),
    Waiting(mpsc::Receiver<Inflated>),
}

/// A batch on its way to the reader, with where its blocks start.
struct Queued {
    batch: Pending,
    starts: Vec<BlockStart>,
}

/// Where a block starts: its offset in the compressed input, and the offset of
/// its first byte in its batch's output. A batch's list ends with an entry for
/// the input offset after its last block, at the batch's length.
#[derive(Debug, Clone, Copy)]
struct BlockStart {
    input: u64,
    output: usize,
}

/// `inner`, counting the bytes read from it into `count`.
struct Counting<'a, R> {
    inner: &'a mut R,
    count: &'a mut u64,
}

impl<R: Read> Read for Counting<'_, R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(buf)?;
        *self.count = self.count.saturating_add(n as u64);
        Ok(n)
    }
}

impl Workers {
    /// [`Self::Inline`] for `n = 0`, else up to `n` jobs in flight on
    /// `pool`, or on the current pool for `None`. `n` is capped at 255, as a
    /// reader's `threads(n)` caps it; the public methods that take it say so.
    pub(crate) fn count(n: usize, pool: Option<Arc<ThreadPool>>) -> Self {
        match std::num::NonZeroUsize::new(n) {
            None => Self::Inline,
            Some(n) => Self::Threads {
                n: NonZeroU8::try_from(n).unwrap_or(NonZeroU8::MAX),
                pool: pool.map(SharedPool),
            },
        }
    }

    /// The pool to run jobs on and the number of threads asked for; `None`
    /// inline.
    pub(crate) fn pool(self) -> Option<(Pool, usize)> {
        match self {
            Self::Inline => None,
            Self::Threads { n, pool } => Some((
                pool.map_or(Pool::Current, Pool::Given),
                std::num::NonZeroUsize::from(n).get(),
            )),
        }
    }
}

/// The rayon pool a stream inflates (or a CRAM stream decodes, or a
/// writer compresses) on.
#[derive(Debug, Clone)]
pub(crate) enum Pool {
    /// One the stream owns or was given.
    Given(SharedPool),
    /// The reading thread's pool, else the global one, decided per batch.
    Current,
}

impl Pool {
    /// Whether the calling thread is one of this pool's.
    fn is_current(&self) -> bool {
        match self {
            Self::Given(SharedPool(pool)) => pool.current_thread_index().is_some(),
            Self::Current => rayon_core::current_thread_index().is_some(),
        }
    }

    /// Run `op` on the calling thread with a scope whose jobs run on this
    /// pool; returns once they have all ended.
    pub(crate) fn scope<'s, T>(&self, op: impl FnOnce(&rayon_core::Scope<'s>) -> T) -> T {
        match self {
            Self::Given(SharedPool(pool)) => pool.in_place_scope(op),
            Self::Current => rayon_core::in_place_scope(op),
        }
    }

    pub(crate) fn spawn(&self, job: impl FnOnce() + Send + 'static) {
        match self {
            Self::Given(SharedPool(pool)) => pool.spawn(job),
            Self::Current => rayon_core::spawn(job),
        }
    }

    // r[impl bgzf.stream.shared_pool]
    /// The reply to a job spawned here. On one of the pool's own threads,
    /// blocking would take that thread from the pool the job waits for (with
    /// one thread, forever), so it runs the pool's queued jobs instead until
    /// the reply is in, as rayon's own `join` does. An error means the job
    /// dropped its sender unanswered.
    pub(crate) fn wait<T>(&self, reply: &mpsc::Receiver<T>) -> Result<T, mpsc::RecvError> {
        if !self.is_current() {
            return reply.recv();
        }
        loop {
            match reply.try_recv() {
                Ok(value) => return Ok(value),
                Err(mpsc::TryRecvError::Disconnected) => return Err(mpsc::RecvError),
                Err(mpsc::TryRecvError::Empty) => match rayon_core::yield_now() {
                    Some(rayon_core::Yield::Executed) => {}
                    // Our job is on another thread: wait for it there.
                    _ => return reply.recv(),
                },
            }
        }
    }
}

/// Batches in flight per thread asked for: one inflating, one inflated and
/// waiting for the reader, so no thread waits on the reader to hand it work.
const BATCHES_PER_THREAD: usize = 2;

thread_local! {
    /// Each pool thread's decompressor, kept between batches.
    static DECOMPRESSOR: RefCell<Option<libdeflater::Decompressor>> = const { RefCell::new(None) };
}

/// Inflate a batch on a pool thread and send it back. A panic (there should
/// be none) drops `reply` unanswered, which the stream reports as
/// [`BgzfError::DecompressionWorkerLost`]; rayon would otherwise abort.
fn inflate_job(
    compressed: Vec<u8>,
    blocks: Vec<DataBlock>,
    out: Vec<u8>,
    reply: mpsc::SyncSender<Inflated>,
    dropped: &AtomicBool,
) {
    if dropped.load(Ordering::Relaxed) {
        // The stream is gone; nobody will read this batch.
        return;
    }
    let inflated = panic::catch_unwind(AssertUnwindSafe(|| {
        DECOMPRESSOR.with_borrow_mut(|d| {
            let d = d.get_or_insert_with(libdeflater::Decompressor::new);
            inflate_batch(d, &compressed, &blocks, out)
        })
    }));
    match inflated {
        // A failed send means the stream was dropped meanwhile.
        Ok(batch) => if reply.send(Inflated { batch, compressed }).is_err() {},
        Err(_) => warn!("a BGZF inflation job panicked"),
    }
}

/// Inflate `blocks`, in order, into `out` (replacing its contents). A block
/// that fails ends the batch: the blocks before it are kept.
fn inflate_batch(
    decompressor: &mut libdeflater::Decompressor,
    compressed: &[u8],
    blocks: &[DataBlock],
    mut out: Vec<u8>,
) -> Batch {
    let total = blocks.iter().map(|b| b.isize()).fold(0usize, usize::saturating_add);
    // Safety: every byte is written by `inflate_into` below, which covers
    // `0..total` block by block; on failure `out` is truncated to the blocks
    // written before return.
    unsafe { resize_uninit(&mut out, total) };
    let mut at = 0usize;
    for &block in blocks {
        let end = at.saturating_add(block.isize());
        let result = match out.get_mut(at..end) {
            Some(dst) => inflate_into(decompressor, compressed, block, dst),
            None => Err(BgzfError::TruncatedBlock),
        };
        if let Err(e) = result {
            out.truncate(at);
            return Batch { bytes: out, error: Some(e) };
        }
        at = end;
    }
    Batch { bytes: out, error: None }
}

// r[impl bgzf.stream]
/// A BGZF stream decoded front to back, from any [`Read`] — no `Seek` needed.
///
/// Built for whole-file reads (a BAM piped from an aligner, `stdin`):
/// [`BgzfReader`](super::BgzfReader) serves index-driven random access instead.
/// Empty blocks mid-stream are skipped (`r[bgzf.empty_block]`), input cut
/// short anywhere is an error (`r[bgzf.truncated_header]`,
/// `r[bgzf.stream.eof_marker]`), and after an error the stream stays failed
/// (`r[bgzf.stream.poison]`).
///
/// ```no_run
/// use seqair::bam::bgzf::BgzfStream;
/// use std::{io::BufRead, num::NonZeroU8};
///
/// let stdin = std::io::stdin().lock();
/// let four = NonZeroU8::new(4).expect("4 is not 0");
/// let mut stream = BgzfStream::builder(stdin).threads(four).build();
/// let mut line = Vec::new();
/// stream.read_until(b'\n', &mut line)?;
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub struct BgzfStream<R> {
    inner: R,
    /// Decompressed bytes of the batch being read, and the position in it.
    current: Vec<u8>,
    pos: usize,
    /// Where the blocks of `current` start (`BlockStart`'s list).
    starts: Vec<BlockStart>,
    /// The block of `starts` the last [`Self::next_virtual_offset`] found.
    block: usize,
    /// Bytes of compressed input read so far, plus the builder's start offset.
    consumed: u64,
    /// Batches read from the input but not yet returned, in stream order.
    pending: VecDeque<Queued>,
    /// Most batches `pending` may hold.
    depth: usize,
    input: Input,
    /// The error that ended the current batch, raised once its bytes are read.
    deferred: Option<BgzfError>,
    /// Set by the first error; every later read is [`BgzfError::Poisoned`].
    failed: bool,
    eof_marker: EofMarker,
    decompressor: libdeflater::Decompressor,
    /// Batches read so far.
    batches: u64,
    /// Buffers to reuse for compressed batches.
    spare: Vec<Vec<u8>>,
    /// Where batches are inflated; `None` inline.
    pool: Option<Pool>,
    /// Set when the stream is dropped, so queued jobs skip their batch.
    dropped: Arc<AtomicBool>,
}

impl<R> Drop for BgzfStream<R> {
    fn drop(&mut self) {
        self.dropped.store(true, Ordering::Relaxed);
    }
}

impl<R> std::fmt::Debug for BgzfStream<R> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("BgzfStream")
            .field("buffered", &self.current.len().saturating_sub(self.pos))
            .field("pending", &self.pending.len())
            .field("input", &self.input)
            .field("failed", &self.failed)
            .field("eof_marker", &self.eof_marker)
            .field("in_flight", &self.depth)
            .finish_non_exhaustive()
    }
}

impl<R: Read> BgzfStream<R> {
    /// A stream that inflates on the calling thread and requires the EOF marker.
    pub fn new(inner: R) -> Self {
        Self::with(inner, EofMarker::Required, None, 1)
    }

    fn with(inner: R, eof_marker: EofMarker, pool: Option<Pool>, depth: usize) -> Self {
        Self {
            inner,
            current: Vec::new(),
            pos: 0,
            starts: Vec::new(),
            block: 0,
            consumed: 0,
            pending: VecDeque::new(),
            depth,
            input: Input::Open { last_was_empty: false },
            deferred: None,
            failed: false,
            eof_marker,
            decompressor: libdeflater::Decompressor::new(),
            batches: 0,
            spare: Vec::new(),
            pool,
            dropped: Arc::new(AtomicBool::new(false)),
        }
    }

    /// Configure threads (or a shared pool) and EOF-marker handling.
    pub fn builder(inner: R) -> BgzfStreamBuilder<R> {
        BgzfStreamBuilder {
            inner,
            workers: Workers::Inline,
            eof_marker: EofMarker::Required,
            start: 0,
        }
    }

    // r[impl bgzf.stream.api]
    /// The rest of the current block batch, refilling first if it is used up;
    /// empty only at the end of the stream. Pair with [`Self::advance`].
    ///
    /// # Errors
    /// Any [`BgzfError`] from reading or inflating; then
    /// [`BgzfError::Poisoned`] on every later call.
    pub fn fill(&mut self) -> Result<&[u8], BgzfError> {
        if self.pos >= self.current.len() && !self.refill()? {
            return Ok(&[]);
        }
        Ok(self.current.get(self.pos..).unwrap_or_default())
    }

    /// Mark `n` bytes of what [`Self::fill`] returned as read.
    pub fn advance(&mut self, n: usize) {
        self.pos = self.pos.saturating_add(n).min(self.current.len());
    }

    /// Read up to `out.len()` bytes; `0` only at the end of the stream.
    ///
    /// # Errors
    /// As [`Self::fill`].
    pub fn read_up_to(&mut self, out: &mut [u8]) -> Result<usize, BgzfError> {
        let available = self.fill()?;
        let n = available.len().min(out.len());
        if let (Some(dst), Some(src)) = (out.get_mut(..n), available.get(..n)) {
            dst.copy_from_slice(src);
        }
        self.advance(n);
        Ok(n)
    }

    /// Fill `out` exactly.
    ///
    /// # Errors
    /// [`BgzfError::UnexpectedEof`] if the stream ends first (what was read is
    /// lost), or as [`Self::fill`].
    pub fn read_exact_into(&mut self, out: &mut [u8]) -> Result<(), BgzfError> {
        let mut done = 0;
        while let Some(rest) = out.get_mut(done..)
            && !rest.is_empty()
        {
            match self.read_up_to(rest)? {
                0 => return Err(BgzfError::UnexpectedEof),
                n => done = done.saturating_add(n),
            }
        }
        Ok(())
    }

    // r[impl vcf_reader.limits.growth]
    /// Append the next bytes to `out` until it holds `len`, growing it as
    /// they arrive ([`reserve_toward`]).
    ///
    /// # Errors
    /// [`BgzfError::UnexpectedEof`] if the stream ends first, or as
    /// [`Self::fill`].
    pub(crate) fn read_extend(&mut self, out: &mut Vec<u8>, len: usize) -> Result<(), BgzfError> {
        while let Some(rest) = len.checked_sub(out.len())
            && rest > 0
        {
            let available = self.fill()?;
            let n = available.len().min(rest);
            if n == 0 {
                return Err(BgzfError::UnexpectedEof);
            }
            reserve_toward(out, n, len);
            out.extend_from_slice(available.get(..n).unwrap_or_default());
            self.advance(n);
        }
        Ok(())
    }

    // r[impl bgzf.stream.virtual_offset+2]
    /// The virtual offset of the next byte [`Self::fill`] returns, once it has
    /// returned bytes of the current batch: `None` before the first fill, after
    /// an error, and where the offset within a block would not fit 16 bits.
    pub fn virtual_offset(&self) -> Option<VirtualOffset> {
        let i = self.starts.partition_point(|s| s.output <= self.pos).checked_sub(1)?;
        let start = self.starts.get(i)?;
        let within = u16::try_from(self.pos.checked_sub(start.output)?).ok()?;
        Some(VirtualOffset::new(start.input, within))
    }

    /// [`Self::virtual_offset`] for a reader that only moves forward: the
    /// block is found by stepping on from the last one found, not by a
    /// binary search over the batch's blocks.
    #[inline]
    pub(crate) fn next_virtual_offset(&mut self) -> Option<VirtualOffset> {
        let pos = self.pos;
        let mut i = self.block;
        while self.starts.get(i.saturating_add(1)).is_some_and(|s| s.output <= pos) {
            i = i.saturating_add(1);
        }
        let found = match self.starts.get(i) {
            Some(start) if start.output <= pos => {
                self.block = i;
                u16::try_from(pos.saturating_sub(start.output))
                    .ok()
                    .map(|within| VirtualOffset::new(start.input, within))
            }
            _ => self.virtual_offset(),
        };
        debug_assert_eq!(found, self.virtual_offset());
        found
    }

    /// Whether the stream has ended cleanly: everything was read and the
    /// input's end was accepted. Does not read.
    pub fn is_finished(&self) -> bool {
        !self.failed
            && self.deferred.is_none()
            && self.pos >= self.current.len()
            && self.pending.is_empty()
            && matches!(self.input, Input::Done)
    }

    /// Make the next non-empty batch current. `false` at the end.
    fn refill(&mut self) -> Result<bool, BgzfError> {
        if self.failed {
            return Err(BgzfError::Poisoned);
        }
        let result = self.refill_inner();
        if result.is_err() {
            self.failed = true;
            self.deferred = None;
            self.pending.clear();
            self.current.clear();
            self.starts.clear();
            self.block = 0;
            self.pos = 0;
        }
        result
    }

    fn refill_inner(&mut self) -> Result<bool, BgzfError> {
        loop {
            if let Some(e) = self.deferred.take() {
                return Err(e);
            }
            self.top_up();
            let Some(Queued { batch: next, starts }) = self.pending.pop_front() else {
                return Ok(false);
            };
            let Batch { bytes, error } = match next {
                Pending::Ready(batch) => batch,
                Pending::Waiting(reply) => {
                    let Inflated { batch, compressed } = self.wait(&reply)?;
                    self.recycle(compressed);
                    batch
                }
            };
            self.deferred = error;
            // The batch we leave behind becomes the next one's output buffer.
            let done = std::mem::replace(&mut self.current, bytes);
            self.recycle(done);
            self.pos = 0;
            self.starts = starts;
            self.block = 0;
            if !self.current.is_empty() {
                return Ok(true);
            }
        }
    }

    /// The reply for a batch (`r[bgzf.stream.shared_pool]`).
    fn wait(&self, reply: &mpsc::Receiver<Inflated>) -> Result<Inflated, BgzfError> {
        match &self.pool {
            Some(pool) => pool.wait(reply),
            None => reply.recv(),
        }
        .map_err(|_| BgzfError::DecompressionWorkerLost)
    }

    // r[impl bgzf.eof+2]
    // r[impl bgzf.empty_block]
    // r[impl bgzf.stream.eof_marker]
    // r[impl bgzf.stream.threads]
    /// Read batches from the input until `depth` are pending or the input is
    /// done. A read error, or a missing EOF marker, is queued after the batch
    /// it follows, so it reaches the consumer in stream order.
    fn top_up(&mut self) {
        // At most two new batches per refill: the queue still grows to `depth`
        // one batch per batch consumed, but a slow producer (a pipe) is never
        // waited on for the whole read-ahead before the first bytes return.
        let mut added = 0u8;
        while self.pending.len() < self.depth && added < 2 {
            let Input::Open { mut last_was_empty } = self.input else { return };
            added = added.saturating_add(1);
            let mut compressed = self.spare.pop().unwrap_or_default();
            compressed.clear();
            // The first batch is one block, so the header (and the format a
            // caller sniffs from it) arrives as soon as that block has.
            let size = if self.batches == 0 { 1 } else { BLOCKS_PER_BATCH };
            self.batches = self.batches.saturating_add(1);
            let mut blocks = Vec::with_capacity(size);
            let mut starts = Vec::with_capacity(size.saturating_add(1));
            let mut output = 0usize;
            // Where the last data block ends: the batch's end is named by the
            // frame there, even an empty one (the EOF marker) read after it.
            let mut data_end = self.consumed;
            let mut tail = None;
            while blocks.len() < size {
                let input = self.consumed;
                let mut counting = Counting { inner: &mut self.inner, count: &mut self.consumed };
                match read_frame(&mut counting, &mut compressed, &mut self.decompressor) {
                    Ok(Frame::Data(block)) => {
                        starts.push(BlockStart { input, output });
                        output = output.saturating_add(block.isize());
                        blocks.push(block);
                        last_was_empty = false;
                        data_end = self.consumed;
                    }
                    Ok(Frame::Empty) => last_was_empty = true,
                    Ok(Frame::EndOfInput) => {
                        self.input = Input::Done;
                        if !last_was_empty && self.eof_marker == EofMarker::Required {
                            tail = Some(BgzfError::MissingEofMarker);
                        }
                        break;
                    }
                    Err(e) => {
                        self.input = Input::Done;
                        tail = Some(e);
                        break;
                    }
                }
            }
            if let Input::Open { .. } = self.input {
                self.input = Input::Open { last_was_empty };
            }
            if !blocks.is_empty() {
                // r[impl bgzf.stream.virtual_offset+2]
                starts.push(BlockStart { input: data_end, output });
                let batch = self.dispatch(compressed, blocks);
                self.pending.push_back(Queued { batch, starts });
            }
            if let Some(e) = tail {
                let batch = Pending::Ready(Batch::failed(e));
                self.pending.push_back(Queued { batch, starts: Vec::new() });
            }
        }
    }

    /// Keep `buf` for reuse, up to what the batches in flight can need.
    fn recycle(&mut self, buf: Vec<u8>) {
        if self.spare.len() < self.depth.saturating_mul(2).saturating_add(2) {
            self.spare.push(buf);
        }
    }

    /// Inflate a batch now, or hand it to a worker.
    fn dispatch(&mut self, compressed: Vec<u8>, blocks: Vec<DataBlock>) -> Pending {
        let out = self.spare.pop().unwrap_or_default();
        let Some(pool) = &self.pool else {
            let batch = inflate_batch(&mut self.decompressor, &compressed, &blocks, out);
            self.recycle(compressed);
            return Pending::Ready(batch);
        };
        let (reply, receiver) = mpsc::sync_channel(1);
        let dropped = Arc::clone(&self.dropped);
        pool.spawn(move || inflate_job(compressed, blocks, out, reply, &dropped));
        Pending::Waiting(receiver)
    }
}

// r[impl vcf_reader.limits.growth]
/// Make room in `out` for `n` more bytes of the `len` it is to hold:
/// doubling, so appending costs amortised constant time, but never past
/// `len`, and never reserving bytes that have not arrived beyond that.
pub(crate) fn reserve_toward(out: &mut Vec<u8>, n: usize, len: usize) {
    if out.spare_capacity_mut().len() < n {
        let need = out.len().saturating_add(n);
        let want = out.len().saturating_mul(2).clamp(need, len.max(need));
        out.reserve_exact(want.saturating_sub(out.len()));
    }
}

/// `BgzfError` as an `io::Error` of kind `InvalidData`, recoverable by downcast.
fn to_io(e: BgzfError) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, e)
}

impl<R: Read> Read for BgzfStream<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        self.read_up_to(buf).map_err(to_io)
    }
}

impl<R: Read> BufRead for BgzfStream<R> {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        self.fill().map_err(to_io)
    }

    fn consume(&mut self, amt: usize) {
        self.advance(amt);
    }
}
