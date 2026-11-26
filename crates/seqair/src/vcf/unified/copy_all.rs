//! The records a job of `Writer::copy_all` writes, kept to be written in
//! order by the writer that runs the copy.

use super::Out;
use crate::vcf::VcfError;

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

    pub(crate) fn clear(&mut self) {
        self.bytes.clear();
        self.records.clear();
    }

    /// Write every record to `out`, in order.
    pub(crate) fn replay(&self, out: &mut Out<'_>) -> Result<(), VcfError> {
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
