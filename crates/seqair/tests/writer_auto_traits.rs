//! The writers keep their auto traits whatever they compress on: a pool a
//! writer holds (`compression_threads_in`) takes none of them away. A VCF
//! `Writer` keeps the record it copies, whose views use `RefCell`s, so it
//! is neither `Sync` nor `RefUnwindSafe`.

use seqair::bam::{BamWriter, BamWriterBuilder, ToWriter};
use seqair::vcf::{Ready, Writer};
use std::panic::{RefUnwindSafe, UnwindSafe};

fn all<T: Send + Sync + Unpin + UnwindSafe + RefUnwindSafe>() {}
fn owned<T: Send + Unpin + UnwindSafe>() {}

// r[verify bgzf.writer.parallel+3]
#[test]
fn writers_keep_their_auto_traits() {
    owned::<Writer<Vec<u8>>>();
    owned::<Writer<Vec<u8>, Ready>>();
    all::<BamWriterBuilder<'static, ToWriter<Vec<u8>>>>();
    all::<BamWriter<Vec<u8>>>();
}
