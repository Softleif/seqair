//! Auto traits the writers and the reader builders must keep. The writers
//! keep exactly those of seqair 0.11.0, whatever they compress on and
//! whatever record they keep for a copy. The reader builders that take a
//! pool are pinned at what they are now: since the pool they hold became
//! unwind-safe they are `UnwindSafe` and `RefUnwindSafe`, which 0.11.0's
//! were not, and that addition must stay. A `RecordEdit` borrows the
//! writer's output as a `dyn Write`, so it is `Unpin` only, as in 0.11.0.

use seqair::bam::{BamWriter, BamWriterBuilder, ToWriter};
use seqair::vcf::{Ready, RecordEdit, Writer};
use std::panic::{RefUnwindSafe, UnwindSafe};

/// Whether `$t` implements `$tr`: the inherent constant where it does,
/// the blanket trait's otherwise.
macro_rules! has {
    ($t:ty, $tr:path) => {{
        #[allow(dead_code, reason = "used only where `$t` lacks `$tr`")]
        trait No {
            const V: bool = false;
        }
        impl<T: ?Sized> No for T {}
        struct W<T: ?Sized>(std::marker::PhantomData<T>);
        #[allow(dead_code, reason = "used only where `$t` has `$tr`")]
        impl<T: ?Sized + $tr> W<T> {
            const V: bool = true;
        }
        <W<$t>>::V
    }};
}

/// `(Send, Sync, Unpin, UnwindSafe, RefUnwindSafe)` of `$t`.
macro_rules! traits {
    ($t:ty) => {
        (
            has!($t, Send),
            has!($t, Sync),
            has!($t, Unpin),
            has!($t, UnwindSafe),
            has!($t, RefUnwindSafe),
        )
    };
}

const ALL: (bool, bool, bool, bool, bool) = (true, true, true, true, true);

// r[verify bgzf.writer.parallel+3]
// r[verify vcf_passthrough.raw]
/// Probed against the published 0.11.0.
#[test]
fn writers_keep_the_auto_traits_of_0_11_0() {
    assert_eq!(traits!(Writer<Vec<u8>>), ALL);
    assert_eq!(traits!(Writer<Vec<u8>, Ready>), ALL);
    assert_eq!(traits!(Writer<std::fs::File>), ALL);
    assert_eq!(traits!(Writer<std::fs::File, Ready>), ALL);
    assert_eq!(traits!(RecordEdit<'static>), (false, false, true, false, false));
    assert_eq!(traits!(BamWriterBuilder<'static, ToWriter<Vec<u8>>>), ALL);
    assert_eq!(traits!(BamWriter<Vec<u8>>), ALL);
}

/// The reader builders that take a pool (`threads_in`) hold it unwind-safe,
/// so they have all five, two more than in 0.11.0. A `StreamReaderBuilder`
/// holds its input as a `Read + Send` trait object, so it is `Send` and
/// `Unpin` only, as in 0.11.0.
#[test]
fn reader_builders_have_all_auto_traits_with_a_pool() {
    use seqair::bam::bgzf::BgzfStreamBuilder;
    use seqair::reader::AlignmentStreamBuilder;
    use seqair::vcf::{Raw, ReaderBuilder, StreamReaderBuilder};
    assert_eq!(traits!(ReaderBuilder<'static, Raw>), ALL);
    assert_eq!(traits!(BgzfStreamBuilder<std::fs::File>), ALL);
    assert_eq!(traits!(AlignmentStreamBuilder<std::fs::File>), ALL);
    assert_eq!(traits!(StreamReaderBuilder<Raw>), (true, false, true, false, false));
}
