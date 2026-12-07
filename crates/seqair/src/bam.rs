//! BAM reading and pileup. Open a BAM file with [`IndexedBamReader`], fetch records into a
//! [`RecordStore`], then drive [`PileupEngine`] to iterate [`PileupColumn`]s.

// # Slab storage vs zero-copy references into decompressed blocks
//
// We considered skipping the copy in `RecordStore::push_raw()` and instead
// holding references directly into decompressed BGZF blocks. Our *hypothesis*
// (not yet validated with profiling) is that the slab design wins for pileup
// performance. The reasoning:
//
// 1. **Cache locality** — `Vec<Base>` is likely the hottest structure (accessed
//    every position for every active read). Contiguous and sequential, it should
//    prefetch well. In decompressed BAM blocks the 4-bit packed seq is
//    interleaved with headers, cigar, qual, and aux of neighboring records,
//    which would pull in irrelevant cache lines.
//
// 2. **Dense qual access** — qual bytes are packed tightly in the data slab. In
//    raw BAM, qual sits at a variable offset within each record, scattered across
//    64 KB decompressed blocks.
//
// 3. **Discarded overhead** — each BAM record carries a 36-byte fixed header
//    (refID, pos, bin, mq, flags, next_*, tlen) parsed once and never touched
//    again. Slabs store only what the pileup engine needs.
//
// 4. **Cold copy vs hot iteration** — `push_raw()` runs once per record during
//    region loading. The pileup hot loop (thousands of positions × dozens of
//    active reads) would benefit from dense packing on every iteration.
//
// 5. **Block-spanning records** — ~1% of records straddle BGZF block boundaries.
//    Zero-copy would need a fallback allocation for these, adding branches to
//    every accessor.
//
// 6. **Seq still needs decoding** — 4-bit BAM nibbles must be converted to `Base`
//    regardless, so the bases slab cannot be eliminated.
//
// TODO: validate with samply profiling on a real-world BAM to confirm that
// push_raw() is not a significant bottleneck and that slab access patterns
// are indeed cache-friendly.

// r[impl io.minimal_public_api]
pub mod aligned_pairs;
pub mod aligned_pairs_view;
#[path = "bam/aux_.rs"]
pub mod aux;
pub mod aux_data;
pub mod base_mod;
pub mod bgzf;
pub(crate) mod bgzf_writer;
pub mod cigar;
pub mod csi_index;
pub mod depth_cap;
pub mod header;
pub mod index;
pub(crate) mod long_cigar;
pub use long_cigar::LongCigarError;
pub mod mate;
pub mod mate_registration;
pub mod nm_md;
pub mod owned_record;
pub mod pileup;
pub mod raw_record;
pub mod reader;
pub(crate) mod record;
pub mod record_idx;
pub mod record_store;
pub mod region_buf;
pub mod seq;
pub mod stream;
#[cfg(test)]
pub(crate) mod test_util;
pub mod writer;

pub use aligned_pairs::{
    AlignedPair, AlignedPairs, AlignedPairsError, MatchKind, MatchPosition, MatchesOnly,
};
pub use aligned_pairs_view::{
    AlignedPairWithRead, AlignedPairWithRef, AlignedPairsWithRead, AlignedPairsWithRef,
    MatchedBase, MatchedBases, MatchedRef, MatchedRefs,
};
pub use aux_data::{AuxData, AuxDataError};
pub use base_mod::{
    BaseModError, BaseModState, FromRecordError, ModMode, ModStrand, ModType, Modification,
};
pub use bgzf::{BgzfError, BgzfStream, EofMarker};
pub use cigar::{CigarOp, CigarStr, PackedCigar};
pub use csi_index::{CsiError, CsiIndex};
pub use depth_cap::{DepthCap, DepthLimit};
pub use header::{BamHeader, BamHeaderError, ContigInfo};
pub use index::{AlignmentIndex, BaiError, BamIndex, MappedCounts, ReferenceStats};
pub use mate::MateFields;
pub use mate_registration::{
    MateRegistration, MismatchAllowance, Registration, RegistrationParams, UnpairedReason,
};
pub use nm_md::NmMdError;
pub use owned_record::{OwnedBamRecord, OwnedRecordError};
pub use pileup::{
    AlignmentView, Indel, PileupAlignment, PileupColumn, PileupEngine, PileupGuard, PileupOp,
    RefSeq,
};
pub use reader::{BamError, BamQuery, BamQueryCounts, BamShared, IndexedBamReader, RawQuery};
// `record` is intentionally not re-exported as a type. The production decode
// path is `RecordStore::push_raw`; the `record` module exposes only shared
// decode primitives (`parse_header`, `compute_end_pos_from_raw`, `DecodeError`).
pub use raw_record::{RawBamRecord, RawRecordEditError};
pub use record::DecodeError;
pub use record_idx::{RecordIdx, RecordRef};
pub use record_store::{
    CustomizeRecordStore, FilterRawFields, RecordStore, RejectUnmapped, Sequence,
};
pub use seqair_types::bam_flags as flags;
pub use seqair_types::{Offset, Pos0, Pos1};
pub use writer::{BamWriteError, BamWriter, BamWriterBuilder, ToPath, ToWriter};
