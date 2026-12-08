# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## Unreleased

### Added

- **Separate gap continuations for insertions and deletions.** `Read::with_split_gaps` takes an
  insertion-continuation and a deletion-continuation track. An insertion's further bases are
  charged their own insertion continuation and it returns to a match at one minus that of the
  base after it; a deletion's further bases are charged the deletion continuation of the base
  before the gap, and it returns at one minus that of the base after it. A caller with a
  tandem-repeat model can now price longer insertion and deletion slips as measured for each,
  where one track priced the one as the other. `Read::new`, `Read::uniform` and
  `Read::with_pcr_indel_model` fill both from one track, and with the two equal every kernel
  computes what it did with one, bit for bit. The free start matches at the insertion exit, which
  keeps a read with steady split tracks mirror-symmetric (`tests/symmetry.rs`).
- The strip, batch and pairs kernels weigh a match's diagonal insertion and deletion cells by
  their exit shares, two multiplies more per cell: on aarch64 `align_strips_simd` is 7–8 % and
  `Candidates::align` 6.5 % slower for reads with one track, `align_reads` 2.5 %.

### Changed

- **`Read::gap_quals` is gone**: `Read::insertion_gap_quals` and `Read::deletion_gap_quals` replace
  it. A breaking change.
- The GPU row record is 16 bytes (was 12), for the second continuation byte, and the transition
  table grows by a 256×256 table of exit shares (256 KiB).

## v0.4.0 (2026-12-07)

### Changed

- **A Metal launch is one dispatch at its widest band class.** On Metal a launch takes as long
  as its longest pair, and its dispatches run one after another, so a launch with several band
  classes waited once per class. The whole launch is now one dispatch at its widest class; a
  narrower pair masks the positions past its own band, so the scores are identical. In rastair,
  NA12878 chr12 at 26x with `--gpu` runs in 11.24 s instead of 12.16 s. Other backends keep one
  dispatch per class.
- MSRV 1.98.1 → 1.100: `smallvec` 2.0.0-beta.5, which the lock file resolves, declares `rust-version = "1.100"`.
- **Both ends of a read are scored alike, which GATK's pair-HMM does not do.** GATK starts every
  read in the deletion row but sums the last row's match and insertion cells, so a read may end
  with an insertion but not begin with one, and a mismatch at a read's last base is about twice
  as likely as the same mismatch at its first (`0.34` in log10 at Q40 bases and a Q44 gap open).
  Mirroring a read swaps its ends, so a scenario and its reverse complement were scored with
  different likelihoods. Now a read may also begin with an insertion, opened at its first base's
  insertion quality, and an insertion after the haplotype's last base no longer counts, as none
  before its first ever did. The model is then mirror-symmetric wherever a read's gap qualities
  are the same at every base (`tests/symmetry.rs`). Every likelihood moves, by about
  `match_to_insertion` of itself (`1.7e-5` in log10 at Q44) where the read's first base fits,
  and by `log10(1 + match_to_insertion / (eps / 3))` where it does not (`0.34` at Q40 and Q44),
  which is what a mismatched last base always got; a read that runs past its haplotype's end is
  now impossible. GATK's own write-up of its model calls the limitation unnecessary. The crate
  docs' _Where compair differs from GATK_ says why, how, and how far the numbers move;
  `align_full_gatk` (doc-hidden) keeps GATK's ends for the tests that compare with GATK and
  rust-bio. In rastair on NA12878 chr12 (26x and 73x, GIAB and Platinum Genomes) SNV and indel
  F1 move by at most 0.0001.

### Documentation

- `PcrIndelModel` is no longer called GATK's model. It has GATK's shape, rate and floor, but
  `ln 2` where GATK's curve has `pi` and Q45 where it has Q40, so it reaches Q20 at seven
  repetitions where GATK's is still at Q39. The scores are unchanged.
- The crate docs credit GKL for computing in `f32` and redoing a pair in `f64`, and no longer
  claim `Candidates` is faster than `align_reads` on the 10s dataset (they are within 4% on a
  3950X). The test data's GKL licence is MIT, not Apache-2.0, and v0.2.0 is dated as released.

## v0.3.0 (2026-10-27)

### Breaking

- **seqair-types 0.4.0**: the re-exported `Strand` has no `Unknown`, so a `Read` always carries a known strand and `Error::UnknownStrand` is gone.

### Performance

- **The batch and pairs kernels renormalise in vectors** at each strip crossing instead of lane by
  lane, and compare row numbers against a lane of read lengths instead of rebuilding two masks per
  row. Scores are unchanged. Little difference on M4 or AVX-512; with fearless_simd 1.2 (pick it
  up with `cargo update -p fearless_simd`) the strip kernel paths are about 6% faster than 0.2.1
  in `target-cpu=native` builds on AVX-512. Thanks to [Dylan Costo](https://github.com/DylanCosto)
  for the AVX-512 measurements ([#84](https://github.com/Softleif/seqair/pull/84)).

## v0.2.1 (2026-10-20)

### Changed

- **`Read::with_pcr_indel_model` builds a read in half the time.** `PcrIndelModel::fill_gap_open`
  no longer takes an `exp` for every run of one repetition, which is most of them and is what the
  track already holds; the track is unchanged. `read_build/64x150/pcr` 147 → 77 µs.

### Fixed

- **`Wait::Block` no longer loses a launch on a shared device.** When several threads poll one
  device, another thread's poll could take a launch's map callback, and `collect` reported
  `MapPending` before that thread ran it; it now waits for the callback.
- **A failed `collect` unmaps its buffer** (after a timeout, say), so the aligner's next
  `submit` no longer fails with "buffer is still mapped" for the rest of its life.

## v0.2.0 (2026-10-08)

### Breaking

- **GPU scores carry their trust floor; `compair::trusted` is private.** `Handle::collect` (and
  the emulator) return `GpuScore`s instead of `Log10Likelihood`s: `trusted()` is the score where
  a CPU entry point would keep it, `or_rescore(haplotype, read, emission, band)` scores the pair
  again in `f64` where it would not (~1% of pairs), and `untrusted()` is the kernel's own number,
  for kernel comparisons. The floor is worked out when the pair is pushed, so a caller no longer
  has to remember to pass every score through `trusted` — forgetting it gave silently wrong scores
  below log10 ~ -40.
- **The free `align_reads`, `align_pairs`, `align_batch` and `align_candidates` are gone.** Each
  built a fresh `Workspace` per call and duplicated a `Workspace` method one-for-one; keep a
  `Workspace` (`Workspace::new().align_reads(..)` for a one-off). The per-pair free functions
  stay.

### Added

- **Per-position methylation levels on a `Haplotype`** (`with_betas`, `betas`), kept through
  `with_insertion`, `with_deletion` and `reverse_complement`, and read by the new
  `Betas::OfHaplotype(fallback)`. Haplotypes with different indels applied no longer line up
  with one `Betas::PerSite` slice; this is what lets a TAPS caller score them in one call with
  the column's own methylation estimate, so a deletion spelled across a methylated `CpG` is not
  mistaken for a cheaper conversion. `HapSite` gains `beta` and loses `Eq`.
- **`PcrIndelModel`**, a PCR indel gap model after GATK's (documented as GATK's until 0.4.0): the gap-open quality falls inside tandem
  repeats (units of 1 to `max_unit` bases) as `gap_open - exp(repeats / (rate * ln 2)) + 1`,
  rounded and kept between `floor` and `gap_open`. `Default` is GATK's conservative setting (Q45,
  floor Q10, rate 3, units up to 8, 20 repetitions; GATK's rate and floor, not its curve). `gap_open_qual(repeats)` and
  `fill_gap_open(bases, track)` compute it, and **`Read::with_pcr_indel_model(bases, base_quals,
  &model, gap_qual, strand)`** builds a read from it, so a caller passes no per-base gap tracks.
- **`Workspace::align_reads_into` and `ScoreMatrix`**: `align_reads` into a buffer that knows its
  haplotype count, with `row(read)`, `rows()`, `reads()`, `haplotypes()` and `as_flat()`, so a
  caller cannot slice the read-major scores with the wrong stride. `Workspace::align_reads` stays
  for callers that want the flat buffer.
- **`Haplotype::with_insertion(anchor, &inserted)` and `Haplotype::with_deletion(anchor, len)`**:
  the haplotype with an allele applied after the base at `anchor`, `None` when it does not fit,
  with `CpG` roles recomputed from the new sequence.
- **`Log10Likelihood::as_f32`**, the documented narrowing for callers that store scores as `f32`.
- **`GpuPairs::push_reads(haplotypes, reads, emission)`**: every read against every haplotype of
  its strand in one call, read-major like `Workspace::align_reads`, returning where the scores
  land in the launch. Replaces the push loop every GPU caller wrote by hand.

### Changed

- **A `Read` keeps its four quality tracks in one allocation**, and `Read::uniform` and
  `Read::with_pcr_indel_model` write the indel tracks straight into it: building a read allocates
  four times (bases, qualities, error probabilities, transitions) instead of seven, plus three
  temporary tracks for `uniform`. Scores are unchanged. When a read has more than one problem,
  `Read::new` now reports a wrong-length track before a missing quality in an earlier one.
- **`Workspace::align_reads` and `align_reads_into` take owned or borrowed haplotypes and
  reads** (`&[H]` and `&[(R, Band)]` with `H: Borrow<Haplotype>`, `R: Borrow<Read>`), and
  `align_candidates` and `align_batch` take owned or borrowed haplotypes, so a caller's
  `Vec<(Read, Band)>` goes in as it is. Existing `&[&T]` call sites compile unchanged.
- The bit-parity oracles (`Workspace::align_batch_scalar`, `align_pairs_scalar`,
  `Candidates::align_strips`, `align_strips_simd`) are hidden from the docs.
