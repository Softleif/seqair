# Mate Registration

A read pair is one DNA fragment read from both ends. When the fragment is
shorter than the two reads together, the mates overlap: the same template
bases are read twice. A consumer that wants to pair those bases up should not
have to trust the two alignments to agree — around an indel the aligner often
spells the mates differently (one with the indel in its CIGAR, the other
soft-clipped or aligned through it with mismatches). Registration pairs them in
read space instead, from the bases themselves, using the alignments only to
propose where to look.

Both mates are stored in reference orientation and read the same molecule, so
(barring sequencer indel errors) one integer offset `d` relates them:
`reverse[k]` and `forward[k + d]` are the same template base. *Forward* is the
mate without the reverse flag, *reverse* the mate with it. Query indices index
the stored SEQ, soft clips included.

## Coordinates

r[mate_registration.offset]
The offset `d` MUST be the integer such that reverse query index `k` and
forward query index `k + d` read the same template base. It MAY be negative.
In forward coordinates the template starts at forward index 0 (the forward
mate's 5' end) and ends at index `d + reverse_len - 1` (the reverse mate's 5'
end is its last stored base). The overlap — the template bases both mates read
— MUST be the forward indices `[max(0, d), min(forward_len, d + reverse_len))`.

r[mate_registration.read_through]
Forward bases at indices `≥ d + reverse_len` and reverse bases at indices
`< -d` are read-through into the adapter: the fragment is shorter than the
read. They MUST NOT be part of either mate's template range, and MUST NOT be
paired.

## Preconditions

r[mate_registration.unpaired]
`RecordStore::register_mates(a, b, params)` MUST return
`MateRegistration::Unpaired` with the matching `UnpairedReason` when:
either index is outside the store (`MissingRecord`); the two records are not
each other's linked mate (`NotMates` — registration works on the store's mate
links, r[`record_store.link_mates`], which already require both to be mapped,
primary and on one reference); both have the same strand (`SameStrand`);
either has a hard clip, so its stored SEQ no longer starts or ends at the read's
end (`HardClipped`); either has no stored sequence (`NoSequence`); either has
no aligned block, so the alignments propose nothing (`NoAlignedBlock`); or the
reverse mate's clip-extended span ends before the forward mate's begins
(`Outward`), which a fragment read inward from both ends cannot produce. The
checks run in that order and the first that applies is reported.

r[mate_registration.symmetric]
The result MUST NOT depend on the order of the two indices.

## Finding the offset

r[mate_registration.candidates]
Candidate offsets MUST come first from the alignments: every pair of aligned
blocks (maximal M/=/X runs, one from each CIGAR) implies
`d = (ref_start_rev - q_start_rev) - (ref_start_fwd - q_start_fwd)` for the
blocks' first reference position and query index. Candidates MUST be
deduplicated.

r[mate_registration.scoring]
An offset is scored over its overlap by comparing bases as bases: a position
where both mates hold A, C, G or T is *compared*, and a *mismatch* when they
differ; any other code on either side (`N`, an ambiguity code, `=`) is neither.
An offset is *acceptable* when it has at least `min_overlap` compared bases and
at most `max(at_least, compared * percent / 100)` mismatches
(`MismatchAllowance`).

r[mate_registration.search]
If no candidate is acceptable and either mate has a soft clip or an indel, the
offsets within `max_shift` of each candidate MUST be scored too: a hidden
indel, or an indel in one CIGAR that the other mate soft-clips, moves the true
offset away from every block pair's. The search MUST NOT run when a candidate
is acceptable, nor for two unclipped, gapless alignments.

r[mate_registration.best]
The registered offset MUST be the acceptable offset with the fewest mismatches.

r[mate_registration.ambiguity]
If any other scored offset, or the best offset shifted by `1..=max_period`
either way, is acceptable and has at most `ambiguity_margin` more mismatches
than the best, the result MUST be `Ambiguous`: the overlap lies in a repeat and
the offset is not determined. Registration MUST NOT guess.

## Outcomes when nothing fits

r[mate_registration.no_fit]
When no scored offset is acceptable the result MUST be, in this order:
`Apart` when the forward mate's clip-extended span (its alignment extended by
its soft clips) ends before the reverse mate's begins — the reads cannot share
a base; `Inconsistent` when some candidate offset has at least `min_overlap`
compared bases — the alignments say the reads overlap but no offset makes their
bases agree; and otherwise `ShortOverlap` — the alignments place the mates too
close to share `min_overlap` compared bases, so nothing can be confirmed.

## Using a registration

r[mate_registration.pairs]
`Registration::pairs()` MUST yield `(forward index, reverse index)` for exactly
the overlap, in forward order. `partner(of, q)` MUST map a query index of either
mate to its partner's, or `None` outside the overlap or for a record that is
not one of the two. `template(of)` MUST return the query range of that mate
that reads template: `[0, min(forward_len, d + reverse_len))` for the forward
mate, `[max(0, -d), reverse_len)` for the reverse mate.

## Parameters and cost

r[mate_registration.params]
`RegistrationParams` MUST hold `min_overlap`, the mismatch allowance,
`max_shift`, `max_period` and `ambiguity_margin`. The defaults are 10, 10 % but
at least 1, 64, 8 and 1. They are provisional until measured on real
libraries, and the documentation MUST say so.

r[mate_registration.cost]
For two gapless, unclipped alignments with an acceptable offset, registration
MUST cost one pass over the overlap plus the ambiguity check, which stops
scoring a shifted offset as soon as it cannot be a contender. It MUST NOT
allocate on the heap for CIGARs of up to eight aligned blocks each.
