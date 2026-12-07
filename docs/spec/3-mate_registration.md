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
end (`HardClipped`); either has no stored sequence (`NoSequence`); or either has
no aligned block, so the alignments propose nothing (`NoAlignedBlock`). The
checks run in that order and the first that applies is reported. A pair whose
reverse mate lies wholly before its forward mate is `Unpaired(Outward)`
(r[`mate_registration.no_fit`]).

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
where both mates hold A, C, G or T and both base qualities are at least
`min_base_quality` is *compared*, and a *mismatch* when the bases differ. A
position with any other code on either side (`N`, an ambiguity code, `=`) or a
base below `min_base_quality` is neither: overlaps sit at the low-quality ends
of both reads, and most mate disagreements involve a low-quality base. A read
without qualities (`QUAL` `*`) has no base below the threshold. An offset *fits*
when it has at most `max(at_least, compared * percent / 100)` mismatches
(`MismatchAllowance`), and is *acceptable* when it fits with at least
`min_overlap` compared positions.

r[mate_registration.search+2]
If no candidate is acceptable, and either mate has a soft clip or an indel or
some candidate has at least `min_overlap` compared positions, the offsets
within `max_shift` of each candidate MUST be scored too: a hidden indel — in a
CIGAR that the other mate soft-clips, or aligned through with mismatches in two
gapless mates — moves the true offset away from every block pair's. The search
MUST NOT run when a candidate is acceptable, nor for two unclipped, gapless
alignments whose candidates have fewer than `min_overlap` compared positions.
Trying many offsets invites a chance fit (a random base matches with
probability 1/4), so an offset the search finds MUST have
`min_overlap + ceil(log4(offsets tried))` compared positions to be acceptable —
about four more for one candidate at the default `max_shift`.

r[mate_registration.best]
The registered offset MUST be the one acceptable offset.

r[mate_registration.ambiguity]
If more than one scored offset is acceptable, the result MUST be `Ambiguous`,
however their mismatch counts compare. Raw counts over overlaps of different
lengths do not rank offsets: a chance 11-base match with no mismatch beats a
56-base true overlap with two sequencing errors by more than any small margin.

r[mate_registration.periodic+2]
For every pair, including two gapless alignments with a single candidate, the
best offset shifted by each of `1..=max_period` either way MUST be scored over
the overlap alone: shifted by `p`, forward index `j` pairs with the reverse
partner of forward index `j - p`, for every `j` where both `j` and `j - p` lie in
the best offset's overlap. Bases outside the overlap (a mate's flank, the
adapter a read-through pair reads) MUST NOT count, so the rule asks whether the
overlap's own sequence is periodic. If a shift has at most `ambiguity_margin`
more mismatches than the best offset has over the same forward indices
(whatever their number of compared positions), the result MUST be `Ambiguous`:
the overlap holds no bases that tell the offset from the shift, as when it lies
inside a tandem repeat — then the molecule's tract length is not known, and
registration MUST NOT guess. The comparison is like for like: judged against
the mismatch allowance instead, two sequencing errors in a 14-position shift
of a 20-base periodic overlap ruled the true offset out and registered the
candidate one period off. A shift that leaves no overlap position paired is no
contender. `Registered` therefore requires that the overlap tells the offset
from every shift.

## Outcomes when nothing fits

r[mate_registration.no_fit]
When no scored offset is acceptable the result MUST be, in this order:
`Apart` when the forward mate's clip-extended span (its alignment extended by
its soft clips) ends before the reverse mate's begins — the reads cannot share
a base; `Unpaired(Outward)` when the reverse mate's clip-extended span ends
before the forward mate's begins, which a fragment read inward from both ends
cannot produce; `Inconsistent` when some candidate offset has at least
`min_overlap` compared positions — the alignments say the reads overlap but no
offset makes their bases agree; and otherwise `TooShort` — the alignments say
the reads share fewer than `min_overlap` compared positions, too few to check.
Geometry is consulted only here, after the search, because a hidden indel moves
a clip-extended span by its length.

## Using a registration

r[mate_registration.pairs]
`Registration::pairs()` MUST yield `(forward index, reverse index)` for exactly
the overlap, in forward order. `mismatches()` MUST count the mismatches among compared positions, and
`low_quality_mismatches()` the positions where both bases are A, C, G or T and
differ but a base quality is below `min_base_quality`. `partner(of, q)` MUST map a query index of either
mate to its partner's, or `None` outside the overlap or for a record that is
not one of the two. `template(of)` MUST return the query range of that mate
that reads template: `[0, min(forward_len, d + reverse_len))` for the forward
mate, `[max(0, -d), reverse_len)` for the reverse mate.

## Parameters and cost

r[mate_registration.params]
`RegistrationParams` MUST hold `min_overlap`, `min_base_quality`, the mismatch
allowance, `max_shift`, `max_period` and `ambiguity_margin`. The defaults are
10, Q20, 10 % but at least 1, 64, 8 and 1. `min_overlap` counts compared
positions only, and is at least one whatever the parameter says. They are provisional until measured on real
libraries, and the documentation MUST say so.

r[mate_registration.cost]
For two gapless, unclipped alignments with an acceptable offset, registration
MUST cost one pass over the overlap plus the ambiguity check, which stops
scoring a shifted offset as soon as it cannot be a contender. It MUST NOT
allocate on the heap for CIGARs of up to four aligned blocks each.
