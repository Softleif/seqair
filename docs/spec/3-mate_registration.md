# Mate Registration

A read pair is one DNA fragment read from both ends. When the fragment is
shorter than the two reads together, the mates overlap: the same template
bases are read twice. A consumer that wants to pair those bases up should not
have to trust the two alignments to agree — around an indel the aligner often
spells the mates differently (one with the indel in its CIGAR, the other
soft-clipped or aligned through it with mismatches), and inside a tandem
repeat it places each mate on its own flank, wrong by whole repeat units.
Registration pairs the mates in read space instead, from the bases themselves,
using the alignments only to propose where to look.

Both mates are stored in reference orientation and read the same molecule, so
(barring sequencer indel errors) one integer offset `d` relates them:
`reverse[k]` and `forward[k + d]` are the same template base. *Forward* is the
mate without the reverse flag, *reverse* the mate with it. Query indices index
the stored SEQ, soft clips included.

Merging the mates at a wrong offset invents or removes an indel, so
registration refuses whenever the bases support a second offset; the rules
below say when that is, and what they cannot see.

## Coordinates

r[mate_registration.offset]
The offset `d` MUST be the integer such that reverse query index `k` and
forward query index `k + d` read the same template base. It MAY be negative.
In forward coordinates the template starts at forward index 0 (the forward
mate's 5' end) and ends at index `d + reverse_len - 1` (the reverse mate's 5'
end is its last stored base). The overlap — the template bases both mates read
— MUST be the forward indices `[max(0, d), min(forward_len, d + reverse_len))`.

r[mate_registration.read_through+2]
Forward bases at indices `≥ d + reverse_len` and reverse bases at indices
`< -d` are read-through into the adapter: the fragment is shorter than the
read. They MUST NOT be part of either mate's template range, and MUST NOT be
paired. This presumes that each stored SEQ reaches the base the sequencer read
first (forward index 0, the reverse mate's last index). A read trimmed at its
5' end before alignment breaks that presumption without a trace in the record:
the offset stays right, but the other mate's bases beyond the trimmed end are
then counted as read-through. Callers with 5'-trimmed reads get template
ranges that are too short, never wrong pairs.

## Preconditions

r[mate_registration.unpaired+2]
`RecordStore::register_mate(of, params)` registers record `of` against its
mate: the record the store's mate links, r[`record_store.link_mates`], name,
which already requires both to be mapped, primary and on one reference. It
MUST return `MateRegistration::Unpaired` with the matching `UnpairedReason`
when: `of` is outside the store (`MissingRecord`); the store links no mate to
it — it has none there, or the links are not built (`NoLinkedMate`); the two
mates have the same strand (`SameStrand`);
either has a hard clip, so its stored SEQ no longer starts or ends at the read's
end (`HardClipped`); either has no stored sequence (`NoSequence`); or either has
no aligned block, so the alignments propose nothing (`NoAlignedBlock`). The
checks run in that order and the first that applies is reported.
`UnpairedReason` names these failed preconditions only; mates that face
outward are an outcome of their own, `Outward`
(r[`mate_registration.outward+3`], r[`mate_registration.no_fit+3`]).

Every stored base, soft clips included, is compared as template. Bases at a
mate's 5' end that are not template — an inline UMI, a spacer — must be
removed from SEQ or masked to `N` before registration: where a short
fragment's overlap reaches them they disagree with the other mate's template
bases, and three of them can contradict or refute the true offset. Removing
them keeps the template ranges of r[`mate_registration.pairs+3`] exact, since
the stored SEQ then starts at the template; masked bases stay inside those
ranges and are paired as template.

r[mate_registration.symmetric+1]
For two linked mates `a` and `b`, `register_mate(a)` and `register_mate(b)`
MUST be equal.

## Scoring an offset

r[mate_registration.candidates+2]
Every pair of aligned blocks (maximal M/=/X runs, one from each CIGAR) implies
an offset `d = (ref_start_rev - q_start_rev) - (ref_start_fwd - q_start_fwd)`
for the blocks' first reference position and query index. The *considered*
offsets MUST be every offset within `max_shift` of an implied one whose overlap
is not empty, each once. An indel hidden from one alignment (soft-clipped, or
aligned through with mismatches) moves the true offset by the indel's length,
and a tract-length difference in a tandem repeat moves it by whole units; the
true offset is considered when that move is at most `max_shift`.

r[mate_registration.scoring+2]
The *score* of an offset MUST be, over its overlap, `+1` for every *compared*
position whose bases agree and `-3` for every compared position whose bases
differ. A position is compared when both mates hold A, C, G or T there and both
base qualities are at least `min_base_quality`; any other position (`N`, an
ambiguity code, `=`, a base below the threshold) scores 0. A read without
qualities (`QUAL` `*`) has no base below the threshold. The score is a log
likelihood ratio in units of `log 4`, of "these mates read one template at this
offset" against "they are unrelated": a chance agreement has probability 1/4,
so an agreement is worth one unit, and two bases of Q20 or better disagree on
one template base with probability under 1/50, which is about three units
against.

## Deciding

r[mate_registration.best+2]
The *best* offset is a considered offset with the highest score. If its score
is below `min_score`, nothing is registered (r[`mate_registration.no_fit+3`]).

r[mate_registration.ambiguity+5]
Two offsets are told apart only at positions both pair. The *lead* of the best
offset `b` over another offset `d` MUST be the score of `b` less the score of
`d` over the forward positions that both pair and at which either disagrees:
`+4` where `d` disagrees and `b` agrees, `+3` where `d` disagrees and `b` does
not compare, and `-4` and `-3` the other way round. Positions at which neither
disagrees add nothing, so an agreement counts only against a disagreement: in
a tandem repeat an offset a unit off agrees wherever the best one does, and
those agreements, like the positions only one of the two pairs, are free. A
disagreement at a compared position is evidence against its offset whether or
not the other offset compares there; counting the agreement of a position the
other does not compare would let a stretch of poor bases in one mate lend an
offset a unit's worth of agreements. `b` *refutes* `d` when its lead is at
least the *bar* `max(min_score, 4)`: disagreements worth what `min_score` asks
of the best offset, and at least one, so that a lead of 0 never refutes.

If another considered offset scores as much as the best one, the result MUST
be `Ambiguous`: the scores do not say which of the two is the best, and the
result must not depend on the order offsets are scored in. If another
considered offset scores at least `min(rival_score, best score)` and the best
does not refute it, the result MUST be `Ambiguous`: the bases support that
offset too. The threshold is absolute, not a difference from the best score:
in a tandem repeat an offset a unit off pairs a unit's positions more or fewer
and gains or loses their agreements for free, so a difference of scores is no
evidence. A lead counts no such position. Inside a pure tract an offset a whole
number of units off disagrees wherever the best one does and nowhere else, so
the lead is 0 and the rival stands; the bases refute it only through bases
that are not part of the repeat (a flank, a diverged copy) or through errors.

The alignments are a second witness. If the best offset is not an implied
one, the result MUST be `Ambiguous` unless each implied offset is contradicted
by the bases (it scores below 0) or refuted by the best one. An implied offset
at which no position is compared (the mates share no base there, or none is
comparable) scores 0, has a lead of 0, and is neither. An implied offset the
bases leave standing may be the true one: when each mate sees about one copy
of a repeat, a one-unit contraction allele gives identical reads and identical
alignments, so the bases cannot overrule the reference geometry. A best offset
that is itself implied is not affected.

r[mate_registration.periodic+5]
The bases can exclude another offset only through disagreements at positions
it pairs, so an offset that pairs few positions — down to "the mates do not
overlap" — is never excluded by them. The alignments exclude it only when they
imply another offset the bases leave standing
(r[`mate_registration.ambiguity+5`]); otherwise only the template's own
periodicity witnesses it. The *template* at the best offset `d` holds, at
every forward coordinate from `min(0, d)` to `max(forward_len, d +
reverse_len)`, the set of compared-quality A, C, G and T bases the mates read
there: empty for none, two bases where the mates disagree. It spans both reads
whole, so read-through bases, which r[`mate_registration.read_through+2`]
keeps out of the template ranges, take part here; they can only add windows,
and so only `Ambiguous` results. Let the overlap be `[s, e)` with length `L`.
For every period `p` in `1..=max_shift`, let `n = max(L - p, p)`; a *window*
is the `n` comparisons of template position `i` with `i + p` for `i` in `[a, a
+ n)`, for every start `a` from `e - p - n` to `s` whose comparisons lie
inside the template. A window thus holds every comparison within the overlap,
and at least one full period. A period with no such window is not checked:
that is every period once the template reaches less than about `2p` around
the overlap, and the reason r[`mate_registration.limits+7`] names short
repeats. A comparison of two non-empty sets scores `+1` if they share a base
and `-3` if not, and is *known*; one with an empty set scores 0; a known
comparison scoring `-3` is a *disagreement*. If any window scores at least
`min(rival_score, its known comparisons)` — `rival_score` worth of support, or
a full copy without a disagreement — the result MUST be `Ambiguous`: the
template holds a tandem copy at the overlap, one more or one fewer copy
explains the reads as well, and the molecule's tract length is not known. A
period MUST NOT count, though, when the overlap refutes it: when 4 times the
number of its disagreements between two positions at each of which both mates
compare a base reaches the bar of r[`mate_registration.ambiguity+5`]. Both
mates compare a position only inside the overlap, and every window holds those
comparisons. Were the truth one period away, each of them would share a base
unless a base error intervened, since the template puts at one of the two
positions the base the other copy count pairs with the other; so these
disagreements, like the positions of a lead, refute one copy more or fewer
only through base errors. A disagreement that reaches outside the overlap
compares a read with itself, or with the other mate across the overlap's
edge; the reads need not repeat there for one copy more or fewer to explain
them, and it does not count.

r[mate_registration.outward+3]
A pair whose best offset passes r[`mate_registration.ambiguity+5`] and
r[`mate_registration.periodic+5`] MUST be `Outward` when that offset
makes at least `max(min_score, 1)` bases of either mate read-through that its
CIGAR aligns (M/=/X); without one such base nothing says the mates face
outward, whatever `min_score` is. The rule presumes that read-through into the
adapter is soft-clipped by the aligner or trimmed before alignment, so that an
aligner extends a read into its adapter only as far as the adapter happens to
match the reference; `min_score` such bases are then as unlikely as a chance
registration, and the offset describes mates facing outward, which a fragment
read inward from both ends cannot produce. An end-to-end aligner (bowtie2's
default mode, `bwa aln`) aligns untrimmed read-through as M: a short fragment
from such a pipeline with `min_score` or more aligned adapter bases is
`Outward`, a refusal rather than a wrong registration.

r[mate_registration.registered]
Otherwise the result MUST be `Registered` with the best offset.

## Outcomes when nothing scores

r[mate_registration.no_fit+3]
When the best offset scores below `min_score`, or no offset is considered, the
result MUST be, in this order: `Apart` when the forward mate's clip-extended
span (its alignment extended by its soft clips) ends before the reverse mate's
begins — the reads cannot share a base; `Outward` when the reverse
mate's clip-extended span ends before the forward mate's begins;
`Inconsistent` when some implied offset has at least `min_score` compared
positions — the alignments say the mates share enough bases to decide, but no
offset's bases agree; and otherwise `TooShort` — the implied offsets compare
fewer than `min_score` positions, too few ever to reach the score. Geometry is
consulted only here, because a hidden indel moves a clip-extended span by its
length.

## Limits

r[mate_registration.limits+7]
Three classes of pair are beyond what registration decides, and the
documentation MUST state them. (1) An offset farther than `max_shift` from
every implied offset, or one at which the mates share no base, is never
weighed; in particular a tract-length difference of a tandem repeat whose unit
exceeds `max_shift` moves the true offset out of reach. (2) A true offset that
scores below `rival_score` cannot be told from chance unless the alignments
name it and the bases leave it standing: when it is not an implied offset,
when the bases contradict it (it scores below 0), or when another implied
offset is the best, another considered offset may be registered.
r[`mate_registration.periodic+5`] sees a repeat only through a window, and a
period has a window only when the template reaches about two periods around
the overlap: a repeat of two or three copies is invisible to it at any unit,
and there the alignment witness of r[`mate_registration.ambiguity+5`] is the
only guard. A disagreement inside the overlap refutes the offset one period
away, not its further multiples, and periods beyond `max_shift` are not
checked: with a unit longer than `max_shift / 2`, pure or diverged copies, a
molecule two copies longer or shorter than the alignments say leaves its true
offset unweighed (class 1) and no window to keep the pair `Ambiguous`, and
another considered offset — the implied one, or one between it and the truth
— may be registered. The witness counts every implied offset, however far
from the best: a block pair far apart on the reference (a long deletion or
skip in one CIGAR) can imply an offset whose overlap is empty, which is
neither contradicted nor refuted, so a best offset that is not implied is
then `Ambiguous`, never registered. A true offset the best one
refutes is no rival and no witness, at any score. The lead of any offset over
the true one is at most 4 times the number of positions at which the true
offset disagrees, and over reads without errors it disagrees nowhere; so
refuting it takes sequencing errors at `bar / 4` or more positions (3 at the
defaults). In a tandem repeat a pair of identical errors, one in each mate,
that line up under an offset a whole number of units off gives two such
positions, so two such pairs can have that offset registered. (3) An
insertion or deletion error of the sequencer in one mate inside the overlap
leaves no single true offset. When the part of the overlap past the error is
short, the offset of the rest is registered and the positions past the error
are paired one off: at the defaults, a 1-base indel error up to about 25 bases
from an end of a 100-base overlap is registered, one further in is mostly
refused. Such a registration carries the shifted positions' disagreements, and
`mismatches()` and `score()` are what a caller has to judge it by. In a
homopolymer, a mate that slipped (reading A15 where the molecule holds A16)
puts the two readings a base apart, and the flank on one side can refute the
offset of the other side's reading. Outside these three classes a `Registered`
result MUST carry the true offset.

## Using a registration

r[mate_registration.pairs+3]
`Registration::pairs()` MUST yield `(forward index, reverse index)` for exactly
the overlap, in forward order. `compared()`, `mismatches()` and `score()` MUST
be the registered offset's compared positions, disagreements among them, and
score, `compared() - 4 × mismatches()`.
`partner(of, q)` MUST map a query index of either mate to its partner's, or
`None` outside the overlap or for a record that is not one of the two.
`template(of)` MUST return the query range of that mate that reads template:
`[0, min(forward_len, d + reverse_len))` for the forward mate,
`[max(0, -d), reverse_len)` for the reverse mate. A `Registration` refers to
records by index and describes the store as it was when it was computed;
reordering or deduplicating the store invalidates it.

## Parameters and cost

r[mate_registration.params+2]
`RegistrationParams` MUST hold `min_score`, `rival_score`, `min_base_quality`
and `max_shift`, with defaults 12, 8, Q20 and 64, and MUST be constructible
outside the crate through `Default`. `min_score` 12 asks for odds of `4^12`
(about 17 million) to one that the mates share the template at the best
offset, against about 130 offsets considered at the default `max_shift`;
`rival_score` 8 counts odds of `4^8` (about 65,000) to one for any other offset
as support. Both are provisional until measured on real libraries, and the
documentation MUST say so. Every value is accepted, and
r[`mate_registration.limits+7`] holds for every value.

r[mate_registration.ambiguity_rate]
At the default parameters, two 150-base mates of pseudo-random sequence,
aligned plainly and overlapping by 12 to 16 error-free bases, SHOULD be
`Ambiguous` for at most one pair in 1,000, and each such pair that is not MUST
be registered at the true offset. A short overlap leaves room for chance: an
offset a few bases off pairs a few of its positions, and those agreeing by
chance can reach `rival_score`. Measured on 20,000 such pairs (4,000 per
overlap length), 5 are ambiguous.

r[mate_registration.cost+5]
Two 150 bp mates with one aligned block each take about 1.5 to 3.5 µs (release
build on an Apple M-series laptop, minima of three interleaved runs): 1.7 µs
at a 130-base overlap, 1.7 µs at 75 and 3.4 µs at 20 in pseudo-random
sequence, 2.9 to 3.6 µs at `max_shift` 150, and 1.4 µs for a pair a tandem
repeat makes `Ambiguous`. Most of it is the tandem-copy check, then the offset
scan. The cost grows with the number of aligned blocks, because every pair of
blocks implies an offset to scan around: with both CIGARs `(1M1I)×75` a pair
takes about 48 µs. Scoring an offset MUST stop within 64 positions of the
point where it can no longer reach `min(rival_score, min_score)`. A window of
r[`mate_registration.periodic+5`] MUST be abandoned within 64 comparisons of
the point where it holds a disagreement and can no longer reach
`rival_score`, and a window scoring `-s` rules out the next `s / 4` starts,
since sliding a window by one comparison changes its score by at most 4. The
rival check of r[`mate_registration.ambiguity+5`] MUST NOT rescore an offset
when at most eight offsets reached the scan's floor.
Registration MUST NOT allocate on the heap for reads of up to 300 bases and
CIGARs of up to four aligned blocks each.
