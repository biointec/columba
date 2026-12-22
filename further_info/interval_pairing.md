# Output-sensitive concordant pairing

Prototype against Columba PR #22 at `61d6e40`. The output contract is the
set of pairs left by that commit's compact output rule, including ties.
No output limit is used. This is a change to the pairing stage only.

## Scope

Fix a reference sequence, strand combination and mate assignment. Let the
two nonempty half-open intervals be `[x,y)` and `[z,w)`, with optimal unit
edit distances for the corresponding reads. PR #22 checks

    x <= z,   N <= w - x <= X.

This intentionally reproduces that commit's behavior even for containment.
Changing the fragment length to `max(y,w) - x` needs a new boundary test.
In particular, moving y would no longer always be harmless. The code only
uses this join for compact Vanilla edit-distance concordant output.
The full-output switch, discordant fallback, Hamming and RLC keep their
previous paths.

## Why nearby witnesses suffice

Let D be the sum of the two edit distances and let p be the four coordinates
of a pair. The existing compactor drops an eligible p if an eligible q has

    D(p) - D(q) = ||p - q||_1 > 0.

A unit endpoint change adds or removes one reference base. By the edit
distance triangle inequality, that changes the score by at most one.
Equality above implies that every one-step move from p towards q which
keeps that interval valid reduces its score by exactly one. This follows
by applying the inequality twice, through the intermediate point. It also
applies to a move of one endpoint of each mate simultaneously. All reduced
single-mate scores lie inside the original per-mate budgets. A move to
an empty interval cannot be an improving step for a nonempty read, since
a one-base reference costs at most the length of the read.

A move of y or an increase of z preserves eligibility. Exclude these
as possible improvements first. If q has a smaller z, decrementing z is
feasible unless z equals x. In that case q would have to decrease x too.
Likewise an increase in x can only be blocked by z equal to x or the
minimum length. At equal starts it would require increasing z, already
excluded. These observations leave only changes in x and w to consider.

If one of these changes works on its own, a one-step witness exists.
Otherwise the length bound blocks the change. To move x or w towards
q while preserving length, both coordinates would have to move in the
same direction. For a nonzero-width fragment window one of those two
moves alone must be feasible. For N equal to X, explicitly check the
two possible simultaneous translations of x and w by one. Translation
to the right requires x less than z. This covers any more distant witness.
Conversely each successful local test constructs a strictly better eligible
pair satisfying the original displacement equality. Equal-score alternatives
are never suppressed.

## From local tests to a range query

Compute four flags for each mate interval. Each flag says whether moving
one endpoint by one position lowers the score. Merging one sorted list
with its translation computes the flags. For a single score stratum only
the immediately preceding stratum can contain such witnesses.

Discard upstream intervals that can improve y. Group all others into
four lists by the two flags for decreasing and increasing x. Discard
downstream intervals that can improve by increasing z. For each remaining
downstream interval the possible upstream starts initially occupy

    [max(reference_start, w-X), min(z, w-N)].

Intersect that range with the constraints below, once per upstream class.

| Improving step | Necessary condition for survival |
|---|---|
| x decreases or w increases | w-x equals X |
| w decreases | w-x equals N |
| z decreases | x equals z |
| x increases | x equals min(z,w-N) |
| Both x and w decrease, N equals X | No survivors |
| Both x and w increase, N equals X | x equals z |

Each intersection is empty, a singleton coordinate or one contiguous
range. The implementation uses two offline sweeps to obtain the ranks of
each range in its list. It only visits pairs inside the surviving ranges.
Accumulating downstream indices per upstream row preserves the old order.

## Cost

For a fixed reference and orientation, let U and V count the participating
mate intervals, including preceding score buckets if supplied, and let P
count surviving pairs. Fixed-width stable radix sorting, monotone merges
and at most four ranges per downstream interval give **O(U + V + P)** time
and space for the join. Variable-width comparison sorting would instead
give O((U + V) log(U + V) + P). A single pair of output indices costs
constant amortized time. Zero output can still require reading both inputs.

In the multi-reference implementation, identifying the starts of G visited
contigs in the index of R contigs adds O(G log R) for reference lookups.
The BEST driver can run several joins, paying for the participating
buckets each time and potentially discarding a worse orientation. Its
total cost is the sum over calls. The bound excludes interval discovery,
ordering cached hits in the caller, sequence assignment, CIGAR generation,
and SAM serialization. The number of genuine ties can itself be quadratic.

## Checking the prototype

Build Vanilla with `-DBUILD_TESTING=ON` and run `ctest --output-on-failure`
in the build directory. The intervalpairing test computes edit distances by
dynamic programming over every nonempty reference substring. It exhaustively
pairs eligible intervals and independently applies the four-coordinate
dominance test. It checks ordered output on small binary strings, randomized
two-contig cases, reordered ties and a many-contig case. A subset also
compares the union of stratified joins with this oracle.

## Local experiments

32-bit Vanilla Release, Linux, SRR17981962 read pairs on HG00096 and
HG00097 chromosome 19. Fixed FR with N=0 and X=500, SA sampling 4, ordered
SAM, BEST identity 95%. Medians of three runs of the mapper's worker
timer in seconds. The first five rows used four threads on input prefixes.
The last two used one thread on the single repetitive pair SRR17981962.5492.
These are sample measurements on shared hardware.

| Mode | Input pairs | 61d6e40 | Prototype |
|---|---:|---:|---:|
| BEST | 10,000 | 0.335862 | 0.344908 |
| BEST+1 | 10,000 | 0.388352 | 0.406446 |
| BEST+2 | 10,000 | 0.504813 | 0.455750 |
| ALL, e=3 | 10,000 | 1.167395 | 0.181405 |
| ALL, e=4 | 1,000 | 0.492728 | 0.034048 |
| BEST+6 | 1 | 0.065032 | 0.008427 |
| ALL, e=8 | 1 | 20.205210 | 0.008679 |

The final row used separate batches for baseline and prototype. Including
index loading, median wall time went from 20.43 s to 0.23 s. Peak RSS went
from 984,784 KiB to 485,452 KiB. This stress case has 1,103,860 eligible
pairs before compaction and 100 reported pairs. The time ratio here should
not be extrapolated to typical reads.

All 18 end-to-end comparisons against the draft matched byte-for-byte after
excluding SAM headers. They included inferred bounds, exact length 151,
FR, FF, RF, and discordant fallback. A separate fixture with 317 copies
per mate, made from SRR17981962.12, retained all 100,489 exact pairs in
both ALL and BEST. A separate full-interval output check also matched.
The independent oracle passed 20,682 cases, including 366,139 eligible
pairs and 121,872 survivors, in both the 32-bit test build and a standalone
64-bit coordinate build with AddressSanitizer and UndefinedBehaviorSanitizer.

## Verifying the follow-up experiments

The local experiment table above describes the join alone. The following
commits add two independent changes.

- Standalone Vanilla ALL can drop dominated intervals before generating
  CIGAR strings. When pairing fails, unpaired mates use the same compact
  reporting definition as single-end mapping. Compare those records with
  two independent single-end runs. Set `COLUMBA_FULL_INTERVALS=1` to
  request all intervals, including redundant ones. This also uses the
  original exhaustive join, which can be expensive.
- Set `COLUMBA_USE_LB=1` to try the disjoint absent-substring lower bound.
  The default is off. After a failed exact search on a strand, the first
  request for a higher BEST budget computes the bound and marks cheaper
  strata as empty. A missing piece requires an edit within the piece. The
  pieces do not overlap, so their costs add. An exact k-mer can skip a
  known matching suffix. A missing k-mer falls back to one-base extensions
  to find the first absent suffix. This switch does not prune ALL or the
  initial ALL pass used in paired inference.

Both environment switches test for presence. Unset them to disable them.
For a direct comparison, use one index, ordered output (`-R`), identical
fragment bounds and thread count, and compare SAM records excluding headers.
For the lower bound the output should be identical to the default. For
compact ALL fallback, compare the primary records, concordant records and
best unpaired sets separately from the intentionally reduced secondary output.
