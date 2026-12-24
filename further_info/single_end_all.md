# Which single-end alignments does ALL report?

This rule applies to single-end reads mapped with `-a all` and edit distance.
Each read orientation and reference sequence is considered separately.
The output consists of representative placements. Many ways of inserting
a gap can describe the same placement.

Consider a read of 20 As and a reference of 21 As flanked by C and G.
There are two perfect placements one base apart. Both should be visible
at every edit limit. A filter comparing start positions within twice the
requested limit can collapse these copies as soon as the limit reaches one.

## Definition

Write a placement as a nonempty half-open interval `[s,e)` on one contig of
length `N`. Its score `d` is the minimum global edit distance between the
oriented read and that substring, with unit cost for each inserted, deleted
or substituted base. Only intervals with `d ≤ k` are considered, where `k`
is the requested edit limit. Different optimal CIGARs for a single interval
count as one placement.

1. **Check both endpoints.** Fix the start and choose the end minimizing
   `(d, e−s)` in lexicographic order. Fix the end and choose the start the
   same way. An interval is eligible only when both choices give that
   interval. We call such an interval a *reciprocal optimum*. If a single
   boundary can be moved to lower the score, or to shorten the span without
   increasing the score, the original interval is ineligible.
2. **Choose representatives.** Process eligible intervals in ascending
   order of `(d, e−s, min(s, N−e))`. The last component measures distance
   to the nearer contig boundary and breaks ties identically after reversal.
   Process equal keys as one batch. Keep `B = [s,e)` at distance `b` unless a
   retained `A = [u,v)` at distance `a` from a strictly earlier batch satisfies

   `h(A,B) = max(0, s−u, v−e) ≤ a+b`.

The left side is the directed Hausdorff distance from A to B. Equivalently,
expand B by `a+b` bases on each side and ask whether it contains A. The
direction matters. A long, worse interval enclosing a better one provides
little evidence of a separate placement. Two equal-length spans shifted by
three bases have directed distance three. If both have ED 1, the radius is
two and neither suppresses the other. At a shift of two the earlier one
wins, unless the priorities tie. Only retained representatives can suppress
later candidates. A chain of overlaps does not imply a single representative.

## Consequences of the definition

* Distinct perfect copies have the same width and suppression radius zero.
  Both endpoints are optimal, so every perfect placement survives.
* Increasing `k` cannot remove a previously selected interval. Any new
  interval has a worse score than every interval admitted at the old limit.
  It cannot improve an old endpoint choice or enter an earlier batch.
* Reversing the reference and the oriented query interchanges the two
  endpoints. The priority and suppression test are unchanged under
  `[s,e) → [N−e,N−s)`. Equal-priority intervals never suppress one another.
* A globally lowest-scoring, shortest interval on a contig and strand
  is reciprocal. If any interval is in budget, at least one survives there.

These statements describe the selection rule given complete candidates.
They concern placement membership. The order of SAM records, tie-breaking
between optimal edit paths, primary selection and MAPQ are distinct issues.
The rule can merge real copies of an imperfect repeat. It does not infer a
read's biological origin.

## How the mapper implements the rule

The definition above is also a small, exhaustive test oracle. Enumerating
all substrings of a genome would be prohibitively expensive. The mapper
instead combines the candidates from the search schemes before selection.

### Search and verification

At a direction change after reaching an outer edge of the read, consider
the rows for the same occurrence. If a partial alignment can be replaced
by a cheaper or equally cheap shorter one, copying the remaining
alignment on the opposite side gives a better span with the same opposite
endpoint. That contradicts reciprocal optimality, provided the replacement
stays on the same contig. This allows the first global minimum at an outer
turn. Interior turns retain local minima. The final reporting step can
also require multiple minima.

Vanilla can switch to verification in the reference text. The backward
pass yields optima at candidate starts. A reciprocal optimum must already
win at its start, so the fast path only needs that pass. The conservative
search can collect the other endpoint profile as well. A fixed end already
determines which profile is needed.

At either endpoint the minimum score changes by at most one per base.
The two sweeps in `markOptima` propagate a score plus coordinate difference,
breaking ties by the other endpoint. This reconstructs the effect of
omitted rows along a slope. A gap greater than `4k` between starts separates
independent groups since each width differs from the read length by at most
`k`. The implementation uses `k` for search bounds, never as the suppression
radius.

### Missing competitors and contig joins

A candidate may look reciprocal when a better alternative was pruned.
For the fast path assume `k` is smaller than the read length. Otherwise
the mapper starts with all local minima.

Starting at an interval B of score b, repeatedly improve one endpoint,
minimizing score and then width, until reaching a reciprocal interval M
of score c. A step from cost d to f can grow the interval at one end by
at most `d+f`, by the width bounds. Growth requires `f < d`, so
`d+f ≤ d²−f²`. Equal-score improvements only shrink the interval.
Summing gives `h(M,B) ≤ b²−c²`.

* **Missing competitor.** M either survives or is covered by a retained
  earlier interval W of score `a ≤ c`. Thus `h(W,B) ≤ b²−c²+a+c ≤ b²−a²+2a`.
  A spurious winner B and W cannot have the same score. In the equal-score
  case M is contained in B, so the earlier winner covering M would also
  cover B. The code checks nearby winners of different scores within this
  bound. This bound only triggers a check. It never suppresses a placement.
* **Join.** A legal reciprocal B can lose to an illegal extension across
  an artificial boundary of the concatenated index. The endpoint
  displacement between B and M is bounded in either direction by
  `b²−c²+b+c ≤ k²+k`, allowing for the difference in widths. Apply the
  same bound to the first illegal extension and M. M must cross the join
  or be within that distance of it. Vanilla records raw hits in that zone
  and verification windows split at joins. It pads these regions by
  `k²+k`, merges overlaps per strand, and recomputes shortest optima per
  end by semi-global edit distance, resetting at every contig boundary.
  The ordinary endpoint and suppression rules still apply. RLC lacks
  random access to the text and conservatively retries when a hit is
  near a join.

For the first check, suppose W extends more than `a+b` to the right of B.
To invalidate B, look for a rightward improvement, either shortening B at
its start or extending it at its end. If neither exists, the best start at
B's end and the best end at B's start both lie to the left or stay put.
The best-coordinate functions are nondecreasing. To see this, two optimal
paths for nested spans cross in the edit grid. Swapping their tails gives
the Monge inequality, and the shortest-width tie rule resolves equality
consistently. Alternating endpoint choices can then move only to the left.
M would end no later than B, and W could extend at most `a+c` beyond B,
a contradiction. The leftward check follows by reversal.

`mayImprove` runs banded edit distance in the indicated direction. RLC
uses the matched strings and a lower bound for any unavailable extension.
If an improvement cannot be ruled out, the mapper retries this read once
with all local minima. These arguments assume the underlying search reaches
the relevant optima and the verification windows contain the intended
alignments. They do not prove completeness of every search implementation.

## Checking results

`MapperIO.check_edit_all` in [the integration tests](../tests/test_io.py)
scores every nonempty span on short reference sequences by scalar dynamic
programming. It applies the definition directly, compares complete sets
including secondary placements at successive limits, and replays the
reported CIGARs against the read and reference. The tests exercise different
partitioning, naive search, in-text verification settings and contig joins.
The same tests can run against an RLC build with CIGARs enabled.
