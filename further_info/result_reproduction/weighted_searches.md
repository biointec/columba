# Weighted search schemes

The [tables](../../src/weightedsearches.h) are precomputed. They affect the
default dynamic Columba strategy for single-end Vanilla edit mapping with
dynamic partitioning and an in-text switch point of four. Other strategies
and the identity and edit-distance limits are unchanged.

| Mode | Budgets | When to use the new table |
|---|---|---|
| ALL | 10 through 13 | Every partition at these budgets |
| BEST, zero extra strata | 12 and 13 | Both end seeds have wider suffix-array intervals than the mean interior interval |

BEST usually finishes at a small budget. Reads that reach the largest
budgets have different seed frequencies from an ordinary sample. Applying
the ALL tables unconditionally in BEST increased work on the evaluation
data. The BEST rule uses only widths already computed by the partitioner.
Each selected table competes with its reflection using the usual
critical-part rule. Ties in the end-versus-interior comparison keep the
existing BEST table.

## Design

For a fixed partition, a candidate search has an order of parts and
cumulative lower and upper error bounds. Measure each candidate on the
same training strands. Count index nodes N and positions entering in-text
verification V, excluding shared partition work. The score is N + 6V.
The factor six rounds the fitted ratio of verification to node costs
(5.93) in a two-term fit to mapping-thread CPU time over 42 chromosome 19
configurations. These are effective costs for that calibration. The ratio
depends on the workloads and switch points in the fit.

The offline optimization selects connected searches starting with an
exact part. For each nonnegative distribution of at most k errors over
k+1 parts, at least one selected search must contain every cumulative
error count within its bounds. The solver minimizes the sum of measured
search costs subject to those constraints. Exhaustive enumeration after
a solve supplies missing constraints until no counterexamples remain.

* For ALL, the candidate pool included existing tables, their reflections
  and variations of the orders and bounds. A held-out sample determined
  whether to use the optimized table alone or with its reflection.
  All four selected tables use both orientations.
* For BEST, a single replacement pair failed to improve on the existing
  pair in the tested pools. The two additional tables were optimized on
  strands matching the end-width condition. The model chose one search
  per exact starting part and accounted for the orientation chosen on
  each strand using the critical part of the resulting table.

Optimality applies only to the measured objective and candidate pool.
The mapper needs no solver. The compiled tables are the inputs to the
following checks. This procedure reproduces their evaluation and does
not regenerate the candidate pools or retrain the model.

## Reproduce the comparison

Build both revisions in Release mode with 32-bit Vanilla positions.
Run the [correctness tests](../../tests/README.md) with BUILD_TESTING enabled.
The weightedsearches test enumerates every error distribution for each
forward table and checks that the other orientation reverses part indices
without changing bounds. It also checks the strict threshold used by BEST.

For ALL use the [chr19 example](https://zenodo.org/records/15090246)
indexed in HG00096.1.19, HG00097.1.19 order. The held-out sample starts
at R1 record 67,001. For BEST use [GRCh38 and sample1M.fastq](https://zenodo.org/records/15807693),
records 410,001 through 470,000. These record ranges are one-based and
inclusive. Training, validation and evaluation used different records
from the same samples. Validation on other samples is still needed.

Set CHR_READS and GENOME_READS to the respective uncompressed FASTQ paths,
CHR_INDEX and GENOME_INDEX to the index prefixes, and MAPPER to each
executable in turn. Use a separate output directory per build.

```bash
for pair in 10:6000 11:4000 12:3200 13:2000; do
    k=${pair%:*}
    count=${pair#*:}
    sed -n "268001,$((268000 + 4 * count))p" "$CHR_READS" > "all-$k.fq"
    "$MAPPER" -r "$CHR_INDEX" -f "all-$k.fq" -a all -e "$k" \
        -i 4 -t 16 -v -R -o "all-$k.sam"
done

sed -n '1640001,1880000p' "$GENOME_READS" > best.fq
for identity in 92 91; do
    "$MAPPER" -r "$GENOME_INDEX" -f best.fq -a best -I "$identity" \
        -x 0 -i 4 -t 16 -v -R -o "best-$identity.sam"
done
```

Compare ordered SAM files after excluding the command-specific @PG line.
Record total nodes and verification starts from verbose output. These
whole-run counters include work shared by all choices. Measure mapping
time separately from index loading, alternate build order across rounds,
and run one mapper at a time on the same cores. Preserve the same
partition weights in the two builds. A custom scheme directory may use
different weights from the built-in BEST strategy.
