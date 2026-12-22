# PR 15 Linux benchmarks

The [pan-genome and RLC report](https://github.com/biointec/columba/pull/15#issuecomment-7952258784) and [human data and correctness report](https://github.com/biointec/columba/pull/15#issuecomment-7953417625) give the full results and analysis. The pinned revisions are main after #18 (`c2f17fc`), the PR before the last scheduling change (`81e4a02`, old), and the measured PR head (`86ed4e5`, head).

On a shared dual-socket EPYC 9755 running native RHEL 9.9, GCC 13.3 Release, 64 allocated CPUs and 177.5 GiB RAM, 1,209 timed runs in 161 configurations matched their main output. At 18 threads and 95% identity, ordered output on one million SRR19479103 reads gave these medians.

| Reference subset | Main | Head | Ratio | Peak MiB main / head |
|---|---:|---:|---:|---:|
| 1,024 mixed bacterial records, Vanilla 64 | 23.922 s | 12.153 s | 1.97× | 21,294 / 19,932 |
| 256 E. coli records, RLC 64 with CIGARs | 22.886 s | 9.286 s | 2.46× | 2,211 / 2,333 |

These rows use different references. With reads preloaded and batches fixed at 64, the ratios were 1.22× and 1.02× respectively. The end-to-end gains include scheduling, index loading and output effects.

## Results and exclusions

* [runs.csv](results/runs.csv) gives individual process measurements and normalized SAM digests. Wall time includes startup through shutdown. Worker time includes queue waits. Hashing and sorting are untimed. Each HLA two-file run sums times and counts and takes the larger peak RSS.
* [medians.csv](results/medians.csv) summarizes included runs by configuration and revision. The ratio divides the main median by the build median. Two builds alternate order. Three builds rotate order.
* [preloaded.csv](results/preloaded.csv) records the separate in-memory harness. Occurrence counts include output records for unmapped reads. Only the normal executable produces the SAM used for regression checks.

**Exact paired-end primary selections can change.** On 100,000 GRCh38 pairs with default inference at 100%, the primary and secondary placements swapped for one pair at 18 threads ordered and three pairs at six threads default. Both placements remained present. One primary switched from chromosome 21 to GL000220.1. These configurations have status `mismatch`. The one-thread ordered configuration has status `diagnostic_mismatch` because its timed outputs agreed but a separate repeat differed. All three are excluded from the medians. Main also exceeded the 105 s pilot limit on 20 PacBio seeds at 75% and 80%. No speedup was calculated for these pilots.

## Reproduction

Use a fresh scratch directory with ample local space and Bash, Python 3.9+, GNU time, taskset, GNU sort, CMake, GCC, zlib and SDSL. Set `SRC` to an absolute path to the Git checkout with all three commits. Copy the scripts and harness into scratch. Avoid running inside the source checkout. The build script creates detached worktrees and the preparation script creates large local indexes.

```bash
cp "$SRC"/further_info/result_reproduction/pr15/*.{sh,py,cpp} .
bash rebuild.sh
```

Supply the following inputs before running `bash prepare.sh`. It also downloads the pinned OptiType references and example reads. Reuse an index across revisions because Vanilla can substitute ambiguous bases differently on rebuild.

* [Zenodo 15807693](https://zenodo.org/records/15807693) supplies `6k_bacterial_concat.fasta.gz`, `bact_reads.fastq.gz`, `hs.grch38.fa.gz` and the unpacked `sample1M.fastq` and `sample1M_2.fastq`.
* [Chr19 example](https://zenodo.org/records/15090246) supplies the unpacked `reference_files` and `read_files` directories.
* [Columba v1.0](https://github.com/biointec/columba/releases/tag/v1.0) supplies `sampled_illumina_reads.fastq` and `sampled_pacbio_seeds.fastq`.

Run one job at a time. Each spec is flavor/input/threads/output. The flavors are Vanilla 32 (`v`), Vanilla 64 (`l`), RLC 64 with CIGARs (`r`) and default RLC 64 (`z`). R means ordered and D means default. A numeric suffix after the dot specifies minimum identity. See `measure.py` for the file and option mapping. Use the n column in the medians for the number of rounds. CPU sets default to the first allowed CPUs. Set `CPUS1`, `CPUS6`, `CPUS18` to override. The original sets were 105, 105–110 and 105–120 plus 125–126.

```bash
bash prepare.sh
python3 measure.py 3 main,head l/b1024m.95/18/R r/ec256m.95/18/R
python3 measure.py 3 main,old,head v/pac1.88/18/R
python3 mkcore.py lmain lhead rmain rhead vmain vhead
python3 preload.py 3 l/b1024m.95/18 r/ec256m.95/18 v/chr.94/18 v/chr.92/18
```

The runner writes JSON and logs in `res/` and stops on a mismatch. Ordered SAM is compared directly, default output after sorting with duplicates retained. Only the command-specific `@PG` line is excluded. Use a fresh results directory for each repeat experiment. The separate harness uses Unix Makefiles build metadata and writes `preloaded/`.

## Reproduce the primary swap

```bash
for build in vmain vhead; do
  "$build/columba" -r vhg -s 4 -f h100.fq -F h100b.fq -I 100 -t 18 -R -v -o "$build.sam"
done
python3 pairdiff.py vhg vmain.sam vhead.sam
```

Repeat with six threads and omit `-R` for the other case. Results depend on scheduling. The exact-pair checker compares differing records against the indexed text and checks equality of placements when the secondary bit and sequence/quality fields are ignored. The 18-thread example was SRR9091899.31286363 with fragment lengths 729 and 234. Both builds agreed with fixed parameters `-nI -O fr -N 0 -X 1043` in the diagnostic run.

## Independent checks

Install edlib 1.3.9 for Python. Run without Python optimization so assertions are active. The two exhaustive checks cache distances in `distances` and `pacdist`. Use a fresh directory when inputs change.

```bash
for f in v r; do
  opts=(-s 4)
  if [[ "$f" == r ]]; then opts=(-aC); fi
  for i in 95 98; do
    "${f}head/columba" -r "${f}tiny" "${opts[@]}" -f bact.fq -t 6 -I "$i" -R -o "$f$i.sam"
  done
  "${f}head/columba" -r "${f}ec256" "${opts[@]}" -f val.fq -t 6 -I 95 -R -o "val$f.sam"
done
lhead/columba -r lec256 -s 4 -f val.fq -t 6 -I 95 -R -o vall.sam
lhead/columba -r lb1024 -s 4 -f val.fq -t 6 -I 95 -R -o valb.sam
python3 validate.py v l r b
python3 tinyoracle.py
for i in 75 80 90; do
  vhead/columba -r vhg -s 4 -f pac20.fq -t 18 -I "$i" -R -o "pilot${i}head.sam"
done
python3 pacoracle.py vhg pilot{75,80,90}head.sam
```

The FASTA checker verifies boundaries, CIGARs and distances on 1,000 reads, skipping distance checks over ambiguous source bases. The exhaustive checks compare best distances on both strands. They do not prove enumeration of all ties.
