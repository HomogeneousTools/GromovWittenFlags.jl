# Performance measurements

For the complete certified computation and cross-process checkpoint replay,
see [the Peskine reproducibility milestone](peskine/README.md).

For the twenty-case exact matrix validation, local speedups, and archived
references, see [the matrix optimization study](matrix-optimization/README.md).

For cross-library Fano fourfold measurements, see the isolated
[GKMtools comparison](gkmtools/RESULTS.md) and its
[reproduction instructions](gkmtools/README.md).

For complete local comparisons against an archived HPC numerical engine, see
[the HPC comparison protocol](HPC_COMPARISON.md). Case inputs and scientific
outputs can be kept privately in the ignored `benchmark/hpc-local/` directory.

Run from the package checkout:

```sh
julia --project=. benchmark/benchmarks.jl
GWFLAGS_BENCH_SAMPLES=7 julia --project=. benchmark/benchmarks.jl
```

The script warms each workload once, then reports the median elapsed time
and median allocated bytes from an odd number of samples (three by default).
It runs a full garbage collection before each sample. Compilation is excluded;
the first process invocation can still spend time precompiling dependencies.
Use the same Julia version, dependency manifest, and otherwise idle machine
for comparisons. These measurements describe the selected workloads; they
are not promises about larger curve degrees or other targets.

The script defines a `GromovWittenBenchmarks` module and runs through a CLI guard,
so it can also be included without starting a benchmark. Each sample must equal
its warm reference; those comparisons are outside timing. The `degree search`
and `curve search` workloads isolate recursive enumeration from localization,
using 20,000 and 10,000 repetitions respectively. They help identify Julia
closure and allocation regressions without relying on a complete quantum matrix.
The `budget coloring` workload exercises the production callback on all free
trees with two through eight vertices and the complete four-vertex graph of
projective three-space. A degree budget of seven admits all colorings. The
`reference coloring` workload uses the unpruned test iterator, including its
output copies. Both runs must agree on the count (94,070) and color checksum
(1,832,000). The depth sequences and flag data are prepared outside timing.

The reference iterator follow-up was measured against `28f53dd` on the same host and
dependency versions, with bounds checking enabled and five warmed samples.
Resetting subtree colors in place reduced median allocation from 22,030,320
to 14,879,600 bytes (32.5%) and median time from 0.005235 to 0.004194 seconds.
This isolates enumeration; it does not measure the speed of a complete invariant.

## Review comparison

Measured on the same macOS host with Julia 1.13.0, sequentially, using three
warmed samples per workload. Both checkouts used the same installed dependency
versions. The baseline is the package immediately after extraction, before
the subsequent review. Times are seconds; allocations are bytes.
The dependency versions were PartialFlagVarieties 0.4.0, Semisimple 1.3.0,
StaticArrays 1.9.22, and Combinatorics 1.1.0.

| Workload | Before | After | Speedup | Before allocations | After allocations |
|:--|--:|--:|--:|--:|--:|
| Five-point degree-two invariant on the projective plane | 0.108921 | 0.000269 | 405.0× | 50,191,504 | 450,800 |
| Küchle c5 classical matrix | 0.313578 | 0.008272 | 37.9× | 457,711,224 | 18,537,976 |
| Küchle c5 matrix through curve degree two | 0.622733 | 0.219086 | 2.8× | 793,838,656 | 289,665,792 |
| Küchle c5 matrix through curve degree three | 4.546747 | 2.524987 | 1.8× | 4,558,133,848 | 2,004,059,240 |
| Quartic fourfold, full automatic degree list | 0.012153 | 0.004031 | 3.0× | 18,178,064 | 8,061,976 |
| K3-29 fourfold, full automatic degree list | 0.747074 | 0.202365 | 3.7× | 1,286,165,736 | 310,862,664 |

The conic workload benefits most from factoring labeled mark placements into
vertex sums. Shared classical restrictions, incremental row selection, and
reused LU factorizations account for the classical improvement. Covered-edge
and vertex caches, normalized Euler factors, and shared pair sums reduce the
positive-degree work. Balanced streaming sums limit intermediate denominators.
All calculations still use exact `Rational{BigInt}`
arithmetic and compare the full result at two torus points.

The test suite verifies the known outputs for these geometries. Independent
small subword and marked-orbit enumerations check the optimized kernels.
The script is intentionally dependency-free beyond the package dependencies;
for detailed profiling, wrap individual workloads in Julia's profiler.

## Exact graph sums

Run `julia --project=. benchmark/exact_sums.jl` to compare Julia's `sum`, a
left-to-right running total and the streaming balanced accumulator. The script
first collects the nonzero terms of the degree-three Küchle c5 invariant with
two copies of the first codimension-three Schubert class at torus seed zero.
Collection and conversion are outside the timed region. The three totals
must agree exactly in both arithmetic backends.

For 41,570 terms on an Apple M4 with Julia 1.13.0 and Nemo 0.54.2, medians of
three warmed runs were as follows.

| Scalar | Method | Time (ms) | Julia allocated bytes |
|---|---|---:|---:|
| Nemo QQ | sum | 53.2 | 1,369,992 |
| Nemo QQ | running | 62.7 | 1,335,528 |
| Nemo QQ | balanced | 53.1 | 1,333,336 |
| Rational{BigInt} | sum | 53.6 | 21,143,216 |
| Rational{BigInt} | running | 62.4 | 28,436,720 |
| Rational{BigInt} | balanced | 52.7 | 15,899,168 |

The balanced accumulator takes about the same time as summing a materialized
array here. Production callbacks can feed it one term at a time, keeping only
logarithmically many partial sums. The allocation counts exclude storage for
the collected inputs and do not measure FLINT's native heap.

## Version 1.0.0 allocation comparison

The following measurements compare the original public source (`30607dc`)
with the 1.0.0 candidate (`e16d8e5`) on an Apple M4 with Julia 1.13.0,
Nemo 0.54.2, PartialFlagVarieties 0.4.0 and Semisimple 1.3.0. Each revision
ran in a separate module in the same process, with one Julia thread and one
BLAS thread. Both used the same target objects and dependency versions.

| Call to `small_quantum_multiplication` | Original bytes | Candidate bytes | Reduction |
|---|---:|---:|---:|
| Küchle c5, degree zero | 18,463,384 | 18,213,744 | 1.35% |
| Küchle c5, degrees zero through three | 260,454,040 | 252,159,024 | 3.18% |
| Fourfold linear section of `Gr(4, 9)`, degree zero | 206,798,160 | 204,796,776 | 0.97% |

Use the c5 model from `benchmarks.jl` and, for the last row,
`zero_locus(16 * line_bundle(Gr(4, 9), 1))`. Pass `betas=[[0]]` for degree
zero and `betas=[[0], [1], [2], [3]]` for the second row. Warm each call
once and alternate the revisions for five samples, running `GC.gc()` before
each call. The table gives median `@timed` allocated bytes. Every sample
matched the original Novikov coefficients, metric, grading and ordered basis
words. The measurements cover Julia allocations across the entire call.
They exclude native FLINT storage and do not measure peak memory or runtime.
