# Contributing

Use the conventions of PartialFlagVarieties.jl: two-space indentation,
JuliaFormatter's Blue style, focused source files, docstrings on public and
private functions and types, and exact mathematical regression tests.

## Structure

Start with the [source map](docs/src/internals.md) and the explicit imports
and exports in `src/GromovWittenFlags.jl`. Only public APIs of
PartialFlagVarieties and Semisimple are imported. Keep curve classes and
first Chern coordinates in the same compact marked-node order.

The production tree search spends the remaining curve budget in
`BudgetColorings.jl`. The unpruned coloring iterator under `test/support` is an
independent reference. Keep both paths in the orbit tests and benchmark.
Exact and certified branch computations share the recurrence in
`BranchLocalization.jl`. Check either against explicit tree sums on small
examples. Changes to `Monodromy.jl` should exercise both resonant and apparent
singularities and the operator fixtures under `test/data`.

Use ordinary Julia dispatch and concrete arithmetic buffers. Put recursive
search state in explicit worker arguments; avoid recursive local functions or
captured variables that are reassigned elsewhere in the enclosing scope.
Use `!` for helpers that overwrite caller-owned workspaces, and document the
buffers and return value. A memoized reader must identify its cache effects.
Keep deliberate heterogeneous storage at a documented boundary, such as the
variety cache or TOML reporting, and explain why it is needed there.

## Tests and documentation

Run `julia --project=. -e 'using Pkg; Pkg.test()'` before submitting a change.
Tests should include independently known mathematical answers, input guards,
and symmetry multiplicities. Avoid comparisons solely against the Python port.
The default suite includes the six smaller fourfold matrices and Küchle checks
through degree three. Manual CI dispatch also checks the degree-five matrices.
To reproduce the additional worker, checkpoint and fourfold checks together, run

```sh
GWFLAGS_PARALLEL_TESTS=true GWFLAGS_EXTENDED_TESTS=true \
  julia --project=. -e 'using Pkg; Pkg.test(; julia_args=["--check-bounds=yes"])'
```

Build the strict Documenter manual using the commands in the README.
Documenter checks every docstring, including the private reference.
The suite also checks that private functions and types have documentation.
Explain mathematical signs, symmetry factors, borrowed buffers, and pruning
conditions inline where they are used. Examples must execute.
Docstrings should identify return types and index conventions where ambiguous.
Public examples belong in executable doctest blocks. Private contracts should
state preconditions and storage lifetimes rather than repeat the function name.
For a mutating helper, distinguish its returned value from the buffers it fills.
Mathematical regressions should compare exact objects and coefficients; keep
text rendering assertions in focused display tests.
Changes to curve or basis conventions require an explicit migration note.

Run `julia --project=. benchmark/benchmarks.jl` to compare warmed timings and
allocations. See [benchmark/README.md](benchmark/README.md) for the workloads
and measurement method. Preserve exact output checks when optimizing a sum;
two implementations of the same recurrence are weaker evidence than a small
brute-force oracle or an independently known invariant.

## Formatting

`julia devtools/format.jl` formats source, tests, examples, and developer tools.
`julia devtools/format.jl --check` checks without changing files.
The formatter version is pinned in that script; local checks and CI use it.

Benchmark scripts define their tools in dedicated modules and run only through
their CLI guards. The GKMtools comparison has its own environment and tests;
see [its instructions](benchmark/gkmtools/README.md). External comparison
dependencies must not enter the production package or its ordinary test suite.

## Mathematical review

Parts of this implementation were developed with language-model assistance.
Human review is essential before merging mathematical changes. Preserve source
provenance and third-party notices. A dimension check and agreement at two
torus points provide useful checks, but do not replace review of the formulas.
