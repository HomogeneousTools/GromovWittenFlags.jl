# Implementation

The package separates root and Schubert data, bundle weights, free trees and
their symmetries, scalar localization, shared pair blocks, and quantum algebra.
It imports public APIs from PartialFlagVarieties rather than copying geometry
or extending its module at runtime.

The localization formulas come from the root-theoretic construction in
[arXiv:2609.21914v2](https://arxiv.org/abs/2609.21914v2).
Schubert restrictions use a cached automaton for
[Billey's reduced-subword formula (1999), Theorem 4, equation (5.3)](https://doi.org/10.1215/S0012-7094-99-09606-0).
Decorated trees enumerate fixed loci; automorphism and cover factors are
included. Quantum blocks sum labeled mark placements on unmarked trees using
orbit–stabilizer, sharing graph enumeration between insertion pairs and the
two exact torus evaluations. Sparse-support pairs use rooted trees instead.
Covered-edge and low-valence vertex factors are cached locally. Endpoint Euler
factors are combined at the vertices before multiplication, reducing the size
of intermediate exact fractions. Synchronous callbacks reuse graph buffers.
Balanced streaming sums limit the sizes of intermediate rational denominators
without changing the exact arithmetic.

For each finite degree list, exact linear algebra reduces the ambient metric
and raises an index of the divisor pairing using one reusable LU factorization.
The divisor axiom reduces
positive-degree first-Chern insertions to two-point blocks.
The [Internals](@ref) guide explains signs, symmetry factors, storage ownership
and pole handling, with links to the private reference.

The default tests check classical and enumerative values, complete matrices
for small targets, non-simply-laced roots, products, bundle twists, input
validation, exact algebra, and exhaustive small-tree coloring orbits.
The six smaller paper fourfold matrices and Küchle matrices through degree three run
by default. `GWFLAGS_EXTENDED_TESTS=true` adds the full degree-five Küchle
c5 and b8 fixtures. These are regression data; they complement the independent
small enumerative checks.

The upstream gwflags copyright and permission notice and the GKMtools MIT
notice are retained alongside this package's MIT license. `THIRD_PARTY_NOTICES.md`
identifies the adapted components, and `licenses/gwflags-LICENSE` preserves the
upstream license unchanged. `PROVENANCE.md` records the original authors,
translation history, Julia source commit, exact-arithmetic patch, and snapshot
checksum. Historical reproducibility snapshots are preserved.

## Modular layer

`ModularQuantum.jl` evaluates the branch recurrences once over the downward
closure of all curve classes that need localization. All insertion sources share the
mark-free channel. Arithmetic uses Montgomery residues modulo primes just
below `2^62`, with 128-bit lazy accumulation. Torus-independent geometry is
extracted into plain integer arrays, so these kernels are compiled once.
Each run uses another torus point and prime; rationals reconstructed from the
earlier runs must reproduce every residue of the next run. Exact assembly
then reuses the ordinary path.

`Associativity.jl` finds the other classes. Quantum multiplications by two
divisors commute, which gives linear equations for the two-point invariants of
a curve class in terms of smaller classes, as in the first reconstruction
theorem of Kontsevich and Manin
([MR1291244](https://mathscinet.ams.org/mathscinet/relay-station?mr=1291244)).
A class is left out of the localization only if the matrix of these equations
has full column rank, so that the invariants are the unique solution. The
equations are derived at [`GromovWittenFlags._associativity_system`](@ref).

## Branch and certified layers

`BranchLocalization.jl` replaces tree enumeration by coefficient recurrences
for rooted branches, sharing marked-source series and covered-edge exponentials.
`CertifiedArithmetic.jl` supplies checked finite fields and fixed-size integer
magnitude bounds. `CertifiedDenominators.jl` derives formal Gauss bounds from
the original graph factors, with a guarded sharper strategy and a coarse fallback.
`CertifiedLocalization.jl` owns process-local geometry, bounded worker scheduling,
CRT uniqueness and atomic checkpoint records. Ordinary rational localization
remains the default.

`ClassicalIntegration.jl` exposes characteristic and Schubert integration on
flags, while `CyclicAlgebra.jl` checks the finite algebra reconstructed from a
cyclic unit. Neither utility asserts geometric Hodge-atom hypotheses.
The experimental certified API is documented in [Certified computation](@ref).
