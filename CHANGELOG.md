# Changelog

## 1.0.0 (unreleased)

The stable interface covers Schubert classes, primary invariants, the
ambient first Chern operator, exact Novikov arithmetic, classical integration,
cyclic algebra and analysis of supplied scalar differential operators.
The [manual](docs/src/index.md) describes the stability boundary.

### Added

- Exact local monodromy and ramification for regular-singular scalar operators
  with rational exponents ([#1](https://github.com/HomogeneousTools/GromovWittenFlags.jl/pull/1)).
  The suite checks all 35 Appendix B operators in
  [arXiv:1406.4891](https://arxiv.org/abs/1406.4891).
- Mixed integer and rational arithmetic, nonnegative powers, transpose and
  adjoint for Novikov polynomials. Matrix literals can mix coefficients
  with ordinary integer zeros.

- `algorithm=:modular` for `small_quantum_multiplication`: one branch
  recursion for all curve classes, machine-word arithmetic modulo 62-bit
  primes and rational reconstruction checked at an independent torus point.
  It recomputes all 2,211 quantum systems of the Fanobase zero-locus
  catalogue, in agreement with the published data; see `benchmark/catalogue`.
  In Picard rank at least two, most curve classes are not localized but solved
  for exactly from smaller ones by associativity.

### Changed

- Quantum assembly inverts the metric once instead of solving per curve class.
- The quantum entry points are no longer specialized on the root datum, so a
  new Dynkin type compiles less.
- Classical pairing matrices omit classes above the target dimension before
  reduction ([#14](https://github.com/HomogeneousTools/GromovWittenFlags.jl/pull/14)).
  Integration still visits every ambient fixed point. Nemo row reduction
  preserves the first independent restrictions in Schubert order.
- First Chern coordinates come from PartialFlagVarieties. Public curve
  coordinates, basis conventions and matrix orientation are unchanged.
- The production tree search counts stabilizers directly for unit covers.
  Branch arithmetic shares one implementation of the two-point sums.
- The package supports Nemo 0.54.2 and 0.56.2 within their respective
  minor release series.

### Upgrading from 0.1.0

- Return finite exact rational or integer values from classical integration
  callbacks. Floating-point and infinite values now raise `ArgumentError`.
- Pass worker, checkpoint, prime-budget and torus-seed overrides to
  `small_quantum_multiplication` only with `arithmetic=:certified`.
  Explicit seeds must be distinct integers in `0:31`. Exact poles require
  new seeds. A modular pole discards the affected prime evaluation.
- Certified arithmetic and its checkpoint format remain experimental.
  Regenerate checkpoints in a fresh directory after upgrading. To replay a
  previous computation, retain the original sources and Julia environment.

## 0.1.0

First public release of the standalone HomogeneousTools package, a **largely
automatic Julia port of [gwflags](https://github.com/leonardofcavenaghi/atomicdecompositions)**.
The translation and much of the subsequent development used language-model tools;
upstream authorship and MIT notices are preserved.

- Exact primary genus-zero flag and Euler-twisted invariants, and small
  quantum multiplication in the ambient quotient basis.
- Rooted-branch summation as an alternative to decorated-tree enumeration.
- `ConvexEulerTwist` for an actual convex bundle represented by its full
  graded Euler index, with explicit geometric hypotheses.
- An experimental certified branch backend: formal denominator bounds,
  integer magnitude bounds, adaptive CRT, parallel workers and source-bound
  atomic checkpoints.
- Public exact flag integration and cyclic algebra analysis utilities.
- Executable Peskine example and numerical benchmark, separate from the core.
- Preserved upstream provenance, licenses and language-model-assistance notice.

The initial public source is commit `30607dc`. Ordinary rational arithmetic
remains the default. Certified APIs and checkpoint schema
are experimental. Preserve the engine and environment with an archive;
prototype checkpoint identities change when the source or Julia runtime changes.

Primary spectral factors are algebraic output. Geometric Hodge-atom claims
require additional hypotheses and are not inferred by the package.
