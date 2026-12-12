# Getting started

## Installation

Use Julia 1.11 or later. To run the examples from this checkout, start
`julia --project=.` in the repository root and instantiate the environment once.

```julia
using Pkg
Pkg.instantiate()
```

To use the package in another project, activate that project and run

```julia
using Pkg
Pkg.add(url="https://github.com/HomogeneousTools/GromovWittenFlags.jl")
Pkg.add("PartialFlagVarieties")
```

The URL installs the default branch. For a specific checkout, replace the
first `Pkg.add` with `Pkg.develop(path="/path/to/GromovWittenFlags.jl")`.
Declare PartialFlagVarieties directly so scripts can import the geometry
constructors. No Python or SageMath installation is needed.

## Invariants and zero loci

Schubert basis elements come from the ambient flag variety. The following
computes the number of lines on a smooth cubic surface:

```@meta
DocTestSetup = quote
  using PartialFlagVarieties, GromovWittenFlags
end
```

```jldoctest
julia> X = projective_space(3);

julia> S = zero_locus(line_bundle(X, 3));

julia> gromov_witten_invariant(S, [], [1])
27//1

julia> expected_gromov_witten_degree(S, [1], 0)
0
```

The alternative form is
`gromov_witten_invariant(X, [], [1]; bundle=line_bundle(X, 3))`.

## Choosing insertions and curve coordinates

On the Grassmannian of two-planes in four-space, the marked node is 2.
The compact curve vector `[1]` and the padded vector `[0, 1, 0]` both
describe a line. To test the dimension axiom, compare the sum of the
insertion lengths with the expected degree.

```jldoctest
julia> G = Gr(2, 4);

julia> insertions = [schubert_class(G, (2,)), schubert_class(G, (1, 3, 2)), point_class(G)];

julia> sum(length, insertions) == expected_gromov_witten_degree(G, [1], 3)
true

julia> gromov_witten_invariant(G, insertions, [0, 1, 0])
1//1
```

## Quantum multiplication

```jldoctest
julia> X = projective_space(2);

julia> result = small_quantum_multiplication(X);

julia> evaluate.(result.matrix) == [0 0 3; 3 0 0; 0 3 0]
true

julia> evaluate(result.matrix[1, 3], [2])
6//1

julia> fano_curve_classes(X)
(3, [[0], [1]])
```

Columns are input basis elements and rows are output coefficients.
The `basis` field lists the corresponding ambient Schubert representatives;
`metric` is their intersection matrix and `grading` has diagonal entries
`codimension - dimension/2`.

Pass `betas=[[0], [1]]` to compute a specified finite set of curve classes.
Include the zero class to retain the classical term. Repeated classes are
deduplicated. Omitted classes contribute nothing to this truncation.

## Working with more than one variable

On a product of projective lines the two rulings have independent curve
variables. Use `Ref` to broadcast the same tuple of values over the whole
matrix. Setting both variables to zero keeps only the classical term.

```jldoctest
julia> X = product(projective_space(1), projective_space(1));

julia> result = small_quantum_multiplication(X; algorithm=:branches);

julia> classical = small_quantum_multiplication(X; betas=[[0, 0]]);

julia> evaluate.(result.matrix, Ref((0, 0))) == evaluate.(classical.matrix)
true

julia> evaluate.(result.matrix, Ref((1, 0))) != evaluate.(result.matrix, Ref((0, 1)))
true
```

The default tree enumerator and the branch recursion compute the same
invariants. For the arithmetic guarantees and checkpoint options of the
modular branch backend, see [Certified computation](@ref).
