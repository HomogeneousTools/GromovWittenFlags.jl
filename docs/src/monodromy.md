# Local monodromy

Start with a supplied scalar differential equation in the Euler derivative
`D = t*d/dt`. Row `m+1` contains the coefficients of the polynomial multiplying
`D^m`, starting at the constant term. Use integers or finite rationals.
A vector of univariate polynomials over `Nemo.QQ` also works.

The functions below analyze this equation directly. Whether it annihilates
a particular period, and whether it has minimal order, are separate questions.
The implementation requires regular singularities and rational local exponents.

```@meta
DocTestSetup = quote
  using GromovWittenFlags
end
```

## Detecting logarithms

Compare `D² - D` and `D² - D - t` at zero. Both have indicial roots 0 and 1.
Their difference is an integer, so these roots alone leave the Jordan type
undetermined. The resonant Frobenius equations distinguish the two cases.

```jldoctest
julia> ordinary = local_monodromy([[0], [-1], [1]]);

julia> logarithmic = local_monodromy([[0, -1], [-1], [1]]);

julia> ordinary.exponents == logarithmic.exponents == [0, 1]
true

julia> only(ordinary.blocks).sizes == [1, 1] && ordinary.apparent
true

julia> only(logarithmic.blocks).sizes == [2] && logarithmic.ramification == 1
true

julia> Matrix(log_monodromy_matrix(logarithmic)) == [0 1; 0 0]
true
```

The matrix `B` returned by [`log_monodromy_matrix`](@ref) is a normalized
logarithm. The actual monodromy is conjugate to `exp(2πim * B)`. Each
calculation chooses its own local basis. Multiplying these representatives
does not give a global continuation matrix.

## From local data to ramification

For `D - 1/2` the local monodromy acts by minus one at zero and infinity.
Each point contributes one to the ramification, even though its nilpotent
logarithm vanishes.

```jldoctest
julia> data = ramification_data([[-1//2], [1]]);

julia> all(p -> p.fixed_dimension == 0, data.local_data)
true

julia> (data.order, data.ramification, ramification_defect(data))
(1, 2, 0)
```

[`ramification_data`](@ref) visits zero, the nonzero roots of the leading
coefficient after removing common factors, and infinity. A finite irreducible
locus represents all its conjugate roots. Its `ramification` is per root,
so the total uses the weight `degree`. The defect subtracts twice the order
from this total. Interpreting zero defect as minimal ramification requires
a nontrivial irreducible local system.

For the conventions and reference operators see
[Coates, Galkin, Kasprzyk and Strangeway, §9 and Appendix B](https://arxiv.org/abs/1406.4891).
