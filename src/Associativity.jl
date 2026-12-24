"""
    _ModularSpan(width)

Gauss–Jordan elimination of vectors of length `width` that arrive one by one.
Column `s` of `rows` is a reduced combination of the vectors kept so far: it
is one at `pivots[s]` and zero at the other pivots. Its entries below `width`
are the coefficients of the combination.
"""
struct _ModularSpan
  width::Int
  rows::Matrix{UInt64}
  pivots::Vector{Int}
end

_ModularSpan(width::Int) = _ModularSpan(width, zeros(UInt64, 2width, width), Int[])

"""Whether the kept vectors are a basis."""
_isfull(span::_ModularSpan) = length(span.pivots) == span.width

"""Keep `vector` if it is independent of the kept vectors; return whether it was."""
function _keep_independent!(span::_ModularSpan, modulus::_Modulus, vector)
  _isfull(span) && return false
  width, rows, pivots = span.width, span.rows, span.pivots
  count = length(pivots)
  reduced = zeros(UInt64, 2width)
  copyto!(reduced, 1, vector, 1, width)
  reduced[width + count + 1] = modulus.one
  # The kept rows vanish at one another's pivots, so every factor is an entry
  # of the original vector.
  @inbounds for s in 1:count
    factor = vector[pivots[s]]
    iszero(factor) && continue
    for t in 1:(width + count)
      reduced[t] = _msub(modulus, reduced[t], _mmul(modulus, factor, rows[t, s]))
    end
  end
  pivot = findfirst(!iszero, @view reduced[1:width])
  pivot === nothing && return false
  scale = _minv(modulus, reduced[pivot])
  reduced .= _mmul.(Ref(modulus), scale, reduced)
  @inbounds for s in 1:count
    factor = rows[pivot, s]
    iszero(factor) && continue
    for t in 1:(width + count + 1)
      rows[t, s] = _msub(modulus, rows[t, s], _mmul(modulus, factor, reduced[t]))
    end
  end
  rows[:, count + 1] = reduced
  push!(pivots, pivot)
  true
end

"""Inverse of the matrix whose rows are the kept vectors of a full span."""
function _span_inverse(span::_ModularSpan)
  inverse = Matrix{UInt64}(undef, span.width, span.width)
  for (s, pivot) in enumerate(span.pivots), t in 1:(span.width)
    inverse[pivot, t] = span.rows[span.width + t, s]
  end
  inverse
end

"""
    _ModularClassical

Classical cohomology of the target modulo one prime, on the chosen basis
sorted by codimension: `ranges[c + 1]` are the basis elements of codimension
`c`. `inverse` is the inverse of the pairing. Column `b` of `divisors[k]` holds
the coordinates of the product of the `k`th Schubert divisor and element `b`.
"""
struct _ModularClassical
  codimensions::Vector{Int}
  ranges::Vector{UnitRange{Int}}
  inverse::Matrix{UInt64}
  divisors::Vector{Matrix{UInt64}}
end

"""Basis elements of a codimension; an empty range outside `0:dim`."""
_codimension_range(classical::_ModularClassical, codimension) =
  0 <= codimension < length(classical.ranges) ? classical.ranges[codimension + 1] : (1:0)

"""Integrate the divisors against the basis and raise an index with the metric."""
function _modular_products(modulus::_Modulus, geometry::_ModularGeometry,
  evaluation::_ModularEvaluation, metric, selected, dim)
  codimensions = geometry.codimensions[geometry.active[selected]]
  n = length(selected)
  span = _ModularSpan(n)
  for i in 1:n
    _keep_independent!(span, modulus, metric[selected[i], selected]) ||
      error("the chosen basis has a singular pairing")
  end
  inverse = _span_inverse(span)
  ranges = [searchsorted(codimensions, c) for c in 0:dim]
  classical = _ModularClassical(codimensions, ranges, inverse, Matrix{UInt64}[])
  for (_, column) in geometry.divisors
    product = zeros(UInt64, n, n)
    for a in 1:n, b in _codimension_range(classical, dim - 1 - codimensions[a])
      total = zero(UInt128)
      for i in 1:(geometry.colors)
        value = _mmul(modulus, evaluation.table[i, selected[a]],
          evaluation.table[i, selected[b]])
        density = _mmul(modulus, evaluation.inverse_euler[i], evaluation.table[i, column])
        total = _macc(modulus, total, widemul(value, density))
      end
      value = _redc(modulus, total)
      # Only the dual codimension pairs with `a`.
      for row in _codimension_range(classical, dim - codimensions[a])
        product[row, b] = _madd(
          modulus, product[row, b], _mmul(modulus, inverse[row, a], value)
        )
      end
    end
    push!(classical.divisors, product)
  end
  classical
end

"""
    _AssociativitySystem

A nonsingular system of commutator equations for the two-point invariants of
one curve class; see [`GromovWittenFlags._associativity_system`](@ref).
Equation `(l, a, b)` evaluates the commutator for the divisors `divisor` and
`l` on the basis elements `a` and `b`. `inverse` solves for `unknowns`.
"""
struct _AssociativitySystem
  divisor::Int
  equations::Vector{NTuple{3,Int}}
  unknowns::Vector{NTuple{2,Int}}
  inverse::Matrix{UInt64}
end

"""Larger systems are not attempted: elimination is cubic in the unknowns."""
const _MAX_ASSOCIATIVITY_UNKNOWNS = 64

"""
    _associativity_system(modulus, classical, beta, unknowns)

Equations that determine the two-point invariants of the class `beta` from
those of smaller classes, or `nothing` if there are not enough.

Let `E` be the convex bundle on the flag variety `X`, zero if the target is `X`
itself, and `H` the cohomology of `X` modulo the radical of the pairing
`(a, b) = ∫ a b e(E)`. Convexity means that `E` has nonnegative degrees on every
rational curve. So `E_β`, with fibers `H⁰(C, f^*E)`, is a vector bundle on the
space of stable maps with three marks, and evaluation at the third mark is a
surjection `E_β → ev₃^*E` with a vector bundle `E′_β` as kernel. The product

    a • b = Σ_β q^β (ev₃)_*(ev₁^*a ev₂^*b e(E′_β))

on the cohomology of `X` is the nonequivariant limit of the twisted quantum
product, hence associative and commutative, and `e(E_β) = e(E′_β) ev₃^*e(E)`
gives `(a • b, c) = Σ_β q^β ⟨a, b, c⟩_β`. This is symmetric, so the radical is an
ideal and `•` descends to `H`.

Let `N_β` be the operator on `H` with `(N_β a, b) = ⟨a, b⟩_β`. By the divisor
equation the Schubert divisors act by `D_k • = D_k + Σ_β β_k q^β N_β`. These
operators commute. In degree `β` this says that, for `D = β_k D_l - β_l D_k`,

    [N_β, D] = -Σ β′_k β″_l [N_β′, N_β″],

summed over `β = β′ + β″` with both parts nonzero. All operators here are
self-adjoint, so pairing with `a` and `b` gives

    ⟨D a, b⟩_β - ⟨a, D b⟩_β = Σ (β″_k β′_l - β′_k β″_l) ⟨N_β″ a, b⟩_β′.

The unknowns are the invariants of `beta` that the grading allows. Those with
the unit class vanish. The true invariants solve these equations. If the matrix
of the left hand sides has full column rank they are the only solution, and
full rank modulo a prime implies full rank over the rationals. No assumption on
`beta` or on generation by divisors is needed.
"""
function _associativity_system(modulus::_Modulus, classical::_ModularClassical, beta,
  unknowns)
  k = findfirst(!iszero, beta)
  (k === nothing || length(beta) == 1) && return nothing
  length(unknowns) <= _MAX_ASSOCIATIVITY_UNKNOWNS || return nothing
  codimensions, divisors = classical.codimensions, classical.divisors
  # Invariants of divisors occur for small anticanonical degree. Localization
  # is cheap there, and these systems are large.
  any(pair -> minimum(i -> codimensions[i], pair) <= 1, unknowns) && return nothing
  n, width = length(codimensions), length(unknowns)
  index = zeros(Int, n, n)
  for (u, (i, j)) in enumerate(unknowns)
    index[i, j] = index[j, i] = u
  end
  required = isempty(unknowns) ? 0 : sum(i -> codimensions[i], first(unknowns))
  span = _ModularSpan(width)
  equations = NTuple{3,Int}[]
  row = Vector{UInt64}(undef, width)
  beta_k = _mto(modulus, beta[k])
  # High codimensions have few classes, hence short equations.
  for a in n:-1:1, b in _codimension_range(classical, required - 1 - codimensions[a])
    # The equations are antisymmetric. Those with the unit involve divisors.
    b > a && codimensions[a] > 0 || continue
    for l in eachindex(beta)
      l == k && continue
      _isfull(span) && break
      beta_l = _mto(modulus, beta[l])
      coefficient(x, y) = _msub(modulus, _mmul(modulus, beta_k, divisors[l][x, y]),
        _mmul(modulus, beta_l, divisors[k][x, y]))
      fill!(row, zero(UInt64))
      for x in _codimension_range(classical, codimensions[a] + 1)
        row[index[x, b]] = _madd(modulus, row[index[x, b]], coefficient(x, a))
      end
      for x in _codimension_range(classical, codimensions[b] + 1)
        row[index[a, x]] = _msub(modulus, row[index[a, x]], coefficient(x, b))
      end
      _keep_independent!(span, modulus, row) && push!(equations, (l, a, b))
    end
  end
  _isfull(span) || return nothing
  _AssociativitySystem(k, equations, unknowns, _span_inverse(span))
end

"""
    _ModularTwoPoint

Two-point invariants of one curve class modulo a prime, as a symmetric matrix
on the basis, and the matrix of the operator `N_β` with column inputs.
"""
struct _ModularTwoPoint
  invariants::Matrix{UInt64}
  operator::Matrix{UInt64}
end

"""Arrange invariants, listed in the order of `pairs`, and raise an index."""
function _modular_two_point(modulus::_Modulus, classical::_ModularClassical, pairs, values)
  n = length(classical.codimensions)
  dim = length(classical.ranges) - 1
  invariants, operator = zeros(UInt64, n, n), zeros(UInt64, n, n)
  for ((i, j), value) in zip(pairs, values)
    invariants[i, j] = invariants[j, i] = value
    for (from, to) in (i == j ? ((i, j),) : ((i, j), (j, i)))
      for row in _codimension_range(classical, dim - classical.codimensions[to])
        operator[row, from] = _madd(
          modulus, operator[row, from], _mmul(modulus, classical.inverse[row, to], value)
        )
      end
    end
  end
  _ModularTwoPoint(invariants, operator)
end

"""
    _solve_associativity(modulus, classical, system, vectors, chern, splits, two_point)

Invariants of a curve class, in the order of `system.unknowns`. `splits` lists
its decompositions into two nonzero classes, as indices into `vectors`, `chern`
(the anticanonical degrees) and `two_point`. A class without an entry in
`two_point` has no invariants, by the grading.
"""
function _solve_associativity(modulus::_Modulus, classical::_ModularClassical,
  system::_AssociativitySystem, vectors, chern, splits,
  two_point::Dict{Int,_ModularTwoPoint})
  k = system.divisor
  totals = zeros(UInt128, length(system.equations))
  for (left, right) in splits
    haskey(two_point, left) && haskey(two_point, right) || continue
    invariants, operator = two_point[left].invariants, two_point[right].operator
    for (e, (l, a, b)) in enumerate(system.equations)
      factor = vectors[right][k] * vectors[left][l] - vectors[left][k] * vectors[right][l]
      iszero(factor) && continue
      total = zero(UInt128)
      # N_β lowers the codimension by c₁·β - 1.
      for x in _codimension_range(classical, classical.codimensions[a] + 1 - chern[right])
        total = _macc(modulus, total, widemul(operator[x, a], invariants[x, b]))
      end
      totals[e] = _macc(modulus, totals[e],
        widemul(_mto(modulus, factor), _redc(modulus, total)))
    end
  end
  right_hand_side = [_redc(modulus, total) for total in totals]
  map(axes(system.inverse, 1)) do u
    total = zero(UInt128)
    for (e, value) in enumerate(right_hand_side)
      total = _macc(modulus, total, widemul(system.inverse[u, e], value))
    end
    _redc(modulus, total)
  end
end
