"""
    _GWEvaluation{D,T}

One exact torus specialization for one target. Root values and Schubert
restrictions use scalar type `T`. The specialized fiber values and cover
splittings bind this evaluation to one defining bundle, so the Euler-factor
caches cannot be reused for another twist. The input weight vector is not retained.
All caches are local to the computation and require no global arithmetic state.

`vertex_euler[color]` is the tangent Euler class divided by the bundle Euler
class. Edge factors exclude endpoint Euler classes, which have been collected
at vertices according to their valence. This reduces large intermediate
numerators and denominators before summing localization contributions.
"""
struct _GWEvaluation{D,T}
  data::D
  point::Vector{T}
  root_values::Matrix{T}
  word_values::Vector{Vector{T}}
  fiber_values::Matrix{T}
  splittings::Matrix{Int}
  weight_coordinates::Matrix{Int}
  index_plans::Union{Nothing,Dict{Tuple{Int,Int},Vector{NTuple{3,Int}}}}
  vertex_euler::Vector{T}
  billey::Dict{Tuple{Int,Int},T}
  edge_factor::Dict{NTuple{3,Int},T}
  inverse_flags::Dict{NTuple{3,Int},NTuple{2,T}}
  vertex_factor::Dict{NTuple{5,Int},NTuple{2,T}}
end

"""
    _LocalizationPole()

Signal a singular exact torus specialization to the retry boundary.
Only explicit zero-denominator and nonfinite-result guards create this private
exception. Ordinary arithmetic exceptions must escape: a `DivideError` from
an unrelated computation is not evidence that choosing another torus point helps.
"""
struct _LocalizationPole <: Exception end

Base.showerror(io::IO, ::_LocalizationPole) =
  print(io, "singular exact torus specialization")

"""
    _divide_or_pole(numerator, denominator)

Divide exact scalars, treating a zero denominator as a localization pole.
Julia rational arithmetic permits `1//0`; an explicit check is therefore
necessary before division, rather than relying on a thrown arithmetic error.
"""
function _divide_or_pole(numerator, denominator)
  iszero(denominator) && throw(_LocalizationPole())
  numerator / denominator
end

"""Evaluate an integral root at small integral torus coordinates, checking overflow."""
function _root_value(coefficients, point)
  value = 0
  for i in eachindex(point)
    value = Base.Checked.checked_add(value,
      Base.Checked.checked_mul(coefficients[i], point[i]))
  end
  value
end

"""Return an owned pair of distinct integer seeds for explicit torus evaluations."""
function _torus_seeds(seeds)
  seeds isa Union{Tuple,AbstractVector} && length(seeds) == 2 &&
  all(s -> s isa Integer && 0 <= s < 32, seeds) && first(seeds) != last(seeds) ||
    throw(ArgumentError("choose two distinct integer torus seeds in 0:31"))
  collect(Int, seeds)
end

"""
    _torus_coordinates(rank, seed)

Deterministic integral torus coordinates for `seed` in `0:31`. A xorshift
sequence avoids the weight hyperplanes met by arithmetic progressions.
Seeds 0–15 use coordinates in 1:1009 to reduce intermediate rational sizes.
Seeds 16–31 reproduce the original sixteen larger-coordinate points.
"""
function _torus_coordinates(rank::Int, seed::Int)
  original_points = seed >= 16
  local_seed = original_points ? seed - 16 : seed
  state = UInt64(0x9e3779b97f4a7c15) * UInt64(local_seed + 1)
  coordinates = Vector{Int}(undef, rank)
  for i in eachindex(coordinates)
    state = xor(state, state << 13)
    state = xor(state, state >> 7)
    state = xor(state, state << 17)
    coordinates[i] = if original_points
      1009 + Int(state % UInt64(1_000_003))
    else
      1 + Int(state % UInt64(1009))
    end
  end
  coordinates
end

"""
    _gw_evaluation(data, seed, T=Rational{BigInt}; weights=nothing)

Construct the torus specialization at [`GromovWittenFlags._torus_coordinates`](@ref)
and its target-specific caches. Weyl actions and reduced-word roots are already
cached in `data`; their integral linear forms are evaluated before conversion
to exact rationals.
"""
function _gw_evaluation(data::_GWData, seed::Int, ::Type{T}=_BigRational;
  weights=nothing) where {T}
  coordinates = _torus_coordinates(length(data.generators), seed)
  point = T.(coordinates)
  values = map(c -> T(_root_value(c, coordinates)), data.root_coordinates)
  word_values = [T[_root_value(c, coordinates) for c in roots] for roots in data.word_roots]
  tangent_euler = T[
    prod((-values[color, root] for root in data.nonparabolic_indices); init=one(T))
    for color in eachindex(data.representatives)
  ]
  any(iszero, tangent_euler) && throw(_LocalizationPole())

  n_weights = weights === nothing ? 0 : length(weights)
  fiber_values = Matrix{T}(undef, length(tangent_euler), n_weights)
  splittings = Matrix{Int}(undef, n_weights, length(data.nonparabolic_indices))
  weight_coordinates = Matrix{Int}(undef, length(coordinates), n_weights)
  vertex_euler = copy(tangent_euler)
  if n_weights > 0
    # Fundamental-weight coordinates must be converted to simple-root
    # coordinates before evaluation. The minus sign converts the package's
    # Borel–Weil–Bott weights into actual bundle-fiber characters.
    Cinv = _BigRational.(cartan_matrix_inverse(dynkin_type(data.variety)))
    for (j, weight) in enumerate(weights)
      weight_coordinates[:, j] .= coefficients(weight)
      for (color, w_inverse) in enumerate(data.inverse_representatives)
        root_coordinates = Cinv * coefficients(weight * w_inverse)
        fiber_values[color, j] =
          -sum(T(root_coordinates[i]) * point[i] for i in eachindex(point))
      end
      for (q, root) in enumerate(data.nonparabolic_indices)
        splittings[j, q] = _root_coroot_pairing(weight, data.positive_coroots[root])
      end
    end
    for color in eachindex(tangent_euler)
      bundle_euler = prod(@view fiber_values[color, :])
      vertex_euler[color] = _divide_or_pole(tangent_euler[color], bundle_euler)
    end
  end
  index_plans =
    any(<(0), splittings) ?
    Dict{Tuple{Int,Int},Vector{NTuple{3,Int}}}() : nothing
  _GWEvaluation(data, point, values, word_values, fiber_values,
    splittings, weight_coordinates, index_plans, vertex_euler,
    Dict{Tuple{Int,Int},T}(), Dict{NTuple{3,Int},T}(),
    Dict{NTuple{3,Int},NTuple{2,T}}(), Dict{NTuple{5,Int},NTuple{2,T}}())
end

"""
    _build_edge_index_terms(data, weight_coordinates, splittings, root, degree)

Return `(fiber_index, shift, multiplicity)` for the full covered-edge index.
Its character is fiber + shift*root/degree. Integer fundamental-weight
coordinates, multiplied by the cover degree, identify equal characters
before numerical specialization. Negative graded H^1 characters subtract
from H^0 characters. Convexity requires every surviving multiplicity to be
nonnegative; an identically zero surviving character needs regularization.
"""
function _build_edge_index_terms(data::_GWData{DT,R}, weight_coordinates,
  splittings, root::Int, degree::Int) where {DT,R}
  alpha = coefficients(
    WeightLatticeElem(data.positive_roots[data.nonparabolic_indices[root]])
  )
  counts = Dict{SVector{R,Int},NTuple{3,Int}}()
  for j in axes(weight_coordinates, 2)
    m = Base.Checked.checked_mul(degree, splittings[j, root])
    sign = m >= 0 ? 1 : -1
    indices = m >= 0 ? (0:m) : (1:(-m - 1))
    for k in indices
      shift = sign * k
      key = SVector{R,Int}(
        ntuple(i ->
            -degree * weight_coordinates[i, j] + shift * alpha[i], R),
      )
      old = get(counts, key, (j, shift, 0))
      counts[key] = (old[1], old[2], old[3] + sign)
    end
  end
  terms = NTuple{3,Int}[]
  for (key, term) in sort!(collect(counts); by=first)
    term[3] == 0 && continue
    term[3] > 0 || throw(
      ArgumentError(
        "the supplied convex Euler twist has a negative edge-index multiplicity " *
        "on invariant curve $root, cover degree $degree"),
    )
    any(!iszero, key) || throw(
      ArgumentError(
        "a zero edge-index character requires fiber-equivariant regularization"),
    )
    push!(terms, term)
  end
  terms
end

"""
    _billey(evaluation, class_index, vertex_index)

Evaluate Billey's reduced-subword formula for a Schubert class at a fixed
point. The cached automaton retains only prefixes that can reach the target.
States are updated in descending length, so a reduced-word letter is used
at most once. The diagonal restriction is simply the product of word roots.
Both integer arguments index `evaluation.data.representatives`. This
memoized reader updates `evaluation.billey` and may build a structural plan;
it never changes the geometry or an already computed restriction.

See Sara C. Billey,
[*Kostant polynomials and the cohomology ring for G/B*](https://doi.org/10.1215/S0012-7094-99-09606-0),
Duke Math. J. 96 (1999), 205–224, Theorem 4, equation (5.3)
([MR1663931](https://mathscinet.ams.org/mathscinet/relay-station?mr=1663931)).
"""
function _billey(evaluation::_GWEvaluation{D,T}, class_index::Int,
  vertex_index::Int) where {D,T}
  get!(evaluation.billey, (class_index, vertex_index)) do
    data = evaluation.data
    class_index == 1 && return one(T)
    data.codimensions[vertex_index] < data.codimensions[class_index] && return zero(T)
    betas = evaluation.word_values[vertex_index]
    class_index == vertex_index && return prod(betas; init=one(T))
    data.codimensions[vertex_index] == data.codimensions[class_index] && return zero(T)
    plan = _billey_plan(data, class_index)
    values = zeros(T, size(plan.steps, 1))
    values[1] = one(T)
    for (s, beta) in zip(word(data.representatives[vertex_index]), betas)
      for i in (length(values) - 1):-1:1
        successor = plan.steps[i, Int(s)]
        iszero(successor) && continue
        iszero(values[i]) && continue
        values[successor] += beta * values[i]
      end
    end
    last(values)
  end
end

"""
    _restriction_table(evaluation, classes)

Materialize Schubert restrictions with rows indexed by fixed-point colors and
columns by the supplied class indices. Reusing these tables removes dictionary
lookups and Weyl operations from the decorated-tree summation loop.
`classes` contains indices into the full cached Schubert basis. The returned
matrix has its own storage; populating it may fill the evaluation's Billey cache.
"""
function _restriction_table(evaluation::_GWEvaluation{D,T}, classes) where {D,T}
  T[
    _billey(evaluation, class, color)
    for color in eachindex(evaluation.data.representatives), class in classes
  ]
end

"""
    _edge_factor(evaluation, color, root, degree)

Moving-edge localization contribution, including the cover factor `1/degree`
and the bundle Euler twist, but excluding endpoint tangent Euler classes.
The latter combine at each vertex as `vertex_euler^(valence - 1)`.
The root–coroot pairing in the edge formula is cached before specialization.
`color` indexes fixed points, `root` indexes `data.nonparabolic_indices`, and
`degree` is a positive covering multiplicity, not an ambient curve vector.
The value is memoized in this evaluation; a zero moving denominator raises
`_LocalizationPole` so the caller can retry the entire torus specialization.
"""
function _edge_factor(evaluation::_GWEvaluation{D,T}, color::Int,
  root::Int, degree::Int) where {D,T}
  get!(evaluation.edge_factor, (color, root, degree)) do
    data = evaluation.data
    alpha = evaluation.root_values[color, data.nonparabolic_indices[root]]
    # The tangent direction along the covered curve contributes the factorial
    # quotient. Its cyclic degree-fold deck group supplies the extra 1/degree.
    factor =
      T((-1)^degree) * T(degree)^(2 * degree - 1) /
      (T(factorial(big(degree)))^2 * alpha^(2 * degree))
    for (q, gamma_index) in enumerate(data.nonparabolic_indices)
      q == root && continue
      m = degree * data.root_pairings[q, root]
      gamma = evaluation.root_values[color, gamma_index]
      # Negative splittings contribute moving H¹ weights in the numerator;
      # nonnegative splittings contribute moving H⁰ weights in the denominator.
      if m <= -2
        for j in 1:(-m - 1)
          factor *= -(gamma + (T(j) / T(degree)) * alpha)
        end
      elseif m >= 0
        for k in 0:m
          factor = _divide_or_pole(factor, -(gamma - (T(k) / T(degree)) * alpha))
        end
      end
    end
    # Normalize the full index on edges; endpoint normalization is at vertices.
    if evaluation.index_plans === nothing
      for j in axes(evaluation.fiber_values, 2)
        value = evaluation.fiber_values[color, j]
        for k in 0:(evaluation.splittings[j, root] * degree)
          factor *= value + (T(k) / T(degree)) * alpha
        end
      end
    else
      terms = get!(evaluation.index_plans, (root, degree)) do
        _build_edge_index_terms(data, evaluation.weight_coordinates,
          evaluation.splittings, root, degree)
      end
      for (j, shift, multiplicity) in terms
        value = evaluation.fiber_values[color, j] + (T(shift) / T(degree)) * alpha
        factor *= value^multiplicity
      end
    end
    factor
  end
end

"""
    _prepare_edges!(evaluation, beta)

Precompute every covered-edge factor that can occur in `beta`. Besides warming
the local cache, this detects edge poles before support pruning can skip a
zero-restriction graph. Every actual edge degree is bounded by its contribution
to each nonzero curve coordinate, so the preflight covers the entire tree sum.
"""
function _prepare_edges!(evaluation::_GWEvaluation, beta)
  _vertex_bound(beta)
  data = evaluation.data
  for (root, curve) in enumerate(data.curve_classes)
    maximum_degree = minimum(beta[i] ÷ curve[i] for i in eachindex(beta) if curve[i] > 0)
    for degree in 1:maximum_degree, color in eachindex(data.representatives)
      _edge_factor(evaluation, color, root, degree)
    end
  end
  nothing
end

"""
    _inverse_tangent_weights(evaluation, color, root, degree)

Return the cached inverse tangent weights `(source, target)` of a covered
curve, oriented from `color`. `root` is local to that source fixed point and
`degree` is its positive cover degree. Reversing orientation exchanges the
two signs. The vertex formula chooses the entry incident to its own vertex.
"""
function _inverse_tangent_weights(evaluation::_GWEvaluation{D,T}, color::Int,
  root::Int, degree::Int) where {D,T}
  get!(evaluation.inverse_flags, (color, root, degree)) do
    alpha = evaluation.root_values[color, evaluation.data.nonparabolic_indices[root]]
    value = _divide_or_pole(T(degree), alpha)
    (-value, value)
  end
end

"""
    _vertex_factors_uncached(evaluation, tree, vertex)

Return `(zero_mark_factor, mark_weight)` at a vertex. If incident tangent
weights are `w_i`, the descendant integral contributes
`prod(1/w_i) * sum(1/w_i)^(valence - 3 + n_marks)`. Each labeled mark therefore
contributes one additional factor `sum(1/w_i)`. The zero-mark factor includes
the normalized tangent/bundle Euler contribution at this vertex.
"""
function _vertex_factors_uncached(evaluation::_GWEvaluation{D,T},
  tree::_DecoratedTree, vertex::Int) where {D,T}
  inverse_product = one(T)
  inverse_sum = zero(T)
  for (_, edge) in tree.adjacency[vertex]
    incoming = tree.parent_edge[vertex] == edge
    parent = incoming ? tree.parent_vertex[vertex] : vertex
    flags = _inverse_tangent_weights(evaluation, tree.colors[parent],
      tree.roots[edge], tree.degrees[edge])
    inverse_weight = flags[incoming ? 2 : 1]
    inverse_product *= inverse_weight
    inverse_sum += inverse_weight
  end
  valence = length(tree.adjacency[vertex])
  zero_marks = if valence < 3
    _divide_or_pole(inverse_product, inverse_sum^(3 - valence))
  else
    inverse_product * inverse_sum^(valence - 3)
  end
  euler = evaluation.vertex_euler[tree.colors[vertex]]
  zero_marks * euler^(valence - 1), inverse_sum
end

"""
    _vertex_factors(evaluation, tree, vertex)

Cache leaf and bivalent-vertex factors by color and the unordered incident
`(local root, cover degree)` pairs. These vertices dominate tree sums and
otherwise repeat the same rational divisions millions of times. Higher
valences are evaluated directly, avoiding a large combinatorial cache.
"""
function _vertex_factors(evaluation::_GWEvaluation, tree::_DecoratedTree, vertex::Int)
  adjacency = tree.adjacency[vertex]
  length(adjacency) > 2 && return _vertex_factors_uncached(evaluation, tree, vertex)
  color = tree.colors[vertex]
  neighbor, edge = adjacency[1]
  first_flag = (
    evaluation.data.edge_roots[color][tree.colors[neighbor]], tree.degrees[edge]
  )
  second_flag = (0, 0)
  if length(adjacency) == 2
    neighbor, edge = adjacency[2]
    second_flag = (
      evaluation.data.edge_roots[color][tree.colors[neighbor]], tree.degrees[edge]
    )
    first_flag, second_flag = minmax(first_flag, second_flag)
  end
  key = (color, first_flag..., second_flag...)
  get!(evaluation.vertex_factor, key) do
    _vertex_factors_uncached(evaluation, tree, vertex)
  end
end

"""
    _owned_mul!(left, right)

Multiply an owned temporary by a read-only factor. FLINT rationals reuse the
left operand's storage; other exact scalars return a fresh product. The caller
must own `left` exclusively and keep it distinct from `right` and cached values.
Return the product; the right operand is never changed.
"""
_owned_mul!(left, right) = left * right
_owned_mul!(left::QQFieldElem, right::QQFieldElem) = mul!(left, left, right)

"""
    _vertex_product!(mark_weights, evaluation, tree)

Fill `mark_weights[1:length(tree.colors)]` with the factor contributed by an
additional labeled mark at each vertex. Return the product of zero-mark vertex
factors. The buffer must be long enough; its unused suffix is left unchanged.
The tree is read-only. Evaluation-local vertex caches may be populated.
"""
function _vertex_product!(mark_weights, evaluation::_GWEvaluation{D,T},
  tree::_DecoratedTree) where {D,T}
  factor = one(T)
  for vertex in eachindex(tree.colors)
    zero_marks, mark_weight = _vertex_factors(evaluation, tree, vertex)
    factor = _owned_mul!(factor, zero_marks)
    mark_weights[vertex] = mark_weight
  end
  factor
end

"""Multiply cached edge contributions and divide by the decorated-tree automorphism order."""
function _edge_product(evaluation::_GWEvaluation{D,T}, tree::_DecoratedTree) where {D,T}
  factor = one(T) / T(tree.automorphisms)
  for (edge, (parent, _)) in enumerate(tree.edges)
    factor = _owned_mul!(
      factor,
      _edge_factor(
        evaluation, tree.colors[parent], tree.roots[edge], tree.degrees[edge]
      ),
    )
    iszero(factor) && break
  end
  factor
end

"""Classical intersection integral at one torus point, including the optional Euler twist."""
function _degree_zero_invariant(evaluation::_GWEvaluation{D,T}, classes) where {D,T}
  total = zero(T)
  for color in eachindex(evaluation.data.representatives)
    term = inv(evaluation.vertex_euler[color])
    for class in classes
      term *= _billey(evaluation, class, color)
      iszero(term) && break
    end
    total += term
  end
  total
end

"""
    _positive_degree_invariants(evaluations, classes, beta)

Compute a primary invariant at several torus points while enumerating each
unmarked graph once. Labeled mark placements factor into independent sums
over vertices. Orbit–stabilizer turns division by marked automorphisms into
division by unmarked automorphisms, eliminating Cartesian mark enumeration.
Repeated insertions share one restriction table and one vertex sum.
"""
function _positive_degree_invariants(evaluations, classes, beta)
  data = first(evaluations).data
  T = eltype(first(evaluations).point)
  distinct = unique(classes)
  multiplicities = [count(==(class), classes) for class in distinct]
  tables = [_restriction_table(evaluation, distinct) for evaluation in evaluations]
  totals = [_ExactSum(T) for _ in evaluations]
  max_vertices = _vertex_bound(beta)
  mark_weights = [Vector{T}(undef, max_vertices) for _ in evaluations]
  for n in 2:max_vertices, levels in _FreeTreeIterator(n)
    _foreach_unmarked_decorated_tree(data, levels, beta) do tree
      for k in eachindex(evaluations)
        evaluation = evaluations[k]
        vertex_factor = _vertex_product!(mark_weights[k], evaluation, tree)
        restriction = one(T)
        for j in eachindex(distinct)
          marked_sum = sum(
            mark_weights[k][v] * tables[k][tree.colors[v], j]
            for v in eachindex(tree.colors); init=zero(T))
          restriction *= marked_sum^multiplicities[j]
          iszero(restriction) && break
        end
        iszero(restriction) && continue
        _add_exact!(
          totals[k], restriction * vertex_factor * _edge_product(evaluation, tree)
        )
      end
    end
  end
  map(_sum_value, totals)
end

"""Test finiteness recursively for scalar, tuple, or matrix-valued localization results."""
_all_finite(value::Number) = isfinite(value)
_all_finite(value::QQFieldElem) = isfinite(value)
_all_finite(values) = all(_all_finite, values)

"""
    _checked_torus_evaluations(f, data, weights, T=Rational{BigInt})

Run `f` on two target-bound exact evaluations and require equal finite results.
Only explicit localization poles (`_LocalizationPole`) trigger a retry;
ordinary arithmetic, domain, and programming errors propagate. Try eight small
coordinate pairs, then all eight original larger-coordinate pairs. A disagreement
is a correctness failure, never a retry. `T` selects the exact scalar type
inside each evaluation; the callback must return one result per torus point.
"""
function _checked_torus_evaluations(f::F, data::_GWData, weights,
  ::Type{T}=_BigRational) where {F,T}
  for seed in 0:2:30
    try
      evaluations = (
        _gw_evaluation(data, seed, T; weights), _gw_evaluation(data, seed + 1, T; weights)
      )
      values = f(evaluations)
      _all_finite(values) || throw(_LocalizationPole())
      values[1] == values[2] ||
        error("localization evaluations disagree at two exact torus points")
      return values[1]
    catch exception
      exception isa _LocalizationPole || rethrow()
    end
  end
  error("localization encountered poles at every exact torus-point pair")
end
