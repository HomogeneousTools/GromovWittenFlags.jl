"""
    _Modulus(p)

Montgomery arithmetic modulo an odd prime `p < 2^62`, with `R = 2^64`.
A residue `x` is stored as `x*R mod p`, so a product needs one 128-bit
multiplication and one reduction, without division.
"""
struct _Modulus
  p::UInt64
  pinv::UInt64
  r2::UInt64
  one::UInt64
end

function _Modulus(p::UInt64)
  isodd(p) && UInt64(1) << 61 < p < UInt64(1) << 62 ||
    throw(ArgumentError("a Montgomery modulus must be odd and between 2^61 and 2^62"))
  # Newton iteration doubles the number of correct low bits: p*p ≡ 1 mod 8.
  x = p
  for _ in 1:5
    x *= 2 - p * x
  end
  x * p == 1 || error("Montgomery inverse failed")
  _Modulus(p, -x, UInt64(mod(big(1) << 128, p)), UInt64(mod(big(1) << 64, p)))
end

"""Montgomery reduction of `t < p*2^64`, returning `t/2^64 mod p` in `0:p-1`."""
@inline function _redc(modulus::_Modulus, t::UInt128)
  lo = t % UInt64
  q = lo * modulus.pinv
  r = (t >> 64) % UInt64 + (widemul(q, modulus.p) >> 64) % UInt64 + UInt64(lo != 0)
  r >= modulus.p ? r - modulus.p : r
end

"""Product of two Montgomery residues."""
@inline _mmul(modulus::_Modulus, a::UInt64, b::UInt64) = _redc(modulus, widemul(a, b))

"""
Lazy accumulation of products of residues. For `2^61 < p < 2^62`, a sum of
two products is below `2^125 <= p*2^64`; subtracting `p*2^64` whenever the
high word reaches `p` keeps the accumulator below `p*2^64`, so one final
[`GromovWittenFlags._redc`](@ref) reduces any number of terms.
"""
@inline function _macc(modulus::_Modulus, accumulator::UInt128, term::UInt128)
  t = accumulator + term
  (t >> 64) % UInt64 >= modulus.p ? t - (UInt128(modulus.p) << 64) : t
end
"""Sum of two residues in `0:p-1`; no overflow since `p < 2^62`."""
@inline _madd(modulus::_Modulus, a::UInt64, b::UInt64) =
  (s=a + b; s >= modulus.p ? s - modulus.p : s)

"""Difference of two residues in `0:p-1`."""
@inline _msub(modulus::_Modulus, a::UInt64, b::UInt64) =
  a >= b ? a - b : a + (modulus.p - b)

"""Montgomery form of an exact integer or rational; a zero denominator is a pole."""
_mto(modulus::_Modulus, x::Union{Int,Int128}) =
  _mmul(modulus, UInt64(mod(Int128(x), Int128(modulus.p))), modulus.r2)
_mto(modulus::_Modulus, x::BigInt) =
  _mmul(modulus, UInt64(mod(x, big(modulus.p))), modulus.r2)
_mto(modulus::_Modulus, x::Rational) =
  _mmul(modulus, _mto(modulus, numerator(x)), _minv(modulus, _mto(modulus, denominator(x))))

"""Standard residue in `0:p-1` of a Montgomery residue."""
_mfrom(modulus::_Modulus, a::UInt64) = _redc(modulus, UInt128(a))

"""Inverse of a Montgomery residue; zero signals a singular specialization."""
function _minv(modulus::_Modulus, a::UInt64)
  iszero(a) && throw(_LocalizationPole())
  # Fermat: a^(p-2), by Montgomery squaring; cheaper than an Int128 gcd.
  result, base, exponent = modulus.one, a, modulus.p - 2
  while exponent > 0
    isodd(exponent) && (result = _mmul(modulus, result, base))
    base = _mmul(modulus, base, base)
    exponent >>= 1
  end
  result
end

"""Invert every entry in place with one modular inversion (Montgomery's trick)."""
function _minv!(modulus::_Modulus, values::AbstractVector{UInt64}, scratch::Vector{UInt64})
  n_values = length(values)
  n_values == 0 && return values
  length(scratch) < n_values && resize!(scratch, n_values)
  running = modulus.one
  @inbounds for k in 1:n_values
    scratch[k] = running
    running = _mmul(modulus, running, values[k])
  end
  inverse = _minv(modulus, running)
  @inbounds for k in n_values:-1:1
    value = values[k]
    values[k] = _mmul(modulus, inverse, scratch[k])
    inverse = _mmul(modulus, inverse, value)
  end
  values
end

"""Deterministic primes below `2^62`, in decreasing order; extended under a lock."""
const _MODULAR_PRIMES = UInt64[]
"""Protect the shared modular prime list."""
const _MODULAR_PRIMES_LOCK = ReentrantLock()

"""Return the `k`th largest prime below `2^62`."""
function _modular_prime(k::Int)
  lock(_MODULAR_PRIMES_LOCK) do
    candidate = isempty(_MODULAR_PRIMES) ? (UInt64(1) << 62) - 1 : last(_MODULAR_PRIMES) - 2
    while length(_MODULAR_PRIMES) < k
      Nemo.is_prime(Nemo.ZZ(candidate)) && push!(_MODULAR_PRIMES, candidate)
      candidate -= 2
    end
    _MODULAR_PRIMES[k]
  end
end

"""
    _ModularGeometry

Torus-independent integer data of one target, in plain arrays. Linear forms
are simple-root coordinates evaluated against integral torus coordinates.
`root_forms[:, q, color]` is the acted nonparabolic root `q`; the first
`fiber_scale`-multiple of a bundle character is `-fiber_forms[:, j, color]`.
Only the active classes (codimension at most the target dimension) have a
Billey automaton. `divisors` lists the anticanonical degree and the active
position of the Schubert divisor of each marked node, unless the target is a
point. Arrays use no Dynkin-type parameters, so arithmetic on
them is compiled once rather than once per ambient root system.
"""
struct _ModularGeometry
  colors::Int
  root_forms::Array{Int,3}
  word_forms::Vector{Matrix{Int}}
  words::Vector{Vector{Int}}
  codimensions::Vector{Int}
  endpoints::Matrix{Int}
  reverse_roots::Matrix{Int}
  pairings::Matrix{Int}
  curves::Matrix{Int}
  fiber_forms::Array{Int,3}
  fiber_scale::Int
  splittings::Matrix{Int}
  active::Vector{Int}
  plans::Vector{Matrix{Int}}
  divisors::Vector{Tuple{Int,Int}}
end

"""Columns of simple-root coordinates; specialized on the rank only."""
_int_columns(vectors::AbstractVector{SVector{R,Int}}) where {R} =
  reshape(collect(reinterpret(Int, vectors)), R, length(vectors))

"""
Extract integer geometry for the active classes; `weights === nothing` is untwisted.
Not specialized on the root datum: only Semisimple's own Weyl-group operations
are compiled per Dynkin type.
"""
function _modular_geometry(@nospecialize(data::_GWData), c, weights, active)
  n_colors = length(data.representatives)
  n_roots = length(data.nonparabolic_indices)
  R = length(data.generators)
  acted = data.root_coordinates[:, data.nonparabolic_indices]
  root_forms = reshape(_int_columns(vec(permutedims(acted))), R, n_roots, n_colors)
  endpoints = permutedims(data.steps)
  edge_roots = data.edge_roots
  reverse_roots = Matrix{Int}(undef, n_roots, n_colors)
  for i in 1:n_colors, q in 1:n_roots
    reverse_roots[q, i] = edge_roots[endpoints[q, i]][i]
  end
  word_forms = Matrix{Int}[_int_columns(roots) for roots in data.word_roots]
  words = Vector{Int}[Int.(word(w)) for w in data.representatives]
  curves = reduce(hcat, data.curve_classes; init=zeros(Int, length(c), 0))
  n_weights = weights === nothing ? 0 : length(weights)
  fiber_forms = Array{Int,3}(undef, R, n_weights, n_colors)
  splittings = Matrix{Int}(undef, n_weights, n_roots)
  fiber_scale = 1
  if n_weights > 0
    Cinv = cartan_matrix_inverse(dynkin_type(data.variety))
    fiber_scale = Int(foldl(lcm, (denominator(x) for x in Cinv); init=1))
    scaled_inverse = Int.(fiber_scale * Cinv)
    for (j, weight) in enumerate(weights)
      for (i, w_inverse) in enumerate(data.inverse_representatives)
        fiber_forms[:, j, i] .= scaled_inverse * coefficients(weight * w_inverse)
      end
      for (q, root) in enumerate(data.nonparabolic_indices)
        splittings[j, q] = _root_coroot_pairing(weight, data.positive_coroots[root])
      end
    end
  end
  plans = [_billey_plan(data, class).steps for class in active]
  positions = Dict(class => k for (k, class) in enumerate(active))
  divisors = if any(==(1), data.codimensions[active])
    Tuple{Int,Int}[
      (degree, positions[_class_index(data, data.generators[node])])
      for (node, degree) in zip(marked_nodes(data.variety), c)
    ]
  else
    Tuple{Int,Int}[]
  end
  _ModularGeometry(n_colors, root_forms, word_forms, words, copy(data.codimensions),
    endpoints,
    reverse_roots, copy(data.root_pairings), curves, fiber_forms, fiber_scale,
    splittings, collect(active), plans, divisors)
end

"""
    _ModularTypes

Downward-closed set of curve degrees, with the oriented edge types (local
root, cover degree) whose cost lies in it. Degree index 1 is zero and the
order is by coordinate sum, a linear extension of the componentwise order.
`valid[a, d]` locates degree `d` in the set of degrees `e` with `e + cost(a)`
in the set; `remainder[a, d]` is the global index of `d - cost(a)`. Both are
zero when undefined. Each unordered invariant curve and cover is one group.
"""
struct _ModularTypes
  vectors::Vector{Vector{Int}}
  index::Dict{Vector{Int},Int}
  totals::Vector{Int}
  positive_splits::Vector{Vector{NTuple{2,Int}}}
  inner_splits::Vector{Vector{NTuple{2,Int}}}
  roots::Vector{Int}
  covers::Vector{Int}
  cost_index::Vector{Int}
  sizes::Vector{Int}
  valid::Matrix{Int}
  remainder::Matrix{Int}
  active::Vector{Vector{Int}}
  incoming::Vector{Vector{Int}}
  endpoint::Matrix{Int}
  reverse::Matrix{Int}
  group::Matrix{Int}
  group_source::Vector{Int}
  group_target::Vector{Int}
  group_type::Vector{Int}
  groups_at::Vector{Vector{Int}}
  index_terms::Union{Nothing,Vector{Vector{NTuple{3,Int}}}}
end

"""
    _degree_set(rank, betas)

Downward closure of `betas` with zero, sorted by coordinate sum, as
`(vectors, index, positive_splits, inner_splits)`. Splits are the ordered
decompositions of each degree into a nonzero first part and, for inner splits,
a nonzero second part.
"""
function _degree_set(rank, betas)
  seen = Set{Vector{Int}}([zeros(Int, rank)])
  for beta in betas, corner in CartesianIndices(Tuple(beta .+ 1))
    push!(seen, collect(Tuple(corner)) .- 1)
  end
  vectors = sort!(collect(seen); by=v -> (sum(v), v))
  index = Dict(v => k for (k, v) in enumerate(vectors))
  n_degrees = length(vectors)
  positive = [NTuple{2,Int}[] for _ in 1:n_degrees]
  inner = [NTuple{2,Int}[] for _ in 1:n_degrees]
  for (d, v) in enumerate(vectors), corner in CartesianIndices(Tuple(v .+ 1))
    left_vector = collect(Tuple(corner)) .- 1
    left, right = index[left_vector], index[v - left_vector]
    left == 1 && continue
    push!(positive[d], (left, right))
    right == 1 || push!(inner[d], (left, right))
  end
  vectors, index, positive, inner
end

"""Build degree convolutions and edge types for the downward closure of `betas`."""
function _modular_types(
  @nospecialize(data::_GWData), geometry::_ModularGeometry, betas, weights
)
  vectors, index, positive, inner = _degree_set(size(geometry.curves, 1), betas)
  n_degrees = length(vectors)
  n_roots, n_colors = size(geometry.endpoints)
  roots, covers = Int[], Int[]
  lookup = Dict{Tuple{Int,Int},Int}()
  for q in 1:n_roots
    k = 1
    while haskey(index, k .* geometry.curves[:, q])
      push!(roots, q)
      push!(covers, k)
      lookup[(q, k)] = length(roots)
      k += 1
    end
  end
  n_types = length(roots)
  valid, remainder = zeros(Int, n_types, n_degrees), zeros(Int, n_types, n_degrees)
  sizes = zeros(Int, n_types)
  for a in 1:n_types
    cost = covers[a] .* geometry.curves[:, roots[a]]
    for (d, v) in enumerate(vectors)
      haskey(index, v + cost) && (valid[a, d] = (sizes[a] += 1))
      all(v .>= cost) && (remainder[a, d] = index[v - cost])
    end
  end
  active = [findall(!iszero, @view remainder[:, d]) for d in 1:n_degrees]
  incoming = [findall(!iszero, @view valid[:, d]) for d in 1:n_degrees]
  endpoint, reverse, group = zeros(Int, n_types, n_colors),
  zeros(Int, n_types, n_colors),
  zeros(Int, n_types, n_colors)
  sources, targets, group_types = Int[], Int[], Int[]
  for i in 1:n_colors, a in 1:n_types
    q, k = roots[a], covers[a]
    j = geometry.endpoints[q, i]
    endpoint[a, i] = j
    reverse[a, i] = lookup[(geometry.reverse_roots[q, i], k)]
  end
  for i in 1:n_colors, a in 1:n_types
    group[a, i] == 0 || continue
    push!(sources, i)
    push!(targets, endpoint[a, i])
    push!(group_types, a)
    group[a, i] = group[reverse[a, i], endpoint[a, i]] = length(sources)
  end
  groups_at = [
    d == 1 ? Int[] : findall(t -> valid[t, d] != 0, group_types) for d in 1:n_degrees
  ]
  index_terms = if any(<(0), geometry.splittings)
    weight_coordinates = reduce(hcat, (collect(coefficients(w)) for w in weights))
    [
      _build_edge_index_terms(
        data, weight_coordinates, geometry.splittings, roots[a], covers[a]
      )
      for a in 1:n_types
    ]
  else
    nothing
  end
  _ModularTypes(vectors, index, [sum(v) for v in vectors], positive, inner, roots, covers,
    [index[covers[a] .* geometry.curves[:, roots[a]]] for a in eachindex(roots)],
    sizes, valid, remainder, active, incoming, endpoint, reverse, group, sources,
    targets, group_types, groups_at, index_terms)
end

"""
    _ModularEvaluation

One torus specialization modulo one prime, as Montgomery residues: the
normalized vertex Euler classes `e = e(T)/e(E)`, their inverses, and
`table[color, k]`, the restriction of the `k`th active class.
"""
struct _ModularEvaluation
  euler::Vector{UInt64}
  inverse_euler::Vector{UInt64}
  table::Matrix{UInt64}
end

"""Evaluate integral linear forms at the torus point, rejecting singular points."""
function _modular_values(geometry::_ModularGeometry, coordinates)
  R, n_roots, n_colors = size(geometry.root_forms)
  values = Matrix{Int}(undef, n_roots, n_colors)
  for i in 1:n_colors, q in 1:n_roots
    value = _root_value(@view(geometry.root_forms[:, q, i]), coordinates)
    iszero(value) && throw(_LocalizationPole())
    values[q, i] = value
  end
  n_weights = size(geometry.fiber_forms, 2)
  fibers = Matrix{Int}(undef, n_weights, n_colors)
  for i in 1:n_colors, j in 1:n_weights
    value = _root_value(@view(geometry.fiber_forms[:, j, i]), coordinates)
    iszero(value) && throw(_LocalizationPole())
    fibers[j, i] = value
  end
  values, fibers
end

"""Classical restrictions, Euler classes and degree-zero pairings at one torus point."""
function _modular_evaluation(
  geometry::_ModularGeometry, modulus::_Modulus, coordinates, values, fibers
)
  n_colors = geometry.colors
  n_roots = size(values, 1)
  scale = _mto(modulus, -geometry.fiber_scale)
  euler = Vector{UInt64}(undef, n_colors)
  for i in 1:n_colors
    tangent = modulus.one
    for q in 1:n_roots
      tangent = _mmul(modulus, tangent, _mto(modulus, -values[q, i]))
    end
    # Bundle characters are -F/scale; their product is the bundle Euler class.
    bundle_numerator, bundle_denominator = modulus.one, modulus.one
    for j in axes(fibers, 1)
      bundle_numerator = _mmul(modulus, bundle_numerator, _mto(modulus, fibers[j, i]))
      bundle_denominator = _mmul(modulus, bundle_denominator, scale)
    end
    euler[i] = _mmul(
      modulus, _mmul(modulus, tangent, bundle_denominator), _minv(modulus, bundle_numerator)
    )
  end
  inverse_euler = _minv!(modulus, copy(euler), UInt64[])
  table = zeros(UInt64, n_colors, length(geometry.active))
  word_values = Vector{UInt64}()
  states = Vector{UInt64}()
  for v in 1:n_colors
    letters = geometry.words[v]
    resize!(word_values, length(letters))
    for k in eachindex(letters)
      word_values[k] = _mto(
        modulus, _root_value(@view(geometry.word_forms[v][:, k]), coordinates)
      )
    end
    for (col, class) in enumerate(geometry.active)
      table[v, col] = _modular_billey(modulus, geometry, col, class, v, word_values, states)
    end
  end
  _ModularEvaluation(euler, inverse_euler, table)
end

"""Billey's formula modulo `p`, mirroring [`GromovWittenFlags._billey`](@ref)."""
function _modular_billey(
  modulus::_Modulus, geometry::_ModularGeometry, col, class, v, word_values, states
)
  class == 1 && return modulus.one
  geometry.codimensions[v] < geometry.codimensions[class] && return zero(UInt64)
  if class == v
    value = modulus.one
    for x in word_values
      value = _mmul(modulus, value, x)
    end
    return value
  end
  geometry.codimensions[v] == geometry.codimensions[class] && return zero(UInt64)
  steps = geometry.plans[col]
  n_states = size(steps, 1)
  resize!(states, n_states)
  fill!(states, zero(UInt64))
  states[1] = modulus.one
  @inbounds for (s, beta) in zip(geometry.words[v], word_values)
    for i in (n_states - 1):-1:1
      successor = steps[i, s]
      (iszero(successor) || iszero(states[i])) && continue
      states[successor] = _madd(modulus, states[successor], _mmul(modulus, beta, states[i]))
    end
  end
  states[n_states]
end

"""Degree-zero metric and first-Chern pairing residues on the active classes."""
function _modular_classical(
  modulus::_Modulus, geometry::_ModularGeometry, evaluation::_ModularEvaluation, dim
)
  n_colors, n_classes = size(evaluation.table)
  codims = geometry.codimensions[geometry.active]
  metric, chern = zeros(UInt64, n_classes, n_classes), zeros(UInt64, n_classes, n_classes)
  metric_pairs = [
    (first, second) for first in 1:n_classes for
    second in first:n_classes if codims[first] + codims[second] == dim
  ]
  chern_pairs = [
    (first, second) for first in 1:n_classes for
    second in first:n_classes if codims[first] + codims[second] == dim - 1
  ]
  degrees = [(_mto(modulus, degree), col) for (degree, col) in geometry.divisors]
  for i in 1:n_colors
    density = evaluation.inverse_euler[i]
    divisor = zero(UInt64)
    for (degree, col) in degrees
      divisor = _madd(modulus, divisor, _mmul(modulus, degree, evaluation.table[i, col]))
    end
    weighted = _mmul(modulus, density, divisor)
    for (first, second) in metric_pairs
      value = _mmul(modulus, evaluation.table[i, first], evaluation.table[i, second])
      metric[first, second] = _madd(
        modulus, metric[first, second], _mmul(modulus, density, value)
      )
    end
    for (first, second) in chern_pairs
      value = _mmul(modulus, evaluation.table[i, first], evaluation.table[i, second])
      chern[first, second] = _madd(
        modulus, chern[first, second], _mmul(modulus, weighted, value)
      )
    end
  end
  for first in 1:n_classes, second in 1:(first - 1)
    metric[first, second], chern[first, second] = metric[second, first],
    chern[second, first]
  end
  metric, chern
end

"""First independent rows of a Montgomery residue matrix, in input order."""
function _modular_rank_profile(modulus::_Modulus, matrix::Matrix{UInt64})
  rows = Vector{Vector{UInt64}}()
  pivots = Int[]
  selected = Int[]
  for r in axes(matrix, 1)
    v = matrix[r, :]
    for (row, pivot) in zip(rows, pivots)
      f = v[pivot]
      iszero(f) && continue
      for k in eachindex(v)
        v[k] = _msub(modulus, v[k], _mmul(modulus, f, row[k]))
      end
    end
    pivot = findfirst(!iszero, v)
    pivot === nothing && continue
    f = _minv(modulus, v[pivot])
    v .= _mmul.(Ref(modulus), f, v)
    push!(rows, v)
    push!(pivots, pivot)
    push!(selected, r)
  end
  selected
end

"""
    _modular_edges(modulus, geometry, types, values, fibers, euler)

Return `(u, u², e*u, -K/u, K*e_j)` as matrices indexed by edge type and
source color. Here `u` is the inverse tangent weight, `e` the normalized Euler
class at the source, `e_j` the one at the endpoint, and `K` the covered-edge
contribution of [`GromovWittenFlags._edge_factor`](@ref), computed once per
unordered edge. These are the constants folded into the branch recursion.
"""
function _modular_edges(modulus::_Modulus, geometry::_ModularGeometry, types::_ModularTypes,
  values, fibers, euler)
  n_types, n_colors = size(types.endpoint)
  n_roots = size(values, 1)
  u, weight_squared, euler_weight, edge_quotient, edge_endpoint = (
    Matrix{UInt64}(undef, n_types, n_colors) for _ in 1:5
  )
  scale = geometry.fiber_scale
  numerators = Vector{UInt64}(undef, length(types.group_type))
  denominators = Vector{UInt64}(undef, length(types.group_type))
  for (edge, (i, a)) in enumerate(zip(types.group_source, types.group_type))
    q, k = types.roots[a], types.covers[a]
    alpha = values[q, i]
    numerator = _mto(modulus, (-1)^k * big(k)^(2k - 1))
    denominator = _mmul(
      modulus, _mto(modulus, factorial(big(k))^2), _mto(modulus, big(alpha)^(2k))
    )
    for q2 in 1:n_roots
      q2 == q && continue
      splitting = k * geometry.pairings[q2, q]
      gamma = values[q2, i]
      if splitting <= -2
        for j in 1:(-splitting - 1)
          numerator = _mmul(modulus, numerator, _mto(modulus, -(k * gamma + j * alpha)))
          denominator = _mmul(modulus, denominator, _mto(modulus, k))
        end
      elseif splitting >= 0
        for l in 0:splitting
          factor = -(k * gamma - l * alpha)
          iszero(factor) && throw(_LocalizationPole())
          denominator = _mmul(modulus, denominator, _mto(modulus, factor))
          numerator = _mmul(modulus, numerator, _mto(modulus, k))
        end
      end
    end
    # Each bundle character -F/scale + (l/k)*alpha equals (-k*F + l*scale*alpha)/(k*scale).
    if types.index_terms === nothing
      for j in axes(fibers, 1), l in 0:(geometry.splittings[j, q] * k)
        numerator = _mmul(modulus, numerator,
          _mto(modulus, Int128(-k) * fibers[j, i] + Int128(l) * scale * alpha))
        denominator = _mmul(modulus, denominator, _mto(modulus, k * scale))
      end
    else
      for (j, shift, multiplicity) in types.index_terms[a], _ in 1:multiplicity
        numerator = _mmul(modulus, numerator,
          _mto(modulus, Int128(-k) * fibers[j, i] + Int128(shift) * scale * alpha))
        denominator = _mmul(modulus, denominator, _mto(modulus, k * scale))
      end
    end
    numerators[edge], denominators[edge] = numerator, denominator
  end
  _minv!(modulus, denominators, UInt64[])
  factors = _mmul.(Ref(modulus), numerators, denominators)
  alphas = _mto.(Ref(modulus), values)
  inverse_alphas = copy(alphas)
  _minv!(modulus, vec(inverse_alphas), UInt64[])
  inverse_covers = _mto.(Ref(modulus), collect(1:maximum(types.covers; init=0)))
  _minv!(modulus, inverse_covers, UInt64[])
  for i in 1:n_colors, a in 1:n_types
    q, k = types.roots[a], types.covers[a]
    alpha = alphas[q, i]
    factor = factors[types.group[a, i]]
    inverse_weight = _mmul(modulus, _mto(modulus, -k), inverse_alphas[q, i])
    u[a, i] = inverse_weight
    weight_squared[a, i] = _mmul(modulus, inverse_weight, inverse_weight)
    euler_weight[a, i] = _mmul(modulus, euler[i], inverse_weight)
    # -1/u = alpha/k.
    edge_quotient[a, i] = _mmul(
      modulus, factor, _mmul(modulus, alpha, inverse_covers[k])
    )
    edge_endpoint[a, i] = _mmul(modulus, factor, euler[types.endpoint[a, i]])
  end
  u, weight_squared, euler_weight, edge_quotient, edge_endpoint
end

"""
    _modular_root_sums(modulus, types, edges, evaluation, marks, requests, n_out)

Branch recursion of [`GromovWittenFlags._branch_root_values`](@ref) over every
degree of a downward-closed set at once, modulo one prime. Channel 1 carries
no marks; channel `s + 1` is linear in the `s`th column of `marks`, the
restrictions of the marked insertion. Two marks never meet, so a product of
channel vectors keeps `x0*y0` and `x0*ys + xs*y0`. Since the branch series
coefficients do not depend on the truncation, each degree's root value is
read off as soon as it is complete. `requests[d]` lists
`(output, table column, channel)`: the output accumulates the root insertion
restricted to that column against the rooted sum at degree `d`.
"""
function _modular_root_sums(modulus::_Modulus, types::_ModularTypes, edges,
  evaluation::_ModularEvaluation, marks::Matrix{UInt64}, requests, n_out)
  u, weight_squared, euler_weight, edge_quotient, edge_endpoint = edges
  euler, inverse_euler, table = evaluation.euler, evaluation.inverse_euler, evaluation.table
  n_colors = length(euler)
  n_sources = size(marks, 2)
  n_channels = n_sources + 1
  n_degrees = length(types.vectors)
  n_types = length(types.roots)
  # Every entry is written before it is read, except the degree-zero ones,
  # so the large arrays need no initialization: tau and the exponentials are
  # set at degree zero, and branches at degree zero are never read.
  # `weighted` holds tau multiplied by the total degree, for Euler differentiation.
  tau = Array{UInt64,3}(undef, n_channels, n_degrees, n_colors)
  weighted = Array{UInt64,3}(undef, n_channels, n_degrees, n_colors)
  for i in 1:n_colors
    tau[1, 1, i] = weighted[1, 1, i] = zero(UInt64)
    for s in 1:n_sources
      tau[s + 1, 1, i] = marks[i, s]
      weighted[s + 1, 1, i] = zero(UInt64)
    end
  end
  branch = [Array{UInt64,3}(undef, n_channels, types.sizes[a], n_colors) for a in 1:n_types]
  exponential = [
    Matrix{UInt64}(undef, n_channels, types.sizes[a]) for a in types.group_type
  ]
  for (edge, z) in enumerate(exponential)
    i, j, a = types.group_source[edge], types.group_target[edge], types.group_type[edge]
    z[1, 1] = modulus.one
    for s in 1:n_sources
      z[s + 1, 1] = _mmul(modulus, u[a, i], _msub(modulus, marks[i, s], marks[j, s]))
    end
  end
  out = zeros(UInt64, n_out)
  current = zeros(UInt64, n_channels, n_types)
  accumulator = zeros(UInt128, n_channels)
  kernel = UInt64[]
  scratch = UInt64[]
  kernels = _modular_kernels(modulus, types, u, weight_squared)
  totals = [_mto(modulus, t) for t in types.totals]
  inverse_totals = [d == 1 ? zero(UInt64) : _minv(modulus, totals[d]) for d in 1:n_degrees]
  @inbounds for d in 2:n_degrees
    active, incoming = types.active[d], types.incoming[d]
    for i in 1:n_colors
      for a in active
        eta = types.remainder[a, d]
        j, rev, edge = types.endpoint[a, i], types.reverse[a, i], types.group[a, i]
        x, z = branch[rev], exponential[edge]
        fill!(accumulator, zero(UInt128))
        for (left, right) in types.positive_splits[eta]
          left_index, right_index = types.valid[rev, left], types.valid[a, right]
          x0, z0 = x[1, left_index, j], z[1, right_index]
          accumulator[1] = _macc(modulus, accumulator[1], widemul(x0, z0))
          for s in 2:n_channels
            accumulator[s] = _macc(modulus, accumulator[s],
              widemul(x0, z[s, right_index]) + widemul(x[s, left_index, j], z0))
          end
        end
        exponential_index, factor, endpoint_factor = types.valid[a, eta],
        edge_quotient[a, i],
        edge_endpoint[a, i]
        for s in 1:n_channels
          current[s, a] = _redc(
            modulus,
            _macc(modulus, widemul(factor, z[s, exponential_index]),
              widemul(modulus.p - endpoint_factor, _redc(modulus, accumulator[s]))),
          )
        end
      end
      fill!(accumulator, zero(UInt128))
      for a in active
        factor = euler_weight[a, i]
        for s in 1:n_channels
          accumulator[s] = _macc(modulus, accumulator[s], widemul(factor, current[s, a]))
        end
      end
      for s in 1:n_channels
        value = _redc(modulus, accumulator[s])
        tau[s, d, i] = value
        weighted[s, d, i] = _mmul(modulus, totals[d], value)
      end
      if !isempty(incoming)
        # Cauchy kernels u_b^2/(u_a+u_b) for every incoming and active type.
        n_active = length(active)
        if kernels === nothing
          resize!(kernel, length(incoming) * n_active)
          for (ka, a) in enumerate(incoming), (kb, b) in enumerate(active)
            kernel[(ka - 1) * n_active + kb] = _madd(modulus, u[a, i], u[b, i])
          end
          _minv!(modulus, kernel, scratch)
        end
        for (ka, a) in enumerate(incoming)
          offset = (ka - 1) * n_active
          fill!(accumulator, zero(UInt128))
          for (kb, b) in enumerate(active)
            weight = if kernels === nothing
              _mmul(modulus, weight_squared[b, i], kernel[offset + kb])
            else
              kernels[a, b, i]
            end
            for s in 1:n_channels
              accumulator[s] = _macc(
                modulus, accumulator[s], widemul(weight, current[s, b])
              )
            end
          end
          target, left_index = branch[a], types.valid[a, d]
          for s in 1:n_channels
            target[s, left_index, i] = _redc(modulus, accumulator[s])
          end
        end
      end
      for (output, column, channel) in requests[d]
        root = zero(UInt64)
        for a in active
          root = _madd(modulus, root, current[channel + 1, a])
        end
        square = zero(UInt128)
        for (left, right) in types.inner_splits[d]
          square = _macc(
            modulus, square, widemul(tau[1, left, i], tau[channel + 1, right, i])
          )
        end
        value = _msub(
          modulus, root, _mmul(modulus, inverse_euler[i], _redc(modulus, square))
        )
        out[output] = _madd(modulus, out[output], _mmul(modulus, table[i, column], value))
      end
    end
    # Euler differentiation of exp(u*(tau_i - tau_j)) by total degree.
    for edge in types.groups_at[d]
      i, j, a = types.group_source[edge], types.group_target[edge], types.group_type[edge]
      z = exponential[edge]
      fill!(accumulator, zero(UInt128))
      for (left, right) in types.positive_splits[d]
        right_index = types.valid[a, right]
        dx0 = _msub(modulus, weighted[1, left, i], weighted[1, left, j])
        z0 = z[1, right_index]
        accumulator[1] = _macc(modulus, accumulator[1], widemul(dx0, z0))
        for s in 2:n_channels
          dxs = _msub(modulus, weighted[s, left, i], weighted[s, left, j])
          accumulator[s] = _macc(modulus, accumulator[s],
            widemul(dx0, z[s, right_index]) + widemul(dxs, z0))
        end
      end
      factor = _mmul(modulus, u[a, i], inverse_totals[d])
      exponential_index = types.valid[a, d]
      for s in 1:n_channels
        z[s, exponential_index] = _mmul(modulus, factor, _redc(modulus, accumulator[s]))
      end
    end
  end
  out
end

"""
Cauchy kernels `u_b^2/(u_a+u_b)` for every pair of edge types whose costs fit
together in the degree set, at every fixed point, or `nothing` if the table
would exceed `budget` entries. They do not depend on the degree, so the table
replaces one batched inversion per degree and fixed point.
"""
function _modular_kernels(modulus::_Modulus, types::_ModularTypes, u, weight_squared;
  budget=2^24)
  n_types, n_colors = size(u)
  n_types^2 * n_colors <= budget || return nothing
  pairs = [
    (a, b) for b in 1:n_types for a in 1:n_types
                                  if types.valid[a, types.cost_index[b]] != 0
  ]
  kernels = zeros(UInt64, n_types, n_types, n_colors)
  sums, scratch = Vector{UInt64}(undef, length(pairs)), UInt64[]
  for i in 1:n_colors
    for (k, (a, b)) in enumerate(pairs)
      sums[k] = _madd(modulus, u[a, i], u[b, i])
    end
    _minv!(modulus, sums, scratch)
    for (k, (a, b)) in enumerate(pairs)
      kernels[a, b, i] = _mmul(modulus, weight_squared[b, i], sums[k])
    end
  end
  kernels
end

"""Bytes of recursion storage per channel, used to bound peak memory."""
function _modular_channel_bytes(types::_ModularTypes, n_colors)
  8 * (
    length(types.vectors) * n_colors + sum(types.sizes; init=0) * n_colors +
    sum((types.sizes[a] for a in types.group_type); init=0)
  )
end

"""Balanced rational reconstruction of `r mod modulus`, or `nothing`."""
function _rational_reconstruction(r::BigInt, modulus::BigInt)
  bound = isqrt(modulus ÷ 2)
  r0, r1 = modulus, mod(r, modulus)
  s0, s1 = big(0), big(1)
  while r1 > bound
    q = r0 ÷ r1
    r0, r1 = r1, r0 - q * r1
    s0, s1 = s1, s0 - q * s1
  end
  (iszero(s1) || abs(s1) > bound) && return nothing
  value = r1 // s1
  denominator(value) == abs(s1) || return nothing
  value
end

"""
    _ModularPlan

What to compute for a list of curve classes. `vectors` is their downward
closure, with anticanonical degrees `chern` and the basis pairs `pairs` whose
two-point invariants the grading allows. Classes in `requested` are returned.
Those in `localized` are localized; the classes in `determined` follow from
smaller ones by associativity, in increasing order. The recursion localizes
over `types`, for insertions from `sources`, with `requests` as in
[`GromovWittenFlags._modular_root_sums`](@ref).
"""
struct _ModularPlan
  vectors::Vector{Vector{Int}}
  inner_splits::Vector{Vector{NTuple{2,Int}}}
  chern::Vector{Int}
  pairs::Vector{Vector{NTuple{2,Int}}}
  requested::Vector{Int}
  localized::Vector{Int}
  determined::Vector{Int}
  types::_ModularTypes
  sources::Vector{Int}
  requests::Vector{Vector{NTuple{3,Int}}}
end

"""
    _modular_plan(data, geometry, modulus, classical, selected, dim, c, weights,
      beta_list; memory)

Decide by rank computations modulo one prime which classes to localize.
`classical` holds the products with divisors, or is `nothing` if there is only
one divisor. Every class is localized if the tables of two-point invariants of
the downward closure do not fit in `memory`.
"""
function _modular_plan(@nospecialize(data::_GWData), geometry::_ModularGeometry,
  modulus::_Modulus, classical, selected, dim, c, weights, beta_list; memory)
  codimensions = geometry.codimensions[geometry.active[selected]]
  allowed(beta) =
    _quantum_pairs(codimensions, Base.Checked.checked_add(dim - 1, _curve_degree(c, beta)))
  betas = [
    beta for beta in beta_list if
    !all(iszero, beta) && !iszero(_curve_degree(c, beta)) && !isempty(allowed(beta))
  ]
  vectors, index, _, inner = _degree_set(length(c), betas)
  chern = [_curve_degree(c, v) for v in vectors]
  pairs = [all(iszero, v) ? NTuple{2,Int}[] : allowed(v) for v in vectors]
  requested = [index[beta] for beta in betas]
  associative =
    classical !== nothing &&
    2 * sizeof(UInt64) * length(vectors) * length(selected)^2 <= memory
  localized, determined = Int[], Int[]
  needed = falses(length(vectors))
  needed[requested] .= true
  for d in length(vectors):-1:2
    needed[d] && !isempty(pairs[d]) || continue
    if associative &&
      _associativity_system(modulus, classical, vectors[d], pairs[d]) !== nothing
      push!(determined, d)
      for (left, _) in inner[d]
        needed[left] = true
      end
    else
      push!(localized, d)
    end
  end
  reverse!(localized)
  reverse!(determined)
  types = _modular_types(data, geometry, vectors[localized], weights)
  sources = _branch_pair_sources(
    unique(reduce(vcat, pairs[localized];
      init=NTuple{2,Int}[])),
  )
  channel = Dict(source => k for (k, source) in enumerate(sources))
  requests = [NTuple{3,Int}[] for _ in types.vectors]
  output = 0
  for d in localized, (i, j) in pairs[d]
    source, other = haskey(channel, j) ? (j, i) : (i, j)
    output += 1
    push!(requests[types.index[vectors[d]]], (output, selected[other], channel[source]))
  end
  _ModularPlan(vectors, inner, chern, pairs, requested, localized, determined, types,
    sources, requests)
end

"""
Two-point invariants of the localized classes of a plan, concatenated in the
order of `plan.localized` and `plan.pairs`. Insertion channels are split into
batches whose recursion arrays fit in `memory` bytes.
"""
function _modular_localized(modulus::_Modulus, geometry::_ModularGeometry,
  plan::_ModularPlan, edges, evaluation::_ModularEvaluation, selected, memory)
  n_out = sum(d -> length(plan.pairs[d]), plan.localized; init=0)
  invariants = zeros(UInt64, n_out)
  n_out == 0 && return invariants
  sources = plan.sources
  batch = max(1, memory ÷ _modular_channel_bytes(plan.types, geometry.colors) - 1)
  for first_source in 1:batch:length(sources)
    chosen = first_source:min(length(sources), first_source + batch - 1)
    marks = evaluation.table[:, selected[sources[chosen]]]
    shifted = [
      NTuple{3,Int}[
        (o, col, ch - first(chosen) + 1) for (o, col, ch) in r if ch in chosen
      ] for r in plan.requests
    ]
    partial = _modular_root_sums(
      modulus, plan.types, edges, evaluation, marks, shifted, n_out
    )
    invariants .= _madd.(Ref(modulus), invariants, partial)
  end
  invariants
end

"""
Two-point invariants of the requested classes of a plan, in their order, from
the output of [`GromovWittenFlags._modular_localized`](@ref). The determined
classes are solved for in increasing order, so all smaller ones are known.
"""
function _modular_requested(modulus::_Modulus, classical, plan::_ModularPlan, localized)
  values = Dict{Int,Vector{UInt64}}()
  offset = 0
  for d in plan.localized
    values[d] = localized[(offset + 1):(offset + length(plan.pairs[d]))]
    offset += length(plan.pairs[d])
  end
  if !isempty(plan.determined)
    two_point = Dict(
      d => _modular_two_point(modulus, classical, plan.pairs[d], values[d]) for
      d in plan.localized
    )
    for d in plan.determined
      system = _associativity_system(modulus, classical, plan.vectors[d], plan.pairs[d])
      system === nothing && error("associativity is singular modulo a prime")
      values[d] = _solve_associativity(modulus, classical, system, plan.vectors, plan.chern,
        plan.inner_splits[d], two_point)
      two_point[d] = _modular_two_point(modulus, classical, plan.pairs[d], values[d])
    end
  end
  reduce(vcat, (values[d] for d in plan.requested); init=UInt64[])
end

"""
    _modular_quantum_values(data, dim, c, weights, beta_list; memory, progress)

Compute residues of the classical pairings and all requested two-point
invariants for independent (torus point, prime) runs. Classes that
associativity determines are solved for within each run, from the localized
ones. Values reconstructed from the earlier runs must agree with every
residue of the next run, at a different torus point and prime; otherwise
another run is added. The invariants are constant in the torus, so a
torus-dependent error cannot pass.
Return `(active, metric, classical, selected, invariants, runs, determined)`
with exact rational matrices on the active classes, a dictionary from curve
class to values in `_quantum_pairs` order, and the number of classes, requested
or not, that associativity determined. `memory` bounds, in bytes, the recursion
arrays and separately the two-point tables used by associativity; if the
latter do not fit, every class is localized.
"""
function _modular_quantum_values(@nospecialize(data::_GWData), dim::Int, c, weights,
  beta_list;
  memory=2^30, progress=nothing, max_runs=12)
  active = findall(<=(dim), data.codimensions)
  geometry = _modular_geometry(data, c, weights, active)
  _modular_quantum_values(data, geometry, dim, c, weights, beta_list;
    memory, progress, max_runs)
end

function _modular_quantum_values(@nospecialize(data), geometry::_ModularGeometry,
  dim, c, weights, beta_list; memory, progress, max_runs)
  active = geometry.active
  n_classes = length(active)
  codims = geometry.codimensions[active]
  metric_pattern = [
    (row, column) for row in 1:n_classes for
    column in row:n_classes if codims[row] + codims[column] == dim
  ]
  chern_pattern = [
    (row, column) for row in 1:n_classes for
    column in row:n_classes if codims[row] + codims[column] == dim - 1
  ]
  selected = nothing
  plan = nothing
  residues = Vector{Vector{UInt64}}()
  primes = UInt64[]
  seed = -1
  started = time_ns()
  while length(residues) < max_runs
    seed += 1
    seed < 32 || error("modular localization encountered poles at every torus point")
    prime = _modular_prime(length(residues) + 1)
    modulus = _Modulus(prime)
    coordinates = _torus_coordinates(length(data.generators), seed)
    run = try
      values, fibers = _modular_values(geometry, coordinates)
      evaluation = _modular_evaluation(geometry, modulus, coordinates, values, fibers)
      metric, chern = _modular_classical(modulus, geometry, evaluation, dim)
      profile = if weights === nothing
        collect(1:n_classes)
      else
        _modular_rank_profile(modulus, metric)
      end
      selected === nothing && (selected = profile)
      profile == selected || error("modular basis selection differs between primes")
      products = if plan === nothing ? length(c) > 1 : !isempty(plan.determined)
        _modular_products(modulus, geometry, evaluation, metric, selected, dim)
      else
        nothing
      end
      if plan === nothing
        plan = _modular_plan(data, geometry, modulus, products, selected, dim, c, weights,
          beta_list; memory)
      end
      edges = _modular_edges(
        modulus, geometry, plan.types, values, fibers, evaluation.euler
      )
      localized = _modular_localized(modulus, geometry, plan, edges, evaluation, selected,
        memory)
      invariants = _modular_requested(modulus, products, plan, localized)
      vcat([metric[row, column] for (row, column) in metric_pattern],
        [chern[row, column] for (row, column) in chern_pattern], invariants)
    catch exception
      exception isa _LocalizationPole || rethrow()
      nothing
    end
    run === nothing && continue
    push!(residues, _mfrom.(Ref(modulus), run))
    push!(primes, prime)
    progress === nothing || progress((phase=:modular_run, run=length(residues), seed,
      seconds=(time_ns() - started) / 1e9))
    length(residues) >= 2 || continue
    recovered = _modular_recover(residues, primes)
    recovered === nothing && continue
    n_metric, n_chern = length(metric_pattern), length(chern_pattern)
    metric, chern = zeros(_BigRational, n_classes, n_classes),
    zeros(_BigRational, n_classes, n_classes)
    for (k, (row, column)) in enumerate(metric_pattern)
      metric[row, column] = metric[column, row] = recovered[k]
    end
    for (k, (row, column)) in enumerate(chern_pattern)
      chern[row, column] = chern[column, row] = recovered[n_metric + k]
    end
    invariants = Dict{Vector{Int},Vector{_BigRational}}()
    offset = n_metric + n_chern
    for d in plan.requested
      n_pairs = length(plan.pairs[d])
      invariants[plan.vectors[d]] = recovered[(offset + 1):(offset + n_pairs)]
      offset += n_pairs
    end
    return (; active, metric, classical=chern, selected, invariants, runs=length(residues),
      determined=length(plan.determined))
  end
  error("modular reconstruction did not stabilize after $max_runs runs")
end

"""
Reconstruct rationals from all but the last run and require agreement with
the last run's residues. Return `nothing` if any entry fails.
"""
function _modular_recover(residues, primes)
  modulus = big(1)
  combined = zeros(BigInt, length(first(residues)))
  for (run, p) in zip(residues[1:(end - 1)], primes[1:(end - 1)])
    inverse = invmod(mod(modulus, p), big(p))
    for k in eachindex(combined)
      correction = mod((big(run[k]) - combined[k]) * inverse, p)
      combined[k] += modulus * correction
    end
    modulus *= p
  end
  check, p = last(residues), big(last(primes))
  values = Vector{_BigRational}(undef, length(combined))
  for k in eachindex(combined)
    value = _rational_reconstruction(combined[k], modulus)
    value === nothing && return nothing
    mod(numerator(value) * invmod(denominator(value), p), p) == check[k] || return nothing
    values[k] = value
  end
  values
end
