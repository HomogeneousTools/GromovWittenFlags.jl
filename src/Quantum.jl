"""
    _classical_matrices(data, dim, chern_coordinates, weights; classes=nothing)

Return `(metric, chern_pairing)` in the ordered Schubert classes requested by
`classes`, which must contain distinct ambient Schubert-class indices;
the default retains the full ambient indexing. Both matrix axes are indexed
by positions in this list. `dim`,
`chern_coordinates`, and `weights` describe the validated target, rather than
necessarily its ambient variety.
At each of two torus points, Schubert restrictions and the Euler density are
computed once and reused for every entry. Codimension gates exclude classes
that cannot contribute on the target. The returned matrices are symmetric.
"""
function _classical_matrices(data::_GWData, dim::Int, c, weights; classes=nothing)
  class_indices =
    classes === nothing ? collect(eachindex(data.representatives)) :
    collect(Int, classes)
  allunique(class_indices) ||
    throw(ArgumentError("Schubert class indices must be distinct"))
  active = filter(index -> data.codimensions[index] <= dim, class_indices)
  positions = zeros(Int, length(data.representatives))
  for (position, index) in enumerate(class_indices)
    positions[index] = position
  end
  metric_pairs = [
    (i, j) for i in eachindex(active) for j in i:length(active)
    if data.codimensions[active[i]] + data.codimensions[active[j]] == dim
  ]
  chern_pairs = [
    (i, j) for i in eachindex(active) for j in i:length(active)
    if data.codimensions[active[i]] + data.codimensions[active[j]] == dim - 1
  ]
  divisors = [
    (degree, _class_index(data, data.generators[node]))
    for (node, degree) in zip(marked_nodes(data.variety), c) if !iszero(degree)
  ]
  _checked_torus_evaluations(data, weights) do evaluations
    map(evaluations) do evaluation
      T = eltype(evaluation.point)
      n = length(class_indices)
      metric = zeros(T, n, n)
      chern = zeros(T, n, n)
      table = _restriction_table(evaluation, active)
      for color in eachindex(data.representatives)
        density = inv(evaluation.vertex_euler[color])
        chern_value = sum(
          coefficient * _billey(evaluation, index, color)
          for (coefficient, index) in divisors; init=zero(T))
        for (pairs, matrix, multiplier) in ((metric_pairs, metric, density),
          (chern_pairs, chern, density * chern_value))
          iszero(multiplier) && continue
          for (i, j) in pairs
            value = table[color, i] * table[color, j]
            iszero(value) && continue
            a, b = positions[active[i]], positions[active[j]]
            matrix[a, b] += multiplier * value
            a == b || (matrix[b, a] = matrix[a, b])
          end
        end
      end
      metric, chern
    end
  end
end

"""
    _compact_beta_vectors(coefficients, bound)

Enumerate nonnegative integer vectors of weighted degree at most `bound`.
All coefficients must be strictly positive, ensuring a finite list. Results
are ordered by total coordinate sum, then lexicographically, with zero first.
"""
function _compact_beta_vectors(coefficients::Vector{Int}, bound::Int)
  result = Vector{Vector{Int}}()
  current = zeros(Int, length(coefficients))
  _append_curve_vectors!(result, current, coefficients, 1, bound)
  sort!(result; by=beta -> (sum(beta), beta))
end

"""
    _append_curve_vectors!(result, current, coefficients, position, remaining)

Append owned curve vectors with weighted degree at most the remaining budget.
The prefix before `position` is fixed; the worker overwrites the remaining
coordinates of `current`. Coefficients must be positive. Copying only complete
vectors preserves result ownership without allocating at each search branch.
"""
function _append_curve_vectors!(
  result, current, coefficients, position::Int, remaining::Int
)
  if position > length(coefficients)
    push!(result, copy(current))
    return nothing
  end
  for value in 0:(remaining ÷ coefficients[position])
    current[position] = value
    _append_curve_vectors!(result, current, coefficients, position + 1,
      remaining - value * coefficients[position])
  end
  nothing
end

"""Enumerate ambient Fano degrees from validated target data without expanding bundle weights again."""
function _fano_curve_classes(dim::Int, coefficients)
  any(<(0), coefficients) && throw(
    ArgumentError(
      "automatic curve enumeration requires nef first Chern class; supply explicit betas"
    ),
  )
  index = foldl(gcd, coefficients; init=0)
  all(iszero, coefficients) && return index, [zeros(Int, length(coefficients))]
  any(iszero, coefficients) && throw(
    ArgumentError(
      "automatic curve enumeration is unbounded in a zero Chern direction; supply explicit betas"
    ),
  )
  index, _compact_beta_vectors(coefficients, dim + 1)
end

"""
    fano_curve_classes(X; bundle=nothing)
    fano_curve_classes(Z::ZeroLocus)

Return the tuple `(index::Int, betas::Vector{Vector{Int}})` for the flag variety
or homogeneous zero locus.
For strictly positive first Chern coordinates, enumerate every nonnegative
ambient curve class with first Chern degree at most `dimension + 1`, including
zero. Each owned curve vector uses compact `marked_nodes` order. Results are
ordered by total coordinate sum, then lexicographically. The index is the gcd
of the ambient first Chern coordinates, rather than their vector or necessarily
the intrinsic Fano index of a zero locus.
If all coordinates vanish, return `(0, [zero_class])`. Mixed zero and positive, or
negative, coordinates require explicit `betas` in
[`small_quantum_multiplication`](@ref).

# Examples
```jldoctest
julia> fano_curve_classes(projective_space(2))
(3, [[0], [1]])

julia> index, betas = fano_curve_classes(product(projective_space(1), projective_space(2)));

julia> index
1

julia> [1, 0] in betas && [0, 1] in betas
true
```
"""
function fano_curve_classes(X::PartialFlagVariety; bundle=nothing)
  data = _gw_data(X)
  dim, c, _ = _complete_intersection_data(data, bundle)
  _fano_curve_classes(dim, c)
end

"""
    small_quantum_multiplication(X; bundle=nothing, betas=nothing,
        algorithm=:trees, progress=nothing, arithmetic=:rational, workers=0,
        worker_heap_size=nothing, checkpoint=nothing, torus_seeds=(0, 3), max_primes=256)
    small_quantum_multiplication(Z::ZeroLocus; betas=nothing, kwargs...)

Compute the flag-ambient projection of small quantum multiplication by the
target's first Chern class. Return a named tuple with these fields:

- `matrix`: a square matrix of exact [`NovikovPolynomial`](@ref)s. Columns are
  input classes and rows are output coefficients in `basis` order.
- `grading`: a diagonal matrix with entries `codimension - dimension/2`.
- `basis`: ambient Schubert representatives whose restrictions form the chosen basis.
- `metric`: their exact intersection pairing on the target.

All returned arrays, basis words, and polynomial dictionaries are owned by
the caller. [`evaluate`](@ref) specializes Novikov variables; broadcasting
`evaluate.(result.matrix)` sets every variable to one.

For a zero locus, ambient Schubert restrictions are reduced modulo the radical
of the intersection pairing. Quantum products of ambient classes are ambient,
but nonambient cohomology is excluded. Grading is complex
codimension minus half the target dimension.

Explicit `betas` define a finite truncation: include zero for the classical
term; duplicates are ignored. Otherwise [`fano_curve_classes`](@ref) supplies
the finite list. The defining bundle must satisfy the supported Euler-twist
weight condition, or be a `ConvexEulerTwist` with a geometric convexity
certificate. In the latter case the supplied graded class is used only to
compute the full signed index of the actual bundle.

Set `algorithm=:branches` to resum rooted branches by power-series recursion;
the default `:trees` uses explicit graph enumeration. `progress` may be a
callback receiving degree/state information from the branch backend.

Set `algorithm=:modular` for the fastest backend. One branch recursion covers
all curve classes that need localization at once, with all insertions as linear
channels, modulo primes just below `2^62`. In Picard rank at least two,
associativity determines most other classes from smaller ones. Each run uses a
new torus point and a new prime. Rationals reconstructed from the earlier runs
must reproduce every residue of the next run, so the result, like the default,
agrees at two independent torus points; this is a consistency check, not a proof.
The recursion arrays, and the tables for associativity, use at most about 1 GiB
each at a time.

Set `arithmetic=:certified` to use the branch backend over independent prime
fields, with proved denominator and magnitude bounds and deterministic rational
recovery. `workers` selects a bounded Distributed process pool, `checkpoint`
selects an atomic TOML checkpoint directory, and `torus_seeds` selects two
distinct nonsingular exact specializations. The result additionally contains
`certification` records. See [`certified_pair_invariants`](@ref) for checkpoint
semantics. `worker_heap_size` is a per-worker GC hint, not a hard memory limit.

# Examples
```jldoctest
julia> result = small_quantum_multiplication(projective_space(1));

julia> evaluate.(result.matrix) == [0 2; 2 0]
true

julia> evaluate(result.matrix[1, 2], (3,))
6//1
```
"""
function small_quantum_multiplication(X::PartialFlagVariety; bundle=nothing, betas=nothing,
  algorithm=:trees, progress=nothing, arithmetic=:rational, workers=0,
  worker_heap_size=nothing, checkpoint=nothing, torus_seeds=(0, 3), max_primes=256)
  _small_quantum_multiplication(_gw_data(X), bundle, betas; algorithm, progress,
    arithmetic, workers, worker_heap_size, checkpoint, torus_seeds, max_primes)
end

"""Validate target and curve inputs before constructing intersection matrices."""
function _small_quantum_multiplication(@nospecialize(data::_GWData), bundle, betas;
  algorithm=:trees, progress=nothing, arithmetic=:rational, workers=0,
  worker_heap_size=nothing, checkpoint=nothing, torus_seeds=(0, 3), max_primes=256)
  algorithm == :modular || _check_localization_algorithm(algorithm)
  arithmetic in (:rational, :certified) ||
    throw(ArgumentError("unknown arithmetic: $arithmetic"))
  if arithmetic == :rational
    (
      workers == 0 && checkpoint === nothing && worker_heap_size === nothing &&
      torus_seeds == (0, 3) && max_primes == 256
    ) ||
      throw(
        ArgumentError(
          "worker, checkpoint, seed and prime options require arithmetic=:certified"
        ),
      )
  end
  dim, c, weights = _complete_intersection_data(data, bundle)
  beta_list = if betas === nothing
    last(_fano_curve_classes(dim, c))
  else
    unique([_normalize_beta(data, beta) for beta in betas])
  end
  if arithmetic == :certified
    algorithm == :modular &&
      throw(ArgumentError("algorithm=:modular uses its own modular arithmetic"))
    torus_seeds = _torus_seeds(torus_seeds)
    max_primes isa Integer && max_primes > 0 ||
      throw(ArgumentError("max_primes must be positive"))
    certificates = Dict{String,Any}[]
    result = _cert_with_pool(workers; worker_heap_size) do pool
      pair_evaluator =
        (classes, pairs, beta) -> begin
          result = _cert_pair_block(data, classes, pairs, beta, weights, pool;
            checkpoint, torus_seeds, progress, max_primes)
          push!(certificates, result.certificate)
          result.values
        end
      _quantum_multiplication(Val(picard_rank(data.variety)), data, dim, c, weights,
        beta_list; algorithm=:branches, progress, pair_evaluator)
    end
    return merge(result, (; certification=certificates))
  end
  _quantum_multiplication(Val(picard_rank(data.variety)), data, dim, c, weights,
    beta_list; algorithm, progress)
end

"""
Basis pairs `(i, j)`, `i <= j`, of positive codimensions summing to `required`.
These are the two-point invariants entering one quantum coefficient.
"""
_quantum_pairs(codimensions, required) = [
  (i, j) for i in eachindex(codimensions) for j in i:length(codimensions)
  if codimensions[i] > 0 && codimensions[j] > 0 &&
    codimensions[i] + codimensions[j] == required
]

"""
    _quantum_multiplication(Val(P), data, dim, c, weights, beta_list)

Assemble multiplication degree by degree. The small integral metric is
inverted exactly once; each curve class then raises an index of its sparse
block of two-point invariants, touching only the columns of its nonzero
entries. Sparse polynomial terms are added after this product, avoiding
repeated polynomial copies. `P` specializes the Novikov rank.
"""
function _quantum_multiplication(::Val{P}, @nospecialize(data::_GWData), dim::Int, c,
  weights, beta_list; algorithm=:trees, progress=nothing, pair_evaluator=nothing) where {P}
  if algorithm == :modular
    modular = _modular_quantum_values(data, dim, c, weights, beta_list; progress)
    active, selected = modular.active, modular.selected
    metric_active, classical_active = modular.metric, modular.classical
    weights === nothing || selected == _independent_indices(metric_active) ||
      error("modular basis selection differs from the exact selection")
    pair_evaluator = (_, _, beta) -> modular.invariants[beta]
  else
    # Higher-codimension restrictions vanish on the target. Omit their zero rows
    # before integration and exact elimination, while retaining every fixed point.
    active = findall(degree -> degree <= dim, data.codimensions)
    metric_active, classical_active = _classical_matrices(data, dim, c, weights;
      classes=active)
    selected = if weights === nothing
      collect(eachindex(active))
    else
      _independent_indices(metric_active)
    end
  end
  indices = active[selected]
  metric = metric_active[selected, selected]
  classical = classical_active[selected, selected]
  basis = [_owned_schubert(data, data.representatives[i]) for i in indices]
  n = length(indices)
  identity = [_BigRational(i == j) for i in 1:n, j in 1:n]
  inverse = lu(metric) \ identity
  matrix = [zero(NovikovPolynomial{P}) for _ in 1:n, _ in 1:n]
  for beta in beta_list
    values = if all(iszero, beta)
      inverse * classical
    else
      c_beta = _curve_degree(c, beta)
      iszero(c_beta) && continue
      pairs = _quantum_pairs(data.codimensions[indices],
        Base.Checked.checked_add(dim - 1, c_beta))
      isempty(pairs) && continue
      invariants = if pair_evaluator === nothing
        _checked_pair_block(data, indices, pairs, beta, weights; algorithm, progress)
      else
        pair_evaluator(indices, pairs, beta)
      end
      # The block is symmetric: entry (i, j) feeds column j, entry (j, i) column i.
      product = zeros(_BigRational, n, n)
      for ((i, j), invariant) in zip(pairs, invariants)
        value = c_beta * invariant
        iszero(value) && continue
        for row in 1:n
          product[row, j] += inverse[row, i] * value
          i == j || (product[row, i] += inverse[row, j] * value)
        end
      end
      product
    end
    for column in 1:n, row in 1:n
      iszero(values[row, column]) && continue
      _add_novikov_term!(matrix[row, column], beta, values[row, column])
    end
  end
  grading = Diagonal([(2 * data.codimensions[i] - dim)//2 for i in indices])
  (; matrix, grading, basis, metric)
end

fano_curve_classes(Z::ZeroLocus) =
  fano_curve_classes(ambient_variety(Z); bundle=defining_bundle(Z))

function small_quantum_multiplication(Z::ZeroLocus; betas=nothing,
  algorithm=:trees, progress=nothing, kwargs...)
  small_quantum_multiplication(ambient_variety(Z); bundle=defining_bundle(Z), betas,
    algorithm, progress, kwargs...)
end
