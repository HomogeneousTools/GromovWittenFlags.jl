@testset "Elimination modulo a prime" begin
  modulus = GWF._Modulus(GWF._modular_prime(1))
  matrix = [0 2 1; 0 4 2; 3 1 0; 3 3 1; 1 1 1]
  residues = GWF._mto.(Ref(modulus), matrix)
  span = GWF._ModularSpan(3)
  @test [GWF._keep_independent!(span, modulus, row) for row in eachrow(residues)] ==
    [true, false, true, false, true]
  inverse = GWF._span_inverse(span)
  product = [
    reduce((x, y) -> GWF._madd(modulus, x, y),
      GWF._mmul.(Ref(modulus), inverse[i, :], residues[[1, 3, 5], j])) for
    i in 1:3, j in 1:3
  ]
  @test product == [i == j ? modulus.one : zero(UInt64) for i in 1:3, j in 1:3]
end

# Quantum multiplications by divisors, over the rationals and by the branch
# backend, which does not use associativity. Return the number of nonzero
# commutators of two positive classes and of degrees where the sum of all
# commutators does not vanish.
function associativity_defects(X, bundle, top)
  data = GWF._gw_data(X)
  dim, c, weights = GWF._complete_intersection_data(data, bundle)
  active = findall(<=(dim), data.codimensions)
  metric, _ = GWF._classical_matrices(data, dim, c, weights; classes=active)
  selected = GWF._independent_indices(metric)
  indices, inverse = active[selected], inv(metric[selected, selected])
  n, codimensions = length(indices), data.codimensions[indices]
  classes = data.representatives[indices]
  divisors = map(marked_nodes(X)) do node
    divisor = data.generators[node]
    inverse * [
      if codimensions[a] + codimensions[b] == dim - 1
        gromov_witten_invariant(X, [classes[a], classes[b], divisor], zero(c); bundle)
      else
        zero(QQ)
      end for a in 1:n, b in 1:n
    ]
  end
  vectors, _, _, splits = GWF._degree_set(length(c), [top])
  operators = map(vectors) do beta
    invariants = zeros(QQ, n, n)
    pairs = GWF._quantum_pairs(codimensions, dim - 1 + sum(c .* beta))
    if !all(iszero, beta) && !isempty(pairs)
      values = GWF._checked_pair_block(data, indices, pairs, beta, weights;
        algorithm=:branches)
      for ((i, j), value) in zip(pairs, values)
        invariants[i, j] = invariants[j, i] = value
      end
    end
    inverse * invariants
  end
  operator(k, d) = d == 1 ? divisors[k] : vectors[d][k] * operators[d]
  commutator(k, l, d, e) = operator(k, d) * operator(l, e) - operator(l, e) * operator(k, d)
  quadratic = defects = 0
  for d in eachindex(vectors), k in eachindex(c), l in 1:(k - 1)
    total = commutator(k, l, 1, d)
    d == 1 || (total += commutator(k, l, d, 1))
    for (left, right) in splits[d]
      term = commutator(k, l, left, right)
      quadratic += !iszero(term)
      total += term
    end
    defects += !iszero(total)
  end
  quadratic, defects
end

@testset "Associativity of ambient quantum products" begin
  P1, P2 = projective_space(1), projective_space(2)
  surface, fourfold = product(P1, P2), product(P2, P2)
  # The ambient pairing is degenerate for all of these bundles. The first
  # Chern class is positive, negative or zero on a ray of curves.
  for (X, degrees, top) in [
    (fourfold, [[1, 1], [1, 0]], [2, 2]),
    (surface, [[3, 1]], [1, 2]),
    (fourfold, [[3, 1]], [1, 2]),
  ]
    bundle = sum(line_bundle(X, degree) for degree in degrees)
    quadratic, defects = associativity_defects(X, bundle, top)
    @test quadratic > 0 && defects == 0
  end
end

@testset "Curve classes determined by associativity" begin
  # Localizing every class, which happens without memory for the tables,
  # gives the same invariants.
  function determined(X, betas=nothing; bundle=nothing)
    data = GWF._gw_data(X)
    dim, c, weights = GWF._complete_intersection_data(data, bundle)
    betas === nothing && (betas = last(GWF._fano_curve_classes(dim, c)))
    result, localized = (
      GWF._modular_quantum_values(data, dim, c, weights, betas; memory) for
      memory in (2^30, 1)
    )
    @test localized.determined == 0
    @test result.invariants == localized.invariants
    @test result.selected == localized.selected
    result.determined
  end
  P1, P2 = projective_space(1), projective_space(2)
  X = product(product(P1, P1), P2)
  # One divisor has no commutators.
  @test determined(Gr(2, 5)) == 0
  @test determined(partial_flag_variety("A3", 1:3)) == 16
  @test determined(partial_flag_variety("B2", 1:2)) == 3
  @test determined(X; bundle=line_bundle(X, [1, 1, 1])) == 15
  # Divisors do not generate the cohomology of a quadric fourfold.
  Y = product(P1, Gr(2, 4))
  @test determined(Y; bundle=line_bundle(Y, [1, 1])) == 5
  # A single class still needs the smaller ones, also if their anticanonical
  # degrees are zero or negative.
  S, F = product(P1, P2), product(P2, P2)
  @test determined(X, [[1, 1, 1]]; bundle=line_bundle(X, [1, 1, 1])) == 3
  @test determined(F, [[2, 2]]; bundle=line_bundle(F, [3, 1])) == 3
  @test determined(S, [[1, 2], [0, 1]]; bundle=line_bundle(S, [3, 1])) == 1
  # The dual of the rank three tautological bundle is an extension.
  V = flag_variety(5, [1, 3])
  U = tautological_bundles(V)
  twist = ConvexEulerTwist(
    dual(U[1]) + dual(U[2]); certificate="U3 dual is globally generated"
  )
  @test determined(V; bundle=twist) == 3
end
