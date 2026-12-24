@testset "Montgomery arithmetic and reconstruction" begin
  p = GWF._modular_prime(1)
  @test p == GWF._modular_prime(1) && GWF._modular_prime(2) < p < UInt64(1) << 62
  modulus = GWF._Modulus(p)
  residue(x) = GWF._mfrom(modulus, x)
  values = [rand(UInt64(0):(p - 1)) for _ in 1:200]
  for (a, b) in zip(values, reverse(values))
    x, y = GWF._mto(modulus, Int128(a)), GWF._mto(modulus, Int128(b))
    @test residue(GWF._mmul(modulus, x, y)) == mod(big(a) * b, p)
    @test residue(GWF._madd(modulus, x, y)) == mod(big(a) + b, p)
    @test residue(GWF._msub(modulus, x, y)) == mod(big(a) - b, p)
    iszero(a) || @test residue(GWF._mmul(modulus, x, GWF._minv(modulus, x))) == 1
  end
  @test_throws GWF._LocalizationPole GWF._minv(modulus, zero(UInt64))
  # Lazy accumulation of many products needs one final reduction.
  total = zero(UInt128)
  for (a, b) in zip(values, reverse(values))
    total = GWF._macc(modulus, total,
      widemul(GWF._mto(modulus, Int128(a)), GWF._mto(modulus, Int128(b))))
  end
  @test residue(GWF._redc(modulus, total)) == mod(sum(big(a) * b for (a, b) in
                               zip(values, reverse(values))), p)
  M = big(p) * GWF._modular_prime(2)
  for x in (0//1, 17//4, -546180084000000//1, -3//7)
    r = mod(numerator(x) * invmod(denominator(x), M), M)
    @test GWF._rational_reconstruction(r, M) == x
  end
end

@testset "Modular quantum multiplication" begin
  same(a, b) =
    a.basis == b.basis && a.metric == b.metric && a.grading == b.grading &&
    a.matrix == b.matrix
  targets = Any[
    projective_space(2), Gr(2, 4), product(projective_space(1), projective_space(2)),
    full_flag_variety(TypeA{2}), full_flag_variety(TypeB{2}),
    zero_locus(line_bundle(projective_space(5), 3)),
    zero_locus("2040.88"), zero_locus("40G1.5x337"), zero_locus("H1.5"),
  ]
  for X in targets
    @test same(small_quantum_multiplication(X; algorithm=:modular),
      small_quantum_multiplication(X; algorithm=:branches))
  end
  P1 = projective_space(1)
  @test small_quantum_multiplication(P1; betas=[[0], [1], [1]], algorithm=:modular).matrix ==
    small_quantum_multiplication(P1).matrix

  # Negative graded splittings use the signed edge index.
  F = flag_variety(4, [1, 3])
  L, B = tautological_bundles(F)
  twist = ConvexEulerTwist(dual(L) + dual(B);
    certificate="U3 dual is globally generated; a regular section cuts out P2")
  @test same(
    small_quantum_multiplication(F; bundle=twist, betas=[[0, 0], [1, 0]],
      algorithm=:modular),
    small_quantum_multiplication(F; bundle=twist, betas=[[0, 0], [1, 0]]))

  # Splitting the insertion channels into batches changes no residue. Without
  # memory for the tables of associativity every class is localized.
  Z = zero_locus("40G1.5x337")
  data = GWF._gw_data(ambient_variety(Z))
  dim, c, weights = GWF._complete_intersection_data(data, defining_bundle(Z))
  betas = last(GWF._fano_curve_classes(dim, c))
  whole = GWF._modular_quantum_values(data, dim, c, weights, betas)
  batched = GWF._modular_quantum_values(data, dim, c, weights, betas; memory=1)
  @test whole.invariants == batched.invariants && whole.metric == batched.metric
  @test whole.determined == 14 && batched.determined == 0

  @test_throws ArgumentError small_quantum_multiplication(P1; algorithm=:modular,
    arithmetic=:certified)
  @test_throws ArgumentError gromov_witten_invariant(P1, [point_class(P1)], [1];
    algorithm=:modular)
end
