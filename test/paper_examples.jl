@testset "arXiv:2609.21914 examples" begin
  q = NovikovPolynomial{1}(Dict((1,) => 1))

  @testset "Example 6.1: cubic fourfold" begin
    @info "Fourfold regression: cubic"
    X = projective_space(5)
    result = small_quantum_multiplication(zero_locus(line_bundle(X, 3)))
    @test result.matrix == [
      0 0 18 * q 0 0
      3 0 0 45 * q 0
      0 3 0 0 18 * q
      0 0 3 0 0
      0 0 0 3 0
    ]
  end

  @testset "Example 6.5: ordinary Gushel--Mukai fourfold" begin
    @info "Fourfold regression: Gushel–Mukai"
    X = Gr(2, 5)
    bundle = line_bundle(X, 1) + line_bundle(X, 2)
    result = small_quantum_multiplication(zero_locus(bundle))
    @test result.matrix == [
      0 12 * q 0 0 96 * q^2 0
      2 0 12 * q 20 * q 0 48 * q^2
      0 2 0 0 8 * q 0
      0 2 0 0 16 * q 0
      0 0 2 3 0 6 * q
      0 0 0 0 4 0
    ]
  end

  @testset "Example 6.7: quartic fourfold" begin
    @info "Fourfold regression: quartic"
    X = projective_space(5)
    result = small_quantum_multiplication(zero_locus(line_bundle(X, 4)))
    @test result.matrix == [
      0 48 * q 0 5568 * q^2 0
      2 0 208 * q 0 5568 * q^2
      0 2 0 208 * q 0
      0 0 2 0 48 * q
      0 0 0 2 0
    ]
  end

  @testset "Example 6.8: quadric--cubic fourfold" begin
    @info "Fourfold regression: quadric–cubic"
    X = projective_space(6)
    bundle = line_bundle(X, 2) + line_bundle(X, 3)
    result = small_quantum_multiplication(zero_locus(bundle))
    @test result.matrix == [
      0 24 * q 0 1152 * q^2 0
      2 0 84 * q 0 1152 * q^2
      0 2 0 84 * q 0
      0 0 2 0 24 * q
      0 0 0 2 0
    ]
  end

  @testset "Example 6.9: intersection of three quadrics" begin
    @info "Fourfold regression: three quadrics"
    X = projective_space(7)
    result = small_quantum_multiplication(zero_locus(3 * line_bundle(X, 2)))
    @test result.matrix == [
      0 16 * q 0 448 * q^2 0
      2 0 48 * q 0 448 * q^2
      0 2 0 48 * q 0
      0 0 2 0 16 * q
      0 0 0 2 0
    ]
  end

  @testset "Example 6.11: K3-29" begin
    @info "Fourfold regression: K3-29"
    q1 = NovikovPolynomial{2}(Dict((1, 0) => 1))
    q2 = NovikovPolynomial{2}(Dict((0, 1) => 1))
    X = product(projective_space(2), projective_space(4))
    bundle = line_bundle(X, [1, 2]) + line_bundle(X, [1, 1])
    result = small_quantum_multiplication(zero_locus(bundle))
    @test result.matrix == [
      0 0 4 * q2 30 * q1 * q2 12 * q1 * q2 30 * q1 * q2 56 * q1^2 * q2 32 * q1^2 * q2 (60 * q1 * q2^2 + 15 * q1^3 * q2)
      1 -q1 0 4 * q2 0 10 * q2 33 * q1 * q2 18 * q1 * q2 12 * q1^2 * q2
      2 3 * q1 0 0 0 4 * q2 54 * q1 * q2 24 * q1 * q2 48 * q1^2 * q2
      0 2 1 -q1 0 0 4 * q2 0 18 * q1 * q2
      0 1 0 0 -q1 0 10 * q2 4 * q2 9 * q1 * q2
      0 0 2 3 * q1 2 * q1 0 0 0 18 * q1 * q2
      0 0 0 2 0 4 7//2 * q1 3 * q1 0
      0 0 0 1 2 -7//2 -21//4 * q1 -9//2 * q1 6 * q2
      0 0 0 0 0 0 8//3 4//3 0
    ]
  end
end
