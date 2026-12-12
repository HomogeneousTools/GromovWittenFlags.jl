@testset "Exact flag integration" begin
  X = projective_space(1)
  value = equivariant_flag_integral(
    X; bundles=(line_bundle(X, 1), line_bundle(X, 0))
  ) do f, _
    @test all(iszero, f[2])
    [sum(f[1]), sum(f[1])+sum(f[2])]
  end
  @test value == [1, 1]
  @test eltype(value) == QQ
  @test equivariant_flag_integral((_, s) -> only(s), X; classes=[point_class(X)]) == 1
  for seeds in ((1.0, 2), (1, 1), (-1, 1), (0, 32), (1,))
    @test_throws ArgumentError equivariant_flag_integral((_, _) -> 0, X; torus_seeds=seeds)
  end
  for bad in (0.0, 1//0, [0.0], [1//0])
    @test_throws ArgumentError equivariant_flag_integral((_, _) -> bad, X)
  end
end
