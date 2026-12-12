import Nemo

@testset "Cyclic quantum algebra" begin
  A = [0 0; 1 0]
  algebra = cyclic_quantum_algebra(A, [1, 0]; metric=[0 1; 1 0])
  t = Nemo.gen(parent(algebra.characteristic_polynomial))
  @test algebra.characteristic_polynomial == algebra.minimal_polynomial == t^2
  @test algebra.krylov_determinant==1
  @test length(algebra.blocks)==1
  @test only(algebra.blocks).dimension==2
  @test Matrix(algebra.multiplication_operators[2])==A
  @test_throws ArgumentError cyclic_quantum_algebra([1 0; 0 1], [1, 0])
  @test_throws ArgumentError cyclic_quantum_algebra(zeros(Int, 0, 0), Int[])
  @test_throws DimensionMismatch cyclic_quantum_algebra(A, [1, 0]; metric=ones(Int, 1, 1))
  @test only(cyclic_quantum_algebra([2;;], [1]).blocks).dimension == 1
  B = [0 0 2; 1 0 1; 0 1 -2]
  split = cyclic_quantum_algebra(B, [1, 0, 0])
  @test split.characteristic_polynomial == (t+2) * (t^2-1)
  @test length(split.blocks) == 3
  @test all(
    block ->
      block.projector * Nemo.matrix(Nemo.QQ, B) ==
      Nemo.matrix(Nemo.QQ, B) * block.projector, split.blocks)
end
