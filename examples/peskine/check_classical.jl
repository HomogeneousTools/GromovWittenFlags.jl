# Run the classical initialization locally. Only the algebra check uses
# archived positive-degree coefficients, after localization has finished.
using Test
import Nemo
include("compute.jl")
include("graded_algebra.jl")

@testset "Peskine classical matrix and archived quantum algebra" begin
  report = mktempdir() do directory
    PeskineExample.peskine_main(directory, 0; maximum_degree=0)
  end
  fixture = TOML.parsefile(
    joinpath(@__DIR__, "fixtures", "peskine-previous-certificate.toml")
  )
  n = length(report["codimensions"])
  rational_matrix(rows) = [graded_rational(rows[i][j]) for i in 1:n, j in 1:n]
  blocks = sort(fixture["coefficients"]; by=block -> block["degree"])
  @test [block["degree"] for block in blocks] == 0:5
  classical = rational_matrix(only(report["coefficient_blocks"])["matrix"])
  @test classical == rational_matrix(first(blocks)["matrix"])

  metric = rational_matrix(report["metric"])
  operator = classical + sum(rational_matrix(b["matrix"]) for b in blocks[2:end])
  algebra = cyclic_quantum_algebra(operator, [1, 0, 0, 0, 0, 0]; metric)
  t = Nemo.gen(parent(algebra.characteristic_polynomial))
  @test algebra.characteristic_polynomial == (t-228)*(t+14)^2*(t+15)^3
  @test algebra.minimal_polynomial == algebra.characteristic_polynomial
  @test algebra.krylov_determinant == 32076//25
  @test sort([b.dimension for b in algebra.blocks]) == [1, 2, 3]
  @test sum(b.projector for b in algebra.blocks) == Nemo.identity_matrix(Nemo.QQ, n)
end
