@testset "Classical matrices on selected Schubert restrictions" begin
  G = Gr(2, 4)
  P4 = projective_space(4)
  examples = [(projective_space(3), nothing),
    (P4, line_bundle(P4, 2)), (G, universal_quotient_bundle(G))]
  for (X, bundle) in examples
    data = GWF._gw_data(X)
    dim, c, weights = GWF._complete_intersection_data(data, bundle)
    full = GWF._classical_matrices(data, dim, c, weights)
    active = findall(degree -> degree <= dim, data.codimensions)
    compact = GWF._classical_matrices(data, dim, c, weights; classes=active)
    @test compact[1] == full[1][active, active]
    @test compact[2] == full[2][active, active]
    local_indices = if weights === nothing
      collect(eachindex(active))
    else
      GWF._independent_indices(compact[1])
    end
    old_indices = if weights === nothing
      collect(eachindex(data.representatives))
    else
      GWF._independent_indices(full[1])
    end
    @test active[local_indices] == old_indices
    @test compact[1][local_indices, local_indices] == full[1][old_indices, old_indices]
    @test compact[2][local_indices, local_indices] == full[2][old_indices, old_indices]
    # A reordered proper subset also catches accidental use of the matrix size
    # as the number of ambient torus fixed points.
    subset = reverse(active[1:min(length(active), 3)])
    selected = GWF._classical_matrices(data, dim, c, weights; classes=subset)
    @test selected[1] == full[1][subset, subset]
    @test selected[2] == full[2][subset, subset]
    with_high_degree = unique([subset; length(data.representatives)])
    selected = GWF._classical_matrices(data, dim, c, weights; classes=with_high_degree)
    @test selected[1] == full[1][with_high_degree, with_high_degree]
    @test selected[2] == full[2][with_high_degree, with_high_degree]
    empty_matrices = GWF._classical_matrices(data, dim, c, weights; classes=Int[])
    @test size(empty_matrices[1]) == size(empty_matrices[2]) == (0, 0)
    @test_throws ArgumentError GWF._classical_matrices(
      data, dim, c, weights; classes=[1, 1]
    )
  end
end
