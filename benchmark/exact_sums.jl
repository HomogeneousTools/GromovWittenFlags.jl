"""Compare summation strategies on one reproducible stream of localization terms."""
module ExactSumBenchmarks

using GromovWittenFlags
using PartialFlagVarieties
include("benchmarks.jl")
using .GromovWittenBenchmarks: measure

const GWF = GromovWittenFlags

"""Collect one degree-three two-point sum on Küchle c5 outside the timed region."""
function contributions(data, weights, index)
  beta = [3]
  evaluation = GWF._gw_evaluation(data, 0, GWF.QQFieldElem; weights)
  GWF._prepare_edges!(evaluation, beta)
  restrictions = GWF._restriction_table(evaluation, [index])
  terms = GWF.QQFieldElem[]
  marks = similar(terms, GWF._vertex_bound(beta))
  for n in 2:length(marks), levels in GWF._FreeTreeIterator(n)
    GWF._foreach_unmarked_decorated_tree(data, levels, beta) do tree
      vertex = GWF._vertex_product!(marks, evaluation, tree)
      insertion = sum(
        marks[v] * restrictions[tree.colors[v], 1] for v in eachindex(tree.colors)
      )
      iszero(insertion) && return nothing
      term = vertex * GWF._edge_product(evaluation, tree) * insertion^2
      iszero(term) || push!(terms, term)
    end
  end
  terms
end

function balanced(terms)
  accumulator = GWF._ExactSum(eltype(terms))
  for term in terms
    GWF._add_exact!(accumulator, term)
  end
  GWF._sum_value(accumulator)
end

function compare(terms)
  println(length(terms), " nonzero terms of type ", eltype(terms))
  reference = measure("sum", () -> sum(terms))
  running = measure("running", () -> foldl(+, terms; init=zero(eltype(terms))))
  result = measure("balanced", () -> balanced(terms))
  reference == running == result || error("summation strategies disagree")
  result
end

function main()
  X = Gr(3, 7)
  E =
    exterior_power(dual(universal_subbundle(X)), 2) +
    exterior_power(universal_quotient_bundle(X), 3) + line_bundle(X, 1)
  data = GWF._gw_data(X)
  index = findfirst(==(3), data.codimensions)
  terms = contributions(data, GWF._bundle_weights(E), index)
  isempty(terms) && error("empty reference stream")
  compare(terms) == compare(Rational{BigInt}.(terms)) ||
    error("arithmetic backends disagree")
end

end

if abspath(PROGRAM_FILE) == @__FILE__
  ExactSumBenchmarks.main()
end
