"""Last preorder index in the subtree rooted at `vertex`, including the root itself."""
function _subtree_end(levels::Vector{Int}, vertex::Int)
  for i in (vertex + 1):length(levels)
    levels[i] <= levels[vertex] && return i - 1
  end
  length(levels)
end

"""Immediate preceding sibling root, or zero when this vertex has no left sibling."""
function _left_sibling_root(parents, vertex)
  parent = parents[vertex]
  iszero(parent) && return 0
  something(findlast(i -> parents[i] == parent, 1:(vertex - 1)), 0)
end

"""Whether the depth sequence admits an involution exchanging identical central halves."""
function _has_central_involution(levels)
  levels == [1, 2] && return true
  isodd(length(levels)) && return false
  second_branch = findfirst(i -> i > 2 && levels[i] == 2, eachindex(levels))
  second_branch === nothing && return false
  @view(levels[3:(second_branch - 1)]) == 1 .+ @view(levels[second_branch:end])
end
