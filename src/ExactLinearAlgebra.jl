"""
    _independent_indices(matrix)

Select the first independent rows of an exact rational matrix in input order.
Each pivot column of the transpose is the first column outside the span of
its predecessors. For a symmetric pairing the corresponding classes form a
basis modulo the radical, so the selected principal submatrix is nonsingular.
Only the owned FLINT copy is reduced. The input may be a view.
"""
function _independent_indices(matrix::AbstractMatrix{<:Rational})
  reduced = Nemo.matrix(Nemo.QQ, transpose(matrix))
  r = Nemo.rref!(reduced)
  rows = axes(matrix, 1)
  selected = Vector{Int}(undef, r)
  column = 1
  for i in 1:r
    # In reduced echelon form the leading entries move strictly to the right.
    while iszero(reduced[i, column])
      column += 1
    end
    selected[i] = rows[column]
    column += 1
  end
  selected
end
