"""Evaluate a rational polynomial at an exact matrix by Horner's rule."""
function _cert_matrix_polynomial(p, A)
  n = Nemo.nrows(A)
  identity = Nemo.identity_matrix(Nemo.QQ, n)
  result = Nemo.zero_matrix(Nemo.QQ, n, n)
  for k in reverse(0:Nemo.degree(p))
    result = result * A + Nemo.coeff(p, k) * identity
  end
  result
end

"""
    cyclic_quantum_algebra(operator, unit; metric=nothing)

Recover an exact commutative algebra from multiplication by a cyclic element.
Give a nonempty square rational matrix at a specified Novikov specialization
and the coordinates of the unit in the same basis. Its Krylov columns must
be independent. A noncyclic unit raises `ArgumentError`.

The returned named tuple contains `characteristic_polynomial` and
`minimal_polynomial` (equal by cyclicity), `krylov_determinant`,
`multiplication_operators` in basis order, and `blocks`. Each block gives
an irreducible rational `factor`, its `exponent`, the primary `dimension`,
the `projector_polynomial`, its matrix `projector` and the projected
`local_unit`. Polynomials and matrices use Nemo's exact rational arithmetic.

The function checks associativity, commutativity, projector identities and,
when a metric is supplied, self-adjointness for that pairing. Geometric
interpretation requires that the computed sector be closed under multiplication.

# Examples
```jldoctest
julia> result = small_quantum_multiplication(projective_space(1));

julia> A = evaluate.(result.matrix);

julia> algebra = cyclic_quantum_algebra(A, [1, 0]; metric=result.metric);

julia> sort([b.dimension for b in algebra.blocks]) == [1, 1]
true
```
"""
function cyclic_quantum_algebra(
  operator::AbstractMatrix, unit::AbstractVector; metric=nothing
)
  n, m = size(operator)
  n == m == length(unit) || throw(DimensionMismatch("operator and unit"))
  n > 0 || throw(ArgumentError("the operator must be nonempty"))
  metric === nothing || size(metric) == (n, n) ||
    throw(DimensionMismatch("operator and metric"))
  A = Nemo.matrix(Nemo.QQ, operator)
  e = Nemo.matrix(Nemo.QQ, reshape(unit, n, 1))
  identity = Nemo.identity_matrix(Nemo.QQ, n)
  zero = Nemo.zero_matrix(Nemo.QQ, n, n)
  # Every basis operator is a linear combination of the same n powers.
  # Build them once by successive multiplication, including A⁰ for the unit.
  powers = [identity]
  for _ in 2:n
    push!(powers, last(powers) * A)
  end
  K = reduce(hcat, [power * e for power in powers])
  determinant = Nemo.det(K)
  iszero(determinant) && throw(ArgumentError("the supplied unit is not cyclic"))
  inverse = inv(K)
  R, t = Nemo.polynomial_ring(Nemo.QQ, "t")
  polynomial = Nemo.charpoly(R, A)
  operators = map(1:n) do i
    column = inverse[:, i:i]
    B = zero
    for k in eachindex(powers)
      B += column[k, 1] * powers[k]
    end
    B * e == identity[:, i:i] || error("cyclic unit check failed")
    B
  end
  for i in 1:n, j in 1:n
    operators[i][:, j:j] == operators[j][:, i:i] || error("commutativity check failed")
    operators[i] * operators[j] == sum(
      (operators[i][k, j] * operators[k] for k in 1:n); init=zero) ||
      error("associativity check failed")
  end
  if metric !== nothing
    G = Nemo.matrix(Nemo.QQ, metric)
    all(B -> transpose(B)*G == G*B, operators) || error("Frobenius pairing check failed")
  end
  blocks = map(collect(Nemo.factor(polynomial))) do (factor, exponent)
    primary = factor^exponent
    quotient = Nemo.divexact(polynomial, primary)
    inverse_polynomial = Nemo.invmod(quotient, primary)
    projector_polynomial = rem(quotient * inverse_polynomial, polynomial)
    projector = _cert_matrix_polynomial(projector_polynomial, A)
    projector^2 == projector || error("invalid primary projector")
    Nemo.rank(projector) == Nemo.degree(primary) || error("invalid primary rank")
    (; factor, exponent, dimension=Nemo.degree(primary),
      projector_polynomial, projector, local_unit=projector*e)
  end
  sum((b.projector for b in blocks); init=zero) == identity ||
    error("incomplete projectors")
  for i in eachindex(blocks), j in 1:(i - 1)
    blocks[i].projector * blocks[j].projector == zero ||
      error("nonorthogonal primary projectors")
  end
  (; characteristic_polynomial=polynomial, minimal_polynomial=polynomial,
    krylov_determinant=determinant, multiplication_operators=operators, blocks)
end
