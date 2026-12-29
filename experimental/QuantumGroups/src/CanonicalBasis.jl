# The PBW algebra stores ordinary monomial coefficients. A divided-power
# coefficient is that ordinary coefficient multiplied by the q-factorials of
# the exponent. Canonical-basis elements have Laurent divided-power
# coefficients, so the subtraction loop stores those Laurent coefficients and
# converts only where the bar automorphism needs the ordinary form.

function _divided_power_factor(U::NegQuantumGroup, exp::Vector{Int})
  factor = one(coefficient_ring(U))
  for i in 1:length(exp)
    if !iszero(exp[i])
      factor = mul!(factor, q_factorial(exp[i], U.qi[i]))
    end
  end
  return factor
end

function _to_ordinary_coefficients!(U::NegQuantumGroup, x::PBWAlgebraElem{QuantumFieldElem})
  node = x.poly.head
  while node !== nothing
    node.coeff = divexact(node.coeff, _divided_power_factor(U, node.exp))
    node = node.next
  end
  return x
end

function _to_laurent_coefficients!(U::NegQuantumGroup, x::PBWAlgebraElem{QuantumFieldElem})
  node = x.poly.head
  while node !== nothing
    node.coeff = mul!(node.coeff, node.coeff, _divided_power_factor(U, node.exp))
    node = node.next
  end
  return x
end

@doc raw"""
    canonical_basis_elem(U::NegQuantumGroup, b::Vector{Int}) -> NegQuantumGroupElem

Return the element of the canonical basis in the negative part of `U`
corresponding to the Lusztig datum `b`.

# Examples
```jldoctest
julia> U = Oscar.QuantumGroups.neg_quantum_group(:A, 2);

julia> canonical_basis_elem(U, [0, 1, 0])
q*F[1]*F[3] + F[2]
```
"""
function canonical_basis_elem(U::NegQuantumGroup, b::Vector{Int})
  ordinary = deepcopy(_canonical_basis_elem(U, b))
  return NegQuantumGroupElem(U, _to_ordinary_coefficients!(U, ordinary))
end

function _canonical_basis_elem(U::NegQuantumGroup, b::Vector{Int})
  G = get(U.canonical_basis, b, nothing)
  if !isnothing(G)
    return G
  end

  # The divided-power monomial has Laurent coefficient 1, so the ordinary
  # monomial is stored directly. Division by the q-factorials is delayed
  # until an ordinary coefficient is required.
  F = one(U.algebra)
  monomial_set!(F.poly, 1, b)

  G = F
  ordinary = _to_ordinary_coefficients!(U, deepcopy(F))
  barred = _to_laurent_coefficients!(U, U.bar_automorphism(ordinary))
  F = sub!(barred, F)
  cf = zero(coefficient_ring(U))
  exp = Vector{Int}(undef, ngens(U))
  while !iszero(F)
    elem = _canonical_basis_elem(U, exponent_vector!(exp, F, length(F)))
    cf = div!(cf, coeff(F, length(F)), coeff(elem, length(elem)))
    F = submul!(F, elem, cf)

    # `cf` is a bar-invariant Laurent polynomial, cf = p(q) / q^k.
    # Fraction arithmetic may store the denominator as `-q^k`. Move that
    # sign onto the numerator, then discard the negative powers of q.
    if leading_coefficient(cf.d.den) < 0
      cf.d.num = -cf.d.num
      cf.d.den = -cf.d.den
    end
    cf.d.num = shift_right!(cf.d.num, degree(cf.d.den))
    cf.d.den = one!(cf.d.den)
    G = addmul!(G, elem, cf)
  end

  U.canonical_basis[copy(b)] = G
  return G
end

@doc raw"""
    canonical_basis_elem(U::NegQuantumGroup, d::LusztigDatum) -> NegQuantumGroupElem

Return the canonical basis element of the negative part of `U` indexed by `d`.
`d` is first rewritten in the reduced word of `U`.
"""
function canonical_basis_elem(U::NegQuantumGroup, d::LusztigDatum)
  @req root_system(U) === root_system(d) "root systems do not match"
  return canonical_basis_elem(U, lusztig_datum(d, U.w0).datum)
end

@doc raw"""
    canonical_basis_expansion(x::NegQuantumGroupElem) -> Vector{Tuple{QuantumFieldElem,Vector{Int}}}

Return the expansion of `x` into the canonical basis of the negative part `parent(x)`.
Each tuple is a coefficient and the Lusztig datum of a canonical basis element.
"""
function canonical_basis_expansion(x::NegQuantumGroupElem)
  U = parent(x)
  rep = Tuple{QuantumFieldElem,Vector{Int}}[]

  y = _to_laurent_coefficients!(U, deepcopy(x.elem))
  while !iszero(y)
    b = exponent_vector(y, length(y))
    elem = _canonical_basis_elem(U, b)

    cf = coeff(y, length(y))//coeff(elem, length(elem))
    push!(rep, (cf, b))
    y = submul!(y, elem, cf)
  end

  return rep
end
