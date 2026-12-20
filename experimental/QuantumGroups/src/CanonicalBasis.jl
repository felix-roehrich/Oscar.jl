@doc raw"""
    canonical_basis_elem(U::QuantumGroup, b::Vector{Int}) -> QuantumGroupElem

Return the element of the canonical basis in the negative part of `U`
corresponding to the Lusztig datum `b`.

# Examples
```jldoctest
julia> U = Oscar.QuantumGroups.quantum_group(:A, 2);

julia> canonical_basis_elem(U, [0, 1, 0])
q*F[1]*F[3] + F[2]
```
"""
function canonical_basis_elem(U::QuantumGroup, b::Vector{Int})
  return QuantumGroupElem(U, _canonical_basis_elem(U, b))
end

function _canonical_basis_elem(U::QuantumGroup, b::Vector{Int})
  G = get(U.canonical_basis, b, nothing)
  if !isnothing(G)
    return G
  end

  # Divided-power PBW monomial: the single term of `one` is overwritten with `b`,
  # then the coefficient is divided by the q-factorials.
  F = one(U.algebra)
  monomial_set!(F.poly, 1, b)
  for i in 1:length(b)
    mul!(F, inv(q_factorial(b[i], U.qi[i])))
  end

  G = F
  F = sub!(U.bar_automorphism(F), F)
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
    canonical_basis_expansion(x::QuantumGroupElem) -> Vector{Tuple{QuantumFieldElem,Vector{Int}}}

Return the expansion of `x` into the canonical basis of the negative part `parent(x)`.
Each tuple is a coefficient and the Lusztig datum of a canonical basis element.
"""
function canonical_basis_expansion(x::QuantumGroupElem)
  U = parent(x)
  rep = Tuple{QuantumFieldElem,Vector{Int}}[]

  y = deepcopy(x.elem)
  while !iszero(y)
    b = exponent_vector(y, length(y))
    elem = _canonical_basis_elem(U, b)

    cf = coeff(y, length(y))//coeff(elem, length(elem))
    push!(rep, (cf, b))
    y = submul!(y, elem, cf)
  end

  return rep
end
