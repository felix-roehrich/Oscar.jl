###############################################################################
#
#   Quantum group homomorphisms
#
###############################################################################

domain(hom::QuantumGroupHom) = hom.domain

codomain(hom::QuantumGroupHom) = hom.codomain

function image!(
  z::NegQuantumGroupElem, hom::QuantumGroupHom{NegQuantumGroup}, x::NegQuantumGroupElem
)
  z.elem = image!(z.elem, hom.hom, x.elem)
  return z
end

function image!(
  z::QuantumGroupElem, hom::QuantumGroupHom{QuantumGroup}, x::QuantumGroupElem
)
  z.elem = image!(z.elem, hom.hom, x.elem)
  return _reduce!(z)
end

function image(hom::QuantumGroupHom{NegQuantumGroup}, x::NegQuantumGroupElem)
  @req parent(x) === hom.domain "parent mismatch"
  return image!(zero(hom.codomain), hom, x)
end

function image(hom::QuantumGroupHom{QuantumGroup}, x::QuantumGroupElem)
  @req parent(x) === hom.domain "parent mismatch"
  return image!(zero(hom.codomain), hom, x)
end

function (hom::QuantumGroupHom{NegQuantumGroup})(x::NegQuantumGroupElem)
  return image(hom, x)
end

function (hom::QuantumGroupHom{QuantumGroup})(x::QuantumGroupElem)
  return image(hom, x)
end

function show(io::IO, ::QuantumGroupHom)
  print(io, "Homomorphism of quantum groups")
end

@doc raw"""
    bar_automorphism(U::NegQuantumGroup) -> QuantumGroupHom

Return the bar automorphism of the negative part `U` of a quantum group.
"""
function bar_automorphism(U::NegQuantumGroup)
  return QuantumGroupHom(U, U, U.bar_automorphism)
end

@doc raw"""
    bar_automorphism(U::QuantumGroup) -> QuantumGroupHom

Return the bar automorphism of the quantum group `U`.

It maps ``q`` to ``q^{-1}`` and ``K_i`` to ``K_i^{-1}``, and fixes the
Chevalley generators ``E_i`` and ``F_i``.

# Examples
```jldoctest
julia> U = quantum_group(:A, 1);

julia> bar = Oscar.QuantumGroups.bar_automorphism(U);

julia> bar(gen(coefficient_ring(U)) * cartan_gens(U)[1])
1//q*K[1]^-1
```
"""
function bar_automorphism(U::QuantumGroup)
  return QuantumGroupHom(U, U, U.bar_automorphism)
end

function _bar_automorphism(A::PBWAlgebra{QuantumFieldElem}, R::RootSystem, cvx::Vector{Int})
  nsim = number_of_simple_roots(R)
  npos = number_of_positive_roots(R)

  img = Vector{PBWAlgebraElem{QuantumFieldElem}}(undef, npos)
  for i in 1:nsim
    img[cvx[i]] = gen(A, cvx[i])
  end

  refl = weyl_group(R).refl
  for m in (nsim + 1):npos
    n = 0
    s = 0
    # A positive root of smaller height, obtained by reflecting m.
    for i in 1:nsim
      n = Int(refl[i, m])
      if n < m
        s = i
        break
      end
    end

    pow = Int(height(positive_root(R, m)) - height(positive_root(R, n)))
    if cvx[s] < cvx[n]
      rel = gen(A, cvx[n]) * gen(A, cvx[s])^pow
      img[cvx[m]] = img[cvx[n]] * img[cvx[s]]^pow
    else
      rel = gen(A, cvx[s])^pow * gen(A, cvx[n])
      img[cvx[m]] = img[cvx[s]]^pow * img[cvx[n]]
    end

    b = one(A)
    barred = zero(coefficient_ring(A))
    c = zero(coefficient_ring(A))

    exp = Vector{Int}(undef, ngens(A))
    for i in 1:length(rel)
      exponent_vector!(exp, rel, i)
      if exp[cvx[m]] != 0
        c = inv!(image!(c, _BarAutomorphism, coeff(rel, i)))
        continue
      end

      for k in eachindex(exp)
        for _ in 1:exp[k]
          b = mul!(b, img[k])
        end
      end

      image!(barred, _BarAutomorphism, coeff(rel, i))
      img[cvx[m]] = submul!(img[cvx[m]], b, barred)
      b = one!(b)
    end

    img[cvx[m]] = mul!(img[cvx[m]], c)
  end

  return PBWAlgebraHom(A, A, _BarAutomorphism(), img)
end
