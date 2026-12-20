struct PBWAlgebraHom{T,S,H}
  domain::PBWAlgebra{T}
  codomain::PBWAlgebra{S}
  field_automorphism::H
  img::Vector{PBWAlgebraElem{S}}
end

domain(hom::PBWAlgebraHom) = hom.domain

codomain(hom::PBWAlgebraHom) = hom.codomain

function image!(
  z::PBWAlgebraElem{S}, hom::PBWAlgebraHom{T,S}, x::PBWAlgebraElem{T}
) where {T,S}
  z = zero!(z)
  t1 = one(hom.codomain)
  t2 = zero(hom.codomain)
  cf = zero(coefficient_ring(parent(x)))
  n = ngens(hom.domain)

  for i in 1:length(x)
    for j in 1:n
      e = exponent(x, i, j)
      for _ in 1:e
        t2 = mul!(t2, t1, hom.img[j])
        t1 = swap!(t1, t2)
      end
    end

    cf = image!(cf, hom.field_automorphism, coeff(x, i))
    z = addmul!(z, t1, cf)
    t1 = one!(t1)
  end

  return z
end

function image(hom::PBWAlgebraHom{T,S}, x::PBWAlgebraElem{T}) where {T,S}
  @req parent(x) === hom.domain "parent mismatch"
  return image!(zero(hom.codomain), hom, x)
end

function (hom::PBWAlgebraHom{T,S})(x::PBWAlgebraElem{T}) where {T,S}
  return image(hom, x)
end
