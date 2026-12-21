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
  n = ngens(hom.domain)
  node = x.poly.head
  if node === nothing
    return z
  end

  maxe = zeros(Int, n)
  cursor = node
  while cursor !== nothing
    for j in 1:n
      maxe[j] = max(maxe[j], cursor.exp[j])
    end
    cursor = cursor.next
  end

  powers = Vector{Vector{PBWAlgebraElem{S}}}(undef, n)
  for j in 1:n
    pj = Vector{PBWAlgebraElem{S}}(undef, maxe[j] + 1)
    pj[1] = one(hom.codomain)
    if maxe[j] >= 1
      pj[2] = hom.img[j]
      for e in 2:maxe[j]
        pj[e + 1] = pj[e] * hom.img[j]
      end
    end
    powers[j] = pj
  end

  t1 = one(hom.codomain)
  t2 = zero(hom.codomain)
  cf = zero(coefficient_ring(parent(x)))
  while node !== nothing
    t1 = one!(t1)
    for j in 1:n
      e = node.exp[j]
      if e != 0
        t2 = mul!(t2, t1, powers[j][e + 1])
        t1 = swap!(t1, t2)
      end
    end
    cf = image!(cf, hom.field_automorphism, node.coeff)
    z = addmul!(z, t1, cf)
    node = node.next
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
