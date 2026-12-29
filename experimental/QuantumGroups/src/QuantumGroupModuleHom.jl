###############################################################################
#
#   Quantum group module homomorphisms
#
###############################################################################

domain(hom::QuantumGroupModuleHom) = hom.domain

codomain(hom::QuantumGroupModuleHom) = hom.codomain

function _ensure_bar_generator_power!(
  powers::Vector{Vector{PBWAlgebraElem{QuantumFieldElem}}},
  alg_hom::PBWAlgebraHom{QuantumFieldElem,QuantumFieldElem},
  j::Int,
  e::Int,
)
  A = alg_hom.codomain
  n = ngens(alg_hom.domain)
  while length(powers) < n
    push!(powers, PBWAlgebraElem{QuantumFieldElem}[one(A)])
  end
  pj = powers[j]
  while length(pj) <= e
    if isempty(pj)
      push!(pj, one(A))
    elseif length(pj) == 1
      push!(pj, alg_hom.img[j])
    else
      push!(pj, pj[end] * alg_hom.img[j])
    end
  end
  return pj
end

function _bar_automorphism_pbw!(
  M::QuantumGroupModule,
  z::PBWAlgebraElem{QuantumFieldElem},
  x::PBWAlgebraElem{QuantumFieldElem},
  powers::Vector{Vector{PBWAlgebraElem{QuantumFieldElem}}},
  alg_hom::PBWAlgebraHom{QuantumFieldElem,QuantumFieldElem},
)
  z = zero!(z)
  n = ngens(alg_hom.domain)
  A = parent(z)
  tmp = zero(A)
  t1 = one(A)
  cf = zero(coefficient_ring(A))
  node = x.poly.head
  while node !== nothing
    t1 = one!(t1)
    for j in n:-1:1
      e = node.exp[j]
      if e != 0
        pj = _ensure_bar_generator_power!(powers, alg_hom, j, e)
        t2 = mul!(tmp, pj[e + 1], t1)
        t1 = _reduce_in_module!(M, t2)
      end
    end
    cf = image!(cf, _BarAutomorphism(), node.coeff)
    z = addmul!(z, t1, cf)
    node = node.next
  end
  # Each summand is reduced in the module, so their sum is reduced as well.
  return z
end

function _bar_automorphism_pbw(
  M::QuantumGroupModule,
  x::PBWAlgebraElem{QuantumFieldElem},
  powers::Vector{Vector{PBWAlgebraElem{QuantumFieldElem}}},
  alg_hom::PBWAlgebraHom{QuantumFieldElem,QuantumFieldElem},
)
  return _bar_automorphism_pbw!(M, zero(M.group.algebra), x, powers, alg_hom)
end

@doc raw"""
    bar_automorphism(M::QuantumGroupModule) -> QuantumGroupModuleHom

Return the bar automorphism of the highest-weight module `M`.

The map fixes the highest-weight vector, is semilinear with respect to
`q -> q^{-1}` on coefficients, and returns reduced module elements. It is
compatible with the bar automorphism of the quantum group acting on `M`.

# Examples
```jldoctest
julia> U = quantum_group(:A, 1);

julia> M = quantum_group_module(U, [2]);

julia> F = negative_chevalley_gens(U)[1];

julia> v = highest_weight_vector(M);

julia> q = gen(coefficient_ring(U));

julia> bar = Oscar.QuantumGroups.bar_automorphism(M);

julia> bar(q * F * v)
1//q*F1
```
"""
function bar_automorphism(M::QuantumGroupModule)
  return QuantumGroupModuleHom(M, M, M.group.bar_automorphism, M.bar_powers)
end

function image!(
  z::QuantumGroupModuleElem,
  hom::QuantumGroupModuleHom,
  x::QuantumGroupModuleElem,
)
  @req parent(x) === hom.domain "parent mismatch"
  M = hom.codomain
  inp = representative(x.elem)
  if z === x
    inp = deepcopy(inp)
  end
  out = representative(z.elem)
  _bar_automorphism_pbw!(M, out, inp, hom.powers, hom.hom)
  return z
end

function image(hom::QuantumGroupModuleHom, x::QuantumGroupModuleElem)
  return image!(zero(hom.codomain), hom, x)
end

function (hom::QuantumGroupModuleHom)(x::QuantumGroupModuleElem)
  return image(hom, x)
end

function show(io::IO, ::QuantumGroupModuleHom)
  print(io, "Homomorphism of quantum group modules")
end

function _bar_automorphism_pbw_in_module(
  M::QuantumGroupModule, x::PBWAlgebraElem{QuantumFieldElem}
)
  U = M.group
  return _bar_automorphism_pbw(M, x, M.bar_powers, U.bar_automorphism)
end
