###############################################################################
#
#   Left ideals and cyclic left modules
#
#   A PBW algebra module is the quotient of the algebra by a left ideal.
#   The ideal is stored by a Groebner basis for the lexicographic order
#   of the algebra, with the first generator most significant.
#
###############################################################################

mutable struct PBWAlgebraIdeal{T}
  algebra::PBWAlgebra{T}
  gens::Vector{PBWAlgebraElem{T}}
  # Leading-term basis of the left ideal. Filled by Buchberger unless a
  # caller supplies the basis itself.
  gb::Vector{PBWAlgebraElem{T}}
end

struct PBWAlgebraModule{T} <: AbstractAlgebra.Module{T}
  ideal::PBWAlgebraIdeal{T}
end

struct PBWAlgebraModuleElem{T} <: AbstractAlgebra.ModuleElem{T}
  parent::PBWAlgebraModule{T}
  elem::PBWAlgebraElem{T}
end

###############################################################################
#
#   Monomial division
#
###############################################################################

# `divisor` divides `exp` when every exponent of `divisor` is at most
# the corresponding exponent of `exp`.
function _exponent_divides(exp::Vector{Int}, divisor::Vector{Int})
  for i in eachindex(exp)
    if exp[i] < divisor[i]
      return false
    end
  end
  return true
end

function _find_divisor(exp::Vector{Int}, gb::Vector{PBWAlgebraElem{T}}) where {T}
  for g in gb
    node = g.poly.head
    if node === nothing
      continue
    end
    if _exponent_divides(exp, node.exp)
      return g
    end
  end
  return nothing
end

# Left remainder of `x` on division by `gb`. `gb` is used as it stands;
# this function does not compute missing basis elements.
function rem!(
  r::PBWAlgebraElem{T}, x::PBWAlgebraElem{T}, gb::Vector{PBWAlgebraElem{T}}
) where {T}
  A = parent(x)
  @req parent(r) === A "parent mismatch"
  set!(r.poly, x.poly)
  n = length(A.vars)
  quot = zeros(Int, n)
  i = 1
  while i <= r.poly.len
    exp = exponent_vector(r, i)
    g = _find_divisor(exp, gb)
    if g === nothing
      i += 1
      continue
    end
    gnode = g.poly.head
    @req gnode !== nothing "Groebner basis element is zero"
    lm = gnode.exp
    for k in 1:n
      quot[k] = exp[k] - lm[k]
    end
    q = PBWPoly{T}()
    _mul_monomial_poly!(A, q, quot, g.poly)
    qnode = q.head
    @req qnode !== nothing "leading term of a divisor product is missing"
    scale = divexact(coeff(r, i), qnode.coeff)
    _addmul_poly!(r.poly, q, -scale)
  end
  return r
end

function rem(x::PBWAlgebraElem{T}, gb::Vector{PBWAlgebraElem{T}}) where {T}
  return rem!(zero(x), x, gb)
end

function _monic!(x::PBWAlgebraElem)
  if iszero(x)
    return x
  end
  lc = leading_coefficient(x)
  if isone(lc)
    return x
  end
  return div!(x, x, lc)
end

# `m * x - n * y`, scaled so that the leading terms are equal and cancel.
# `m` and `n` are the monomials taking the leading monomials to their lcm.
function _s_polynomial(x::PBWAlgebraElem{T}, y::PBWAlgebraElem{T}) where {T}
  A = parent(x)
  xh = x.poly.head
  yh = y.poly.head
  @req xh !== nothing "S-polynomial requires nonzero inputs"
  @req yh !== nothing "S-polynomial requires nonzero inputs"
  ex = xh.exp
  ey = yh.exp
  n = length(ex)
  mx = Vector{Int}(undef, n)
  my = Vector{Int}(undef, n)
  for i in 1:n
    if ex[i] >= ey[i]
      mx[i] = 0
      my[i] = ex[i] - ey[i]
    else
      mx[i] = ey[i] - ex[i]
      my[i] = 0
    end
  end
  px = PBWPoly{T}()
  py = PBWPoly{T}()
  _mul_monomial_poly!(A, px, mx, x.poly)
  _mul_monomial_poly!(A, py, my, y.poly)
  pxh = px.head
  pyh = py.head
  @req pxh !== nothing "leading terms of an S-polynomial do not match"
  @req pyh !== nothing "leading terms of an S-polynomial do not match"
  @req pxh.exp == pyh.exp "leading terms of an S-polynomial do not match"
  z = PBWPoly{T}()
  _addmul_poly!(z, px, inv(pxh.coeff))
  _addmul_poly!(z, py, -inv(pyh.coeff))
  return PBWAlgebraElem{T}(A, z)
end

function _buchberger!(I::PBWAlgebraIdeal{T}) where {T}
  A = I.algebra
  G = PBWAlgebraElem{T}[]
  pairs = Tuple{Int,Int}[]
  buf = zero(A)

  function add_element!(g::PBWAlgebraElem{T})
    n = length(G) + 1
    for i in 1:(n - 1)
      push!(pairs, (i, n))
    end
    push!(G, g)
    return nothing
  end

  for g in I.gens
    rem!(buf, g, G)
    if iszero(buf)
      continue
    end
    _monic!(buf)
    add_element!(deepcopy(buf))
  end

  p = 1
  while p <= length(pairs)
    i, j = pairs[p]
    p += 1
    s = _s_polynomial(G[i], G[j])
    rem!(buf, s, G)
    if iszero(buf)
      continue
    end
    _monic!(buf)
    add_element!(deepcopy(buf))
  end

  empty!(I.gb)
  append!(I.gb, G)
  return I.gb
end

###############################################################################
#
#   Constructors
#
###############################################################################

@doc raw"""
    pbw_algebra_module(rels::Vector{PBWAlgebraElem}) -> PBWAlgebraModule
    pbw_algebra_module(A::PBWAlgebra, rels::Vector{PBWAlgebraElem}) -> PBWAlgebraModule

Return the cyclic left module `A / I`, where `I` is the left ideal generated
by `rels`. The constructor computes a Groebner basis of `I`.
"""
function pbw_algebra_module(rels::Vector{PBWAlgebraElem{T}}) where {T}
  @req !isempty(rels) "expected at least one relation"
  A = parent(first(rels))
  for r in rels
    @req parent(r) === A "relations must belong to the same PBW algebra"
  end
  I = PBWAlgebraIdeal{T}(A, rels, PBWAlgebraElem{T}[])
  _buchberger!(I)
  return PBWAlgebraModule{T}(I)
end

function pbw_algebra_module(
  A::PBWAlgebra{T}, rels::Vector{PBWAlgebraElem{T}}
) where {T}
  for r in rels
    @req parent(r) === A "relations must belong to the given PBW algebra"
  end
  if isempty(rels)
    return PBWAlgebraModule{T}(PBWAlgebraIdeal{T}(A, rels, PBWAlgebraElem{T}[]))
  end
  return pbw_algebra_module(rels)
end

function groebner_basis(I::PBWAlgebraIdeal)
  return I.gb
end

function groebner_basis(M::PBWAlgebraModule)
  return groebner_basis(M.ideal)
end

pbw_algebra(M::PBWAlgebraModule) = M.ideal.algebra

###############################################################################
#
#   Module structure
#
###############################################################################

elem_type(::Type{PBWAlgebraModule{T}}) where {T} = PBWAlgebraModuleElem{T}

parent_type(::Type{PBWAlgebraModuleElem{T}}) where {T} = PBWAlgebraModule{T}

function base_ring(M::PBWAlgebraModule{T}) where {T}
  return coefficient_ring(M.ideal.algebra)::parent_type(T)
end

base_ring_type(::Type{PBWAlgebraModule{T}}) where {T} = parent_type(T)

parent(m::PBWAlgebraModuleElem) = m.parent

function representative(m::PBWAlgebraModuleElem)
  return m.elem
end

function generator(M::PBWAlgebraModule)
  return PBWAlgebraModuleElem(M, one(M.ideal.algebra))
end

function zero(M::PBWAlgebraModule)
  return PBWAlgebraModuleElem(M, zero(M.ideal.algebra))
end

function zero(m::PBWAlgebraModuleElem)
  return zero(parent(m))
end

function one(m::PBWAlgebraModuleElem)
  return generator(parent(m))
end

function iszero(m::PBWAlgebraModuleElem)
  return iszero(m.elem)
end

function ==(x::PBWAlgebraModuleElem, y::PBWAlgebraModuleElem)
  return parent(x) === parent(y) && x.elem == y.elem
end

function add!(
  z::PBWAlgebraModuleElem{T}, x::PBWAlgebraModuleElem{T}, y::PBWAlgebraModuleElem{T}
) where {T}
  check_parent(z, x)
  check_parent(x, y)
  add!(z.elem, x.elem, y.elem)
  return z
end

function +(x::PBWAlgebraModuleElem, y::PBWAlgebraModuleElem)
  check_parent(x, y)
  return add!(zero(x), x, y)
end

function -(x::PBWAlgebraModuleElem, y::PBWAlgebraModuleElem)
  check_parent(x, y)
  return PBWAlgebraModuleElem(parent(x), x.elem - y.elem)
end

function -(x::PBWAlgebraModuleElem)
  return PBWAlgebraModuleElem(parent(x), -x.elem)
end

function mul!(
  z::PBWAlgebraModuleElem{T}, a::PBWAlgebraElem{T}, m::PBWAlgebraModuleElem{T}
) where {T}
  @req parent(a) === parent(z).ideal.algebra "parent mismatch"
  check_parent(z, m)
  mul!(z.elem, a, m.elem)
  rem!(z.elem, z.elem, parent(z).ideal.gb)
  return z
end

function *(a::PBWAlgebraElem{T}, m::PBWAlgebraModuleElem{T}) where {T}
  return mul!(zero(m), a, m)
end

function *(c::T, m::PBWAlgebraModuleElem{T}) where {T}
  return PBWAlgebraModuleElem(parent(m), mul!(zero(m.elem), m.elem, c))
end

function *(m::PBWAlgebraModuleElem{T}, c::T) where {T}
  return c * m
end

function show(io::IO, ::PBWAlgebraModule)
  io = pretty(io)
  print(io, "PBW algebra module")
end

function show(io::IO, m::PBWAlgebraModuleElem)
  print(io, m.elem)
end

function deepcopy_internal(m::PBWAlgebraModuleElem{T}, dict::IdDict) where {T}
  return get!(dict, m) do
    PBWAlgebraModuleElem{T}(
      get(dict, m.parent, m.parent),
      deepcopy_internal(m.elem, dict),
    )
  end
end

copy(m::PBWAlgebraModuleElem) = deepcopy(m)
