###############################################################################
#
#   PBW algebra
#
#   Polynomials are sparse and stored as linked lists of terms, kept in
#   decreasing lexicographic order with the first generator most significant.
#   That is the same order AbstractAlgebra uses for lex multivariate
#   polynomials, so the head of the list is the leading term.
#
###############################################################################

mutable struct PBWTerm{T}
  coeff::T
  exp::Vector{Int}
  next::Union{Nothing,PBWTerm{T}}
end

mutable struct PBWPoly{T}
  head::Union{Nothing,PBWTerm{T}}
  len::Int

  PBWPoly{T}() where {T} = new{T}(nothing, 0)
end

@attributes mutable struct PBWAlgebra{T} <: NCRing
  base_ring::Ring
  vars::Vector{Symbol}
  # mult[k][n, m] is the normal form of x_j^n * x_i^m for the k-th pair i < j.
  # Only mult[k][1, 1] is filled at construction; further entries are cached.
  mult::Vector{Matrix{PBWPoly{T}}}

  function PBWAlgebra{T}(
    base_ring::Ring,
    vars::Vector{Symbol},
    mult::Vector{Matrix{PBWPoly{T}}},
  ) where {T}
    return new{T}(base_ring, vars, mult)
  end
end

mutable struct PBWAlgebraElem{T} <: NCRingElem
  parent::PBWAlgebra{T}
  poly::PBWPoly{T}
end

###############################################################################
#
#   Constructors
#
###############################################################################

function _relation_index(n::Int, i::Int, j::Int)
  # i < j: position of the pair among (1,2), (1,3), ..., (1,n), (2,3), ...
  return div((i - 1) * (2 * n - i - 2), 2) + j - 1
end

function _poly_from_mpoly(p::MPolyRingElem{T}) where {T}
  z = PBWPoly{T}()
  for (c, e) in zip(AbstractAlgebra.coefficients(p), AbstractAlgebra.exponent_vectors(p))
    add_monomial!(z, e, c)
  end
  return z
end

# Table for one pair of generators, with only the relation itself filled in.
# A single term is a scalar quasi-commutation and needs no further entries.
function _multiplication_table(relation::PBWPoly{T}) where {T}
  sz = relation.len == 1 ? 1 : 5
  table = Matrix{PBWPoly{T}}(undef, sz, sz)
  table[1, 1] = relation
  return table
end

@doc raw"""
    pbw_algebra(R::MPolyRing, rels::Vector{<:MPolyRingElem})
    pbw_algebra(R::MPolyRing, rels::MatElem{<:MPolyRingElem})

Return the PBW algebra with the generators of `R` and coefficient ring
`coefficient_ring(R)`.

`rels` gives the normal form of ``x_j x_i`` for every pair ``i < j``, listed
as `rels[i, j]` or, in the vector form, in the order
`(1,2), (1,3), ..., (2,3), ...`. A relation that is a single term is treated
as a quasi-commutation: its coefficient `c` is the factor in
``x_j^n x_i^m = c^{nm} x_i^m x_j^n``.
"""
function _pbw_algebra(
  base_ring::Ring,
  vars::Vector{Symbol},
  rels::Vector{PBWPoly{T}},
) where {T}
  n = length(vars)
  nrels = div(n * (n - 1), 2)
  @req length(rels) == nrels "expected $nrels relations for $n generators, got $(length(rels))"

  mult = Vector{Matrix{PBWPoly{T}}}(undef, nrels)
  for k in 1:nrels
    mult[k] = _multiplication_table(rels[k])
  end
  return PBWAlgebra{T}(base_ring, vars, mult)
end

function pbw_algebra(
  R::MPolyRing{T},
  rels::Vector{<:MPolyRingElem{T}},
) where {T<:FieldElem}
  n = number_of_generators(R)
  nrels = div(n * (n - 1), 2)
  @req length(rels) == nrels "expected $nrels relations for $n generators, got $(length(rels))"
  for r in rels
    @req parent(r) === R "relations must lie in the given polynomial ring"
  end
  return _pbw_algebra(
    coefficient_ring(R),
    Vector{Symbol}(symbols(R)),
    PBWPoly{T}[_poly_from_mpoly(r) for r in rels],
  )
end

function pbw_algebra(
  R::MPolyRing{T},
  rels::Union{AbstractMatrix{<:MPolyRingElem{T}}, AbstractAlgebra.MatElem{<:MPolyRingElem{T}}},
) where {T<:FieldElem}
  n = number_of_generators(R)
  @req size(rels) == (n, n) "relation matrix must be $(n) x $(n)"
  return pbw_algebra(R, MPolyRingElem{T}[rels[i, j] for i in 1:n for j in (i + 1):n])
end

function (A::PBWAlgebra)()
  return zero(A)
end

function _constant_element(A::PBWAlgebra{T}, a::T) where {T}
  z = zero(A)
  if !iszero(a)
    add_monomial!(z.poly, zeros(Int, length(A.vars)), a)
  end
  return z
end

function (A::PBWAlgebra{T})(a::T) where {T}
  return _constant_element(A, a)
end

# Do not call `A(c)` from here. Dispatch prefers this method over `(A)(a::T)`
# for a coefficient `a`, so a callback would recurse.
function (A::PBWAlgebra{T})(a::RingElement) where {T}
  return _constant_element(A, coefficient_ring(A)(a))
end

function (A::PBWAlgebra{T})(x::PBWAlgebraElem{T}) where {T}
  @req parent(x) === A "parent mismatch"
  return x
end

function (A::PBWAlgebra{T})(c::T, exp::Vector{Int}) where {T}
  @req length(exp) == length(A.vars) "exponent vector has the wrong length"
  z = zero(A)
  add_monomial!(z.poly, exp, c)
  return z
end

###############################################################################
#
#   Type system
#
###############################################################################

elem_type(::Type{PBWAlgebra{T}}) where {T} = PBWAlgebraElem{T}

parent_type(::Type{PBWAlgebraElem{T}}) where {T} = PBWAlgebra{T}

is_domain_type(::Type{PBWAlgebraElem{T}}) where {T} = false

is_exact_type(::Type{PBWAlgebraElem{T}}) where {T} = is_exact_type(T)

function promote_rule(::Type{PBWAlgebraElem{T}}, ::Type{U}) where {T,U<:RingElement}
  return AbstractAlgebra.promote_rule(T, U) === T ? PBWAlgebraElem{T} : Union{}
end

###############################################################################
#
#   Accessors
#
###############################################################################

parent(x::PBWAlgebraElem) = x.parent

base_ring(A::PBWAlgebra{T}) where {T} = A.base_ring::parent_type(T)

coefficient_ring(A::PBWAlgebra) = base_ring(A)

base_ring_type(::Type{PBWAlgebra{T}}) where {T} = parent_type(T)

coefficient_ring_type(T::Type{<:PBWAlgebra}) = base_ring_type(T)

characteristic(A::PBWAlgebra) = characteristic(base_ring(A))

symbols(A::PBWAlgebra) = A.vars

number_of_variables(A::PBWAlgebra) = length(A.vars)

number_of_generators(A::PBWAlgebra) = length(A.vars)

internal_ordering(::PBWAlgebra) = :lex

function gen(A::PBWAlgebra, i::Int)
  n = length(A.vars)
  @boundscheck if !(1 <= i <= n)
    throw(ArgumentError("variable index out of range"))
  end
  exp = zeros(Int, n)
  exp[i] = 1
  return A(one(coefficient_ring(A)), exp)
end

gens(A::PBWAlgebra) = [gen(A, i) for i in 1:length(A.vars)]

length(x::PBWAlgebraElem) = x.poly.len

function _head_node(x::PBWPoly{T}) where {T}
  node = x.head
  @req node !== nothing "empty polynomial has no leading term"
  return node
end

function _node(x::PBWPoly, i::Int)
  if !(1 <= i <= x.len)
    throw(BoundsError(x, i))
  end
  node = _head_node(x)
  for _ in 2:i
    nxt = node.next
    if nxt === nothing
      throw(BoundsError(x, i))
    end
    node = nxt
  end
  return node
end

coeff(x::PBWAlgebraElem, i::Int) = _node(x.poly, i).coeff

function coeff(x::PBWAlgebraElem{T}, exp::Vector{Int}) where {T}
  node = x.poly.head
  while node !== nothing
    cmp = _monomial_cmp(node.exp, exp)
    if cmp == 0
      return node.coeff
    end
    if cmp < 0
      break
    end
    node = node.next
  end
  return zero(coefficient_ring(x))
end

function exponent_vector(x::PBWAlgebraElem, i::Int)
  return copy(_node(x.poly, i).exp)
end

function exponent_vector!(exp::Vector{Int}, x::PBWAlgebraElem, i::Int)
  copyto!(exp, _node(x.poly, i).exp)
  return exp
end

function term(x::PBWAlgebraElem, i::Int)
  node = _node(x.poly, i)
  return parent(x)(node.coeff, node.exp)
end

function monomial(x::PBWAlgebraElem, i::Int)
  return parent(x)(one(coefficient_ring(x)), _node(x.poly, i).exp)
end

function leading_coefficient(x::PBWAlgebraElem)
  @req !iszero(x) "zero polynomial does not have a leading coefficient"
  return _head_node(x.poly).coeff
end

function trailing_coefficient(x::PBWAlgebraElem)
  @req !iszero(x) "zero polynomial does not have a trailing coefficient"
  node = _head_node(x.poly)
  while (nxt = node.next) !== nothing
    node = nxt
  end
  return node.coeff
end

function constant_coefficient(x::PBWAlgebraElem)
  node = x.poly.head
  while node !== nothing
    if all(iszero, node.exp)
      return node.coeff
    end
    node = node.next
  end
  return zero(coefficient_ring(x))
end

function leading_exponent_vector(x::PBWAlgebraElem)
  @req !iszero(x) "zero polynomial does not have a leading exponent vector"
  return copy(_head_node(x.poly).exp)
end

function leading_term(x::PBWAlgebraElem)
  @req !iszero(x) "zero polynomial does not have a leading term"
  node = _head_node(x.poly)
  return parent(x)(node.coeff, node.exp)
end

function leading_monomial(x::PBWAlgebraElem)
  @req !iszero(x) "zero polynomial does not have a leading monomial"
  return parent(x)(one(coefficient_ring(x)), _head_node(x.poly).exp)
end

function tail(x::PBWAlgebraElem)
  z = zero(parent(x))
  node = x.poly.head
  if node === nothing
    return z
  end
  node = node.next
  tailnode = nothing
  while node !== nothing
    tailnode = _link!(z.poly, tailnode, deepcopy(node.coeff), copy(node.exp))
    node = node.next
  end
  return z
end

function degree(x::PBWAlgebraElem, i::Int)
  @boundscheck if !(1 <= i <= length(parent(x).vars))
    throw(ArgumentError("variable index out of range"))
  end
  if iszero(x)
    return -1
  end
  m = 0
  node = x.poly.head
  while node !== nothing
    m = max(m, node.exp[i])
    node = node.next
  end
  return m
end

function degrees(x::PBWAlgebraElem)
  n = length(parent(x).vars)
  if iszero(x)
    return fill(-1, n)
  end
  d = zeros(Int, n)
  node = x.poly.head
  while node !== nothing
    for i in 1:n
      d[i] = max(d[i], node.exp[i])
    end
    node = node.next
  end
  return d
end

function total_degree(x::PBWAlgebraElem)
  if iszero(x)
    return -1
  end
  m = 0
  node = x.poly.head
  while node !== nothing
    m = max(m, sum(node.exp))
    node = node.next
  end
  return m
end

function canonical_unit(x::PBWAlgebraElem)
  node = x.poly.head
  if node === nothing
    return coefficient_ring(x)()
  end
  return canonical_unit(node.coeff)
end

###############################################################################
#
#   Linked-list iterators
#
#   These are the iterators `expressify` walks, in the same order as
#   `AbstractAlgebra.MPolyRingElem`: leading term first.
#
###############################################################################

struct PBWCoeffs{T}
  poly::PBWPoly{T}
end

struct PBWExponents{T}
  poly::PBWPoly{T}
end

struct PBWTerms{T}
  elem::PBWAlgebraElem{T}
end

struct PBWMonomials{T}
  elem::PBWAlgebraElem{T}
end

coefficients(x::PBWAlgebraElem; inplace::Bool=false) = PBWCoeffs(x.poly)

exponent_vectors(x::PBWAlgebraElem; inplace::Bool=false) = PBWExponents(x.poly)

terms(x::PBWAlgebraElem; inplace::Bool=false) = PBWTerms(x)

monomials(x::PBWAlgebraElem; inplace::Bool=false) = PBWMonomials(x)

Base.length(it::PBWCoeffs) = it.poly.len
Base.length(it::PBWExponents) = it.poly.len
Base.length(it::PBWTerms) = length(it.elem)
Base.length(it::PBWMonomials) = length(it.elem)

Base.eltype(::Type{PBWCoeffs{T}}) where {T} = T
Base.eltype(::Type{PBWExponents{T}}) where {T} = Vector{Int}
Base.eltype(::Type{PBWTerms{T}}) where {T} = PBWAlgebraElem{T}
Base.eltype(::Type{PBWMonomials{T}}) where {T} = PBWAlgebraElem{T}

function Base.iterate(it::PBWCoeffs, node=it.poly.head)
  if node === nothing
    return nothing
  end
  return node.coeff, node.next
end

function Base.iterate(it::PBWExponents, node=it.poly.head)
  if node === nothing
    return nothing
  end
  return copy(node.exp), node.next
end

function Base.iterate(it::PBWTerms, node=it.elem.poly.head)
  if node === nothing
    return nothing
  end
  return parent(it.elem)(node.coeff, node.exp), node.next
end

function Base.iterate(it::PBWMonomials, node=it.elem.poly.head)
  if node === nothing
    return nothing
  end
  return parent(it.elem)(one(coefficient_ring(it.elem)), node.exp), node.next
end

###############################################################################
#
#   Copying and hashing
#
###############################################################################

function _link!(
  z::PBWPoly{T},
  tail::Union{Nothing,PBWTerm{T}},
  coeff::T,
  exp::Vector{Int},
) where {T}
  node = PBWTerm{T}(coeff, exp, nothing)
  if tail === nothing
    z.head = node
  else
    tail.next = node
  end
  z.len += 1
  return node
end

function zero!(p::PBWPoly)
  p.head = nothing
  p.len = 0
  return p
end

function set!(z::PBWPoly{T}, x::PBWPoly{T}) where {T}
  if z === x
    return z
  end
  zero!(z)
  node = x.head
  tail = nothing
  while node !== nothing
    tail = _link!(z, tail, deepcopy(node.coeff), copy(node.exp))
    node = node.next
  end
  return z
end

function deepcopy_internal(p::PBWPoly{T}, dict::IdDict) where {T}
  return get!(dict, p) do
    z = PBWPoly{T}()
    node = p.head
    tail = nothing
    while node !== nothing
      tail = _link!(z, tail, deepcopy_internal(node.coeff, dict), copy(node.exp))
      node = node.next
    end
    return z
  end
end

function deepcopy_internal(A::PBWAlgebra{T}, dict::IdDict) where {T}
  return get!(dict, A) do
    mult = Vector{Matrix{PBWPoly{T}}}(undef, length(A.mult))
    for k in eachindex(A.mult)
      src = A.mult[k]
      dst = Matrix{PBWPoly{T}}(undef, size(src)...)
      for idx in eachindex(src)
        if isassigned(src, idx)
          dst[idx] = deepcopy_internal(src[idx], dict)
        end
      end
      mult[k] = dst
    end
    B = PBWAlgebra{T}(A.base_ring, copy(A.vars), mult)
    if isdefined(A, :__attrs)
      B.__attrs = deepcopy_internal(A.__attrs, dict)
    end
    return B
  end
end

function deepcopy_internal(x::PBWAlgebraElem{T}, dict::IdDict) where {T}
  return get!(dict, x) do
    PBWAlgebraElem{T}(get(dict, x.parent, x.parent), deepcopy_internal(x.poly, dict))
  end
end

copy(x::PBWAlgebraElem) = deepcopy(x)

function hash(x::PBWAlgebraElem, h::UInt)
  b = 0xa080ada44dcea378 % UInt
  h = hash(objectid(parent(x)), h)
  node = x.poly.head
  while node !== nothing
    h = hash(node.coeff, h)
    h = hash(node.exp, h)
    node = node.next
  end
  return xor(h, b)
end

###############################################################################
#
#   Printing
#
#   Elements use `expressify`, as `MPolyRingElem` does. The parent follows
#   the plain and terse `show` methods of `MPolyRing` and `NCRing`
#   (`FreeAssociativeAlgebra`), and prints the PBW relations as well.
#
###############################################################################

function expressify(a::PBWAlgebraElem, x=symbols(parent(a)); context=nothing)
  sum = Expr(:call, :+)
  n = length(parent(a).vars)
  for (c, v) in zip(coefficients(a), exponent_vectors(a))
    prod = Expr(:call, :*)
    if !isone(c)
      push!(prod.args, expressify(c; context=context))
    end
    for i in 1:n
      if v[i] > 1
        push!(prod.args, Expr(:call, :^, x[i], v[i]))
      elseif v[i] == 1
        push!(prod.args, x[i])
      end
    end
    push!(sum.args, prod)
  end
  return sum
end

@enable_all_show_via_expressify PBWAlgebraElem

function _relation_expressions(A::PBWAlgebra)
  x = symbols(A)
  n = length(x)
  relations = Expr[]
  for i in 1:(n - 1)
    for j in (i + 1):n
      relation = A.mult[_relation_index(n, i, j)][1, 1]
      rhs = expressify(PBWAlgebraElem(A, relation))
      lhs = Expr(:call, :*, x[j], x[i])
      push!(relations, AbstractAlgebra.PrettyPrinting.canonicalize(Expr(:call, :(==), lhs, rhs)))
    end
  end
  return relations
end

function show(io::IO, mime::MIME"text/plain", A::PBWAlgebra)
  @show_name(io, A)
  @show_special(io, mime, A)

  n = length(A.vars)
  print(io, "PBW algebra")
  print(io, " in ", ItemQuantity(n, "variable"), " ")
  AbstractAlgebra.print_abbreviated_list(io, A.vars)
  println(io)
  io = pretty(io)
  print(io, Indent(), "over ", Lowercase(), coefficient_ring(A))
  print(io, Dedent())
  if n > 1
    println(io)
    print(io, "with relations ")
    AbstractAlgebra.show_obj(io, mime, Expr(:series, _relation_expressions(A)...))
  end
end

function show(io::IO, A::PBWAlgebra)
  @show_name(io, A)
  @show_special(io, A)
  # `LowercaseOff` is only meaningful on a pretty printer. Terse display is
  # reached from inside one, and the long form wraps `io` itself.
  if is_terse(io)
    print(pretty(io), LowercaseOff(), "PBW algebra")
  else
    io = pretty(io)
    print(io, LowercaseOff(), "PBW algebra in ", ItemQuantity(length(A.vars), "variable"))
    print(terse(io), " over ", Lowercase(), coefficient_ring(A))
  end
end

###############################################################################
#
#   Predicates
#
###############################################################################

function ==(x::PBWPoly{T}, y::PBWPoly{T}) where {T}
  if x.len != y.len
    return false
  end
  nx = x.head
  ny = y.head
  while nx !== nothing && ny !== nothing
    if nx.exp != ny.exp
      return false
    end
    if nx.coeff != ny.coeff
      return false
    end
    nx = nx.next
    ny = ny.next
  end
  return nx === nothing && ny === nothing
end

function ==(x::PBWAlgebraElem{T}, y::PBWAlgebraElem{T}) where {T}
  check_parent(x, y)
  return x.poly == y.poly
end

iszero(x::PBWAlgebraElem) = x.poly.len == 0

function isone(x::PBWAlgebraElem)
  if x.poly.len != 1
    return false
  end
  node = x.poly.head
  if node === nothing
    return false
  end
  return isone(node.coeff) && all(iszero, node.exp)
end

function is_constant(x::PBWAlgebraElem)
  node = x.poly.head
  if node === nothing
    return true
  end
  return x.poly.len == 1 && all(iszero, node.exp)
end

is_term(x::PBWAlgebraElem) = x.poly.len == 1

function is_monomial(x::PBWAlgebraElem)
  node = x.poly.head
  return x.poly.len == 1 && node !== nothing && isone(node.coeff)
end

function is_gen(x::PBWAlgebraElem)
  fl, _ = _is_gen_with_index(x)
  return fl
end

function _is_gen_with_index(x::PBWAlgebraElem)
  node = x.poly.head
  if x.poly.len != 1 || node === nothing || !isone(node.coeff)
    return false, 0
  end
  i = 0
  exp = node.exp
  for j in eachindex(exp)
    if !iszero(exp[j])
      if exp[j] != 1 || i != 0
        return false, 0
      end
      i = j
    end
  end
  return i > 0, i
end

function is_gen_with_index(x::PBWAlgebraElem)
  return _is_gen_with_index(x)
end

function exponent(x::PBWAlgebraElem, i::Int, j::Int)
  return _node(x.poly, i).exp[j]
end

# Overwrite one term's exponent vector. The list is not reordered: the caller
# has to keep terms decreasing in lex order. `pbw_monomial` uses this on the
# single term of `one`.
function set_exponent_vector!(x::PBWAlgebraElem, i::Int, exp::Vector{Int})
  node = _node(x.poly, i)
  @req length(exp) == length(node.exp) "exponent vector has the wrong length"
  copyto!(node.exp, exp)
  return x
end

function monomial_set!(x::PBWPoly, i::Int, exp::Vector{Int})
  node = _node(x, i)
  @req length(exp) == length(node.exp) "exponent vector has the wrong length"
  copyto!(node.exp, exp)
  return x
end

function is_unit(x::PBWAlgebraElem)
  if !is_constant(x)
    return false
  end
  return is_unit(constant_coefficient(x))
end

###############################################################################
#
#   Basic arithmetic
#
###############################################################################

function one(A::PBWAlgebra)
  z = zero(A)
  return one!(z)
end

function zero(A::PBWAlgebra{T}) where {T}
  return PBWAlgebraElem{T}(A, PBWPoly{T}())
end

function zero!(x::PBWAlgebraElem)
  zero!(x.poly)
  return x
end

function one!(x::PBWAlgebraElem)
  A = parent(x)
  c = one(coefficient_ring(A))
  if iszero(c)
    return zero!(x)
  end
  x.poly.head = PBWTerm(c, zeros(Int, length(A.vars)), nothing)
  x.poly.len = 1
  return x
end

function _monomial_cmp(x::Vector{Int}, y::Vector{Int})
  @inbounds for k in eachindex(x)
    c = x[k] - y[k]
    if c != 0
      return c
    end
  end
  return 0
end

function add_monomial!(z::PBWPoly{T}, exp::Vector{Int}, cf::T) where {T}
  return _add_monomial!(z, exp, cf, true)
end

# Insert or combine `cf * exp`. When `copy_coeff` is false the caller already
# owns `cf` and no other list keeps a reference to it.
function _add_monomial!(z::PBWPoly{T}, exp::Vector{Int}, cf::T, copy_coeff::Bool) where {T}
  if iszero(cf)
    return z
  end
  prev = nothing
  node = z.head
  while node !== nothing
    cmp = _monomial_cmp(node.exp, exp)
    if cmp == 0
      node.coeff = add!(node.coeff, node.coeff, cf)
      if iszero(node.coeff)
        if prev === nothing
          z.head = node.next
        else
          prev.next = node.next
        end
        z.len -= 1
      end
      return z
    elseif cmp < 0
      break
    end
    prev = node
    node = node.next
  end
  fresh = PBWTerm{T}(copy_coeff ? deepcopy(cf) : cf, copy(exp), node)
  if prev === nothing
    z.head = fresh
  else
    prev.next = fresh
  end
  z.len += 1
  return z
end

function _merge!(z::PBWPoly{T}, x::PBWPoly{T}, y::PBWPoly{T}, subtract::Bool) where {T}
  zero!(z)
  nx = x.head
  ny = y.head
  tail = nothing
  while nx !== nothing && ny !== nothing
    cmp = _monomial_cmp(nx.exp, ny.exp)
    if cmp > 0
      tail = _link!(z, tail, deepcopy(nx.coeff), copy(nx.exp))
      nx = nx.next
    elseif cmp < 0
      c = subtract ? -ny.coeff : deepcopy(ny.coeff)
      if !iszero(c)
        tail = _link!(z, tail, c, copy(ny.exp))
      end
      ny = ny.next
    else
      c = subtract ? nx.coeff - ny.coeff : nx.coeff + ny.coeff
      if !iszero(c)
        tail = _link!(z, tail, c, copy(nx.exp))
      end
      nx = nx.next
      ny = ny.next
    end
  end
  while nx !== nothing
    tail = _link!(z, tail, deepcopy(nx.coeff), copy(nx.exp))
    nx = nx.next
  end
  while ny !== nothing
    c = subtract ? -ny.coeff : deepcopy(ny.coeff)
    if !iszero(c)
      tail = _link!(z, tail, c, copy(ny.exp))
    end
    ny = ny.next
  end
  return z
end

function _insert_copy!(
  z::PBWPoly{T},
  prev::Union{Nothing,PBWTerm{T}},
  node::Union{Nothing,PBWTerm{T}},
  coeff::T,
  exp::Vector{Int},
) where {T}
  fresh = PBWTerm{T}(coeff, copy(exp), node)
  if prev === nothing
    z.head = fresh
  else
    prev.next = fresh
  end
  z.len += 1
  return fresh
end

# Add or subtract `y` into `z` in place. `z` and `y` must be distinct lists.
function _add_into!(z::PBWPoly{T}, y::PBWPoly{T}, subtract::Bool) where {T}
  prev = nothing
  node = z.head
  ny = y.head
  while node !== nothing && ny !== nothing
    cmp = _monomial_cmp(node.exp, ny.exp)
    if cmp > 0
      prev = node
      node = node.next
    elseif cmp < 0
      c = subtract ? -ny.coeff : deepcopy(ny.coeff)
      if !iszero(c)
        prev = _insert_copy!(z, prev, node, c, ny.exp)
      end
      ny = ny.next
    else
      node.coeff = subtract ? sub!(node.coeff, node.coeff, ny.coeff) :
                   add!(node.coeff, node.coeff, ny.coeff)
      if iszero(node.coeff)
        if prev === nothing
          z.head = node.next
        else
          prev.next = node.next
        end
        z.len -= 1
        node = node.next
      else
        prev = node
        node = node.next
      end
      ny = ny.next
    end
  end
  while ny !== nothing
    c = subtract ? -ny.coeff : deepcopy(ny.coeff)
    if !iszero(c)
      prev = _insert_copy!(z, prev, node, c, ny.exp)
    end
    ny = ny.next
  end
  return z
end

function _double!(z::PBWPoly{T}) where {T}
  node = z.head
  while node !== nothing
    node.coeff = add!(node.coeff, node.coeff, node.coeff)
    node = node.next
  end
  return z
end

function add!(z::PBWPoly{T}, x::PBWPoly{T}, y::PBWPoly{T}) where {T}
  if x === y
    if z === x
      return _double!(z)
    end
    set!(z, x)
    return _double!(z)
  elseif z === x
    return _add_into!(z, y, false)
  elseif z === y
    return _add_into!(z, x, false)
  end
  return _merge!(z, x, y, false)
end

function sub!(z::PBWPoly{T}, x::PBWPoly{T}, y::PBWPoly{T}) where {T}
  if x === y
    return zero!(z)
  elseif z === y
    # `z = x - z`. Snapshot the old destination, then write into `z`.
    yy = deepcopy(y)
    if z === x
      return _add_into!(z, yy, true)
    end
    return _merge!(z, x, yy, true)
  elseif z === x
    return _add_into!(z, y, true)
  end
  return _merge!(z, x, y, true)
end

function neg!(z::PBWPoly{T}, x::PBWPoly{T}) where {T}
  if z === x
    node = z.head
    while node !== nothing
      node.coeff = -node.coeff
      node = node.next
    end
    return z
  end
  zero!(z)
  node = x.head
  tail = nothing
  while node !== nothing
    tail = _link!(z, tail, -node.coeff, copy(node.exp))
    node = node.next
  end
  return z
end

function mul!(z::PBWPoly{T}, x::PBWPoly{T}, a::T) where {T}
  if iszero(a)
    return zero!(z)
  elseif isone(a)
    return set!(z, x)
  end
  if z === x
    node = z.head
    while node !== nothing
      node.coeff = mul!(node.coeff, node.coeff, a)
      node = node.next
    end
    return z
  end
  zero!(z)
  node = x.head
  tail = nothing
  while node !== nothing
    tail = _link!(z, tail, node.coeff * a, copy(node.exp))
    node = node.next
  end
  return z
end

function div!(z::PBWPoly{T}, x::PBWPoly{T}, a::T) where {T}
  if iszero(a)
    throw(DivideError())
  end
  if isone(a)
    return set!(z, x)
  end
  if z === x
    node = z.head
    while node !== nothing
      node.coeff = divexact(node.coeff, a)
      node = node.next
    end
    return z
  end
  zero!(z)
  node = x.head
  tail = nothing
  while node !== nothing
    tail = _link!(z, tail, divexact(node.coeff, a), copy(node.exp))
    node = node.next
  end
  return z
end

function add!(z::PBWAlgebraElem{T}, x::PBWAlgebraElem{T}, y::PBWAlgebraElem{T}) where {T}
  check_parent(z, x)
  check_parent(x, y)
  add!(z.poly, x.poly, y.poly)
  return z
end

function sub!(z::PBWAlgebraElem{T}, x::PBWAlgebraElem{T}, y::PBWAlgebraElem{T}) where {T}
  check_parent(z, x)
  check_parent(x, y)
  sub!(z.poly, x.poly, y.poly)
  return z
end

function neg!(z::PBWAlgebraElem{T}, x::PBWAlgebraElem{T}) where {T}
  check_parent(z, x)
  neg!(z.poly, x.poly)
  return z
end

function +(x::PBWAlgebraElem{T}, y::PBWAlgebraElem{T}) where {T}
  check_parent(x, y)
  return add!(zero(x), x, y)
end

function -(x::PBWAlgebraElem{T}, y::PBWAlgebraElem{T}) where {T}
  check_parent(x, y)
  return sub!(zero(x), x, y)
end

function -(x::PBWAlgebraElem)
  return neg!(zero(x), x)
end

function ^(x::PBWAlgebraElem, n::Int)
  if n < 0
    throw(DomainError(n, "exponent must be non-negative"))
  end
  if n == 0
    return one(parent(x))
  elseif n == 1
    return deepcopy(x)
  elseif iszero(x)
    return zero(parent(x))
  end
  base = deepcopy(x)
  result = one(parent(x))
  while n > 0
    if isodd(n)
      result = mul!(result, result, base)
    end
    n >>= 1
    if n > 0
      base = mul!(base, base, base)
    end
  end
  return result
end

function divexact_right(x::PBWAlgebraElem{T}, a::T; check::Bool=true) where {T<:NCRingElem}
  if iszero(a)
    throw(DivideError())
  end
  z = zero(x)
  node = x.poly.head
  tail = nothing
  while node !== nothing
    tail = _link!(z.poly, tail, divexact(node.coeff, a), copy(node.exp))
    node = node.next
  end
  return z
end

function divexact_right(x::PBWAlgebraElem{T}, y::PBWAlgebraElem{T}; check::Bool=true) where {T}
  check_parent(x, y)
  if iszero(y)
    throw(DivideError())
  end
  @req is_constant(y) "exact division by a non-constant is not implemented"
  return divexact_right(x, constant_coefficient(y); check=check)
end

function divexact_left(x::PBWAlgebraElem{T}, y::PBWAlgebraElem{T}; check::Bool=true) where {T}
  # Coefficients are central, so left and right division by a constant agree.
  return divexact_right(x, y; check=check)
end

###############################################################################
#
#   Multiplication
#
###############################################################################

function *(x::PBWAlgebraElem{T}, y::PBWAlgebraElem{T}) where {T}
  check_parent(x, y)
  return mul!(zero(x), x, y)
end

function mul!(z::PBWAlgebraElem{T}, x::PBWAlgebraElem{T}, y::PBWAlgebraElem{T}) where {T}
  check_parent(z, x)
  check_parent(x, y)
  if z === x || z === y
    tmp = PBWPoly{T}()
    _mul!(parent(z), tmp, x.poly, y.poly)
    z.poly.head = tmp.head
    z.poly.len = tmp.len
  else
    _mul!(parent(z), z.poly, x.poly, y.poly)
  end
  return z
end

function mul!(z::PBWAlgebraElem{T}, x::PBWAlgebraElem{T}, a::T) where {T}
  check_parent(z, x)
  mul!(z.poly, x.poly, a)
  return z
end

function div!(z::PBWAlgebraElem{T}, x::PBWAlgebraElem{T}, a::T) where {T}
  check_parent(z, x)
  div!(z.poly, x.poly, a)
  return z
end

function addmul!(z::PBWAlgebraElem{T}, x::PBWAlgebraElem{T}, a::T) where {T}
  check_parent(z, x)
  _addmul_poly!(z.poly, x.poly, a)
  return z
end

function submul!(z::PBWAlgebraElem{T}, x::PBWAlgebraElem{T}, a::T) where {T}
  check_parent(z, x)
  # In characteristic 2, `-a == a` and subtraction agrees with addition.
  _addmul_poly!(z.poly, x.poly, -a)
  return z
end

function swap!(x::PBWAlgebraElem{T}, y::PBWAlgebraElem{T}) where {T}
  check_parent(x, y)
  x.poly.head, y.poly.head = y.poly.head, x.poly.head
  x.poly.len, y.poly.len = y.poly.len, x.poly.len
  return x
end

function _mul!(A::PBWAlgebra{T}, z::PBWPoly{T}, x::PBWPoly{T}, y::PBWPoly{T}) where {T}
  zero!(z)
  nx = x.head
  while nx !== nothing
    ny = y.head
    while ny !== nothing
      _addmul_monomials!(A, z, nx.exp, ny.exp, nx.coeff * ny.coeff)
      ny = ny.next
    end
    nx = nx.next
  end
  return z
end

function _mul_poly_monomial!(
  A::PBWAlgebra{T},
  z::PBWPoly{T},
  x::PBWPoly{T},
  y::Vector{Int},
) where {T}
  zero!(z)
  node = x.head
  while node !== nothing
    _addmul_monomials!(A, z, node.exp, y, node.coeff)
    node = node.next
  end
  return z
end

function _mul_monomial_poly!(
  A::PBWAlgebra{T},
  z::PBWPoly{T},
  x::Vector{Int},
  y::PBWPoly{T},
) where {T}
  zero!(z)
  node = y.head
  if node === nothing
    return z
  end
  xl = findlast(!iszero, x)
  if xl === nothing
    return set!(z, y)
  end
  # Lex order puts the smallest starting index on the head. If that term
  # concatenates with `x`, every later term does as well.
  yf = findfirst(!iszero, node.exp)
  if yf === nothing || xl <= yf
    tail = nothing
    while node !== nothing
      tail = _link!(z, tail, deepcopy(node.coeff), x .+ node.exp)
      node = node.next
    end
    return z
  end
  while node !== nothing
    _addmul_monomials!(A, z, x, node.exp, node.coeff)
    node = node.next
  end
  return z
end

# Add `cf * x * y` to `z`, with `x` and `y` exponent vectors. Neither vector
# is modified: the PBW rewrite only mutates copies.
function _addmul_monomials!(
  A::PBWAlgebra{T},
  z::PBWPoly{T},
  x::Vector{Int},
  y::Vector{Int},
  cf::T,
) where {T}
  if iszero(cf)
    return z
  end
  xl = findlast(!iszero, x)
  if xl === nothing
    _add_monomial!(z, y, cf, false)
    return z
  end
  yf = findfirst(!iszero, y)
  if yf === nothing
    _add_monomial!(z, x, cf, false)
    return z
  end

  # Already in PBW order: the left monomial ends at or before the right one starts.
  if xl <= yf
    _add_monomial!(z, x .+ y, cf, false)
    return z
  end

  xll = findprev(!iszero, x, xl - 1)
  yff = findnext(!iszero, y, yf + 1)
  if xll === nothing && yff === nothing
    _addmul_generators!(A, z, xl, x[xl], yf, y[yf], cf)
    return z
  end

  tmp = PBWPoly{T}()
  _addmul_generators!(A, tmp, xl, x[xl], yf, y[yf], cf)
  tmp2 = PBWPoly{T}()
  if yff !== nothing
    rest = copy(y)
    rest[yf] = 0
    _mul_poly_monomial!(A, tmp2, tmp, rest)
  else
    tmp2.head, tmp.head = tmp.head, tmp2.head
    tmp2.len, tmp.len = tmp.len, tmp2.len
  end
  if xll !== nothing
    prefix = copy(x)
    prefix[xl] = 0
    _mul_monomial_poly!(A, tmp, prefix, tmp2)
  else
    tmp.head, tmp2.head = tmp2.head, tmp.head
    tmp.len, tmp2.len = tmp2.len, tmp.len
  end
  return add!(z, z, tmp)
end

# Add `cf * x_i^n * x_j^m` with i > j, using the cached multiplication table.
function _addmul_generators!(
  A::PBWAlgebra{T},
  z::PBWPoly{T},
  i::Int,
  n::Int,
  j::Int,
  m::Int,
  cf::T,
) where {T}
  # Re-read `A.mult[ind]` after every recursive multiply: filling one entry can
  # grow this same table and replace the matrix.
  ind = _relation_index(length(A.vars), j, i)
  table = A.mult[ind]
  if size(table, 1) == 1
    exp = zeros(Int, length(A.vars))
    exp[i] = n
    exp[j] = m
    factor = _head_node(table[1, 1]).coeff^(n * m)
    _add_monomial!(z, exp, factor * cf, false)
    return z
  end

  req = max(n, m)
  if size(table, 1) >= req && isassigned(table, n, m)
    return _addmul_poly!(z, table[n, m], cf)
  elseif size(table, 1) < req
    newsize = req + 5
    grown = Matrix{PBWPoly{T}}(undef, newsize, newsize)
    for col in 1:size(table, 2)
      for row in 1:size(table, 1)
        if isassigned(table, row, col)
          grown[row, col] = table[row, col]
        end
      end
    end
    A.mult[ind] = grown
  end

  higher = zeros(Int, length(A.vars))
  higher[i] = 1
  for k in 2:n
    if !isassigned(A.mult[ind], k, 1)
      prev = A.mult[ind][k - 1, 1]
      slot = PBWPoly{T}()
      A.mult[ind][k, 1] = slot
      _mul_monomial_poly!(A, slot, higher, prev)
    end
  end

  lower = zeros(Int, length(A.vars))
  lower[j] = 1
  for k in 2:m
    if !isassigned(A.mult[ind], n, k)
      prev = A.mult[ind][n, k - 1]
      slot = PBWPoly{T}()
      A.mult[ind][n, k] = slot
      _mul_poly_monomial!(A, slot, prev, lower)
    end
  end
  return _addmul_poly!(z, A.mult[ind][n, m], cf)
end

function _addmul_poly!(z::PBWPoly{T}, x::PBWPoly{T}, a::T) where {T}
  if iszero(a)
    return z
  end
  if isone(a)
    return add!(z, z, x)
  end
  if z === x
    # `z = z + a*z = (1+a)*z`. Snapshot so the walk still sees the old terms.
    x = deepcopy(x)
  end
  prev = nothing
  node = z.head
  nx = x.head
  while node !== nothing && nx !== nothing
    cmp = _monomial_cmp(node.exp, nx.exp)
    if cmp > 0
      prev = node
      node = node.next
    elseif cmp < 0
      c = nx.coeff * a
      if !iszero(c)
        prev = _insert_copy!(z, prev, node, c, nx.exp)
      end
      nx = nx.next
    else
      node.coeff = addmul!(node.coeff, nx.coeff, a)
      if iszero(node.coeff)
        if prev === nothing
          z.head = node.next
        else
          prev.next = node.next
        end
        z.len -= 1
        node = node.next
      else
        prev = node
        node = node.next
      end
      nx = nx.next
    end
  end
  while nx !== nothing
    c = nx.coeff * a
    if !iszero(c)
      prev = _insert_copy!(z, prev, node, c, nx.exp)
    end
    nx = nx.next
  end
  return z
end

###############################################################################
#
#   Conformance
#
###############################################################################

function AbstractAlgebra.ConformanceTests.generate_element(A::PBWAlgebra)
  z = zero(A)
  for _ in 1:rand(0:3)
    exp = [rand(0:3) for _ in 1:length(A.vars)]
    add_monomial!(z.poly, exp, AbstractAlgebra.ConformanceTests.generate_element(coefficient_ring(A)))
  end
  return z
end
