###############################################################################
#
#   Tensor products of PBW algebras
#
#   The tensor product of PBW algebras `A_1, ..., A_n` is again a PBW algebra,
#   on the concatenated generating set. Relations inside one factor are the
#   original PBW relations. Relations between distinct factors are
#   quasi-commutations `y * x = c * x * y` read from an exchange matrix.
#   The default exchange is `c = 1`, so the factors commute.
#
###############################################################################

@attributes mutable struct PBWAlgebraTensorProduct{T} <: NCRing
  algebra::PBWAlgebra{T}
  factors::Vector{PBWAlgebra{T}}
  offsets::Vector{Int}

  function PBWAlgebraTensorProduct{T}(
    algebra::PBWAlgebra{T},
    factors::Vector{PBWAlgebra{T}},
    offsets::Vector{Int},
  ) where {T}
    return new{T}(algebra, factors, offsets)
  end
end

mutable struct PBWAlgebraTensorProductElem{T} <: NCRingElem
  parent::PBWAlgebraTensorProduct{T}
  elem::PBWAlgebraElem{T}
end

###############################################################################
#
#   Constructors
#
###############################################################################

function _factor_offsets(factors::Vector{PBWAlgebra{T}}) where {T}
  offsets = Vector{Int}(undef, length(factors))
  pos = 0
  for k in eachindex(factors)
    offsets[k] = pos
    pos += number_of_generators(factors[k])
  end
  return offsets
end

function _tensor_symbols(factors::Vector{PBWAlgebra{T}}) where {T}
  vars = Symbol[]
  for k in eachindex(factors)
    for s in symbols(factors[k])
      push!(vars, Symbol(string(s), "{", k, "}"))
    end
  end
  return vars
end

function _embed_exponents(exp::Vector{Int}, ntot::Int, offset::Int)
  out = zeros(Int, ntot)
  for i in eachindex(exp)
    out[offset + i] = exp[i]
  end
  return out
end

function _embed_poly(p::PBWPoly{T}, ntot::Int, offset::Int) where {T}
  z = PBWPoly{T}()
  node = p.head
  while node !== nothing
    add_monomial!(z, _embed_exponents(node.exp, ntot, offset), node.coeff)
    node = node.next
  end
  return z
end

function _pair_slot(nfactors::Int, a::Int, b::Int)
  # Pairs in the order (1,2), (1,3), ..., (1,n), (2,3), ...
  return _relation_index(nfactors, a, b)
end

function _is_exchange_matrix(E)
  return !(E isa AbstractVector) && applicable(size, E) && length(size(E)) == 2
end

function _exchange_coefficient(C, entry)
  c = C(entry)
  @req !iszero(c) "exchange coefficients must be nonzero"
  return c
end

function _default_exchange(C, factors::Vector{PBWAlgebra{T}}) where {T}
  n = length(factors)
  mats = Matrix{T}[]
  oneC = one(C)
  for a in 1:(n - 1)
    for b in (a + 1):n
      push!(mats, fill(oneC, number_of_generators(factors[a]), number_of_generators(factors[b])))
    end
  end
  return mats
end

function _normalize_exchange(
  C,
  factors::Vector{PBWAlgebra{T}},
  exchange,
) where {T}
  n = length(factors)
  npairs = div(n * (n - 1), 2)
  if exchange === nothing
    return _default_exchange(C, factors)
  end

  mats = if n == 2 && _is_exchange_matrix(exchange)
    [exchange]
  elseif exchange isa AbstractVector || exchange isa Tuple
    collect(exchange)
  else
    throw(ArgumentError("exchange must be a matrix, or a vector of matrices"))
  end
  @req length(mats) == npairs "expected $npairs exchange matrices for $n factors, got $(length(mats))"

  out = Vector{Matrix{T}}(undef, npairs)
  k = 1
  for a in 1:(n - 1)
    for b in (a + 1):n
      M = mats[k]
      na = number_of_generators(factors[a])
      nb = number_of_generators(factors[b])
      @req size(M) == (na, nb) "exchange matrix for factors $a and $b must be $na x $nb"
      converted = Matrix{T}(undef, na, nb)
      for i in 1:na, j in 1:nb
        converted[i, j] = _exchange_coefficient(C, M[i, j])
      end
      out[k] = converted
      k += 1
    end
  end
  return out
end

function _tensor_relations(
  factors::Vector{PBWAlgebra{T}},
  offsets::Vector{Int},
  exchange::Vector{Matrix{T}},
) where {T}
  ntot = offsets[end] + number_of_generators(factors[end])
  nfac = length(factors)
  rels = PBWPoly{T}[]
  owner = zeros(Int, ntot)
  for k in 1:nfac
    for i in 1:number_of_generators(factors[k])
      owner[offsets[k] + i] = k
    end
  end

  for i in 1:(ntot - 1)
    for j in (i + 1):ntot
      fi = owner[i]
      fj = owner[j]
      if fi == fj
        A = factors[fi]
        local_i = i - offsets[fi]
        local_j = j - offsets[fi]
        rel = A.mult[_relation_index(number_of_generators(A), local_i, local_j)][1, 1]
        push!(rels, _embed_poly(rel, ntot, offsets[fi]))
      else
        # `j` lies in the later factor. The exchange entry is the scalar `c`
        # in `x_j * x_i = c * x_i * x_j`.
        M = exchange[_pair_slot(nfac, fi, fj)]
        c = M[i - offsets[fi], j - offsets[fj]]
        rel = PBWPoly{T}()
        exp = zeros(Int, ntot)
        exp[i] = 1
        exp[j] = 1
        add_monomial!(rel, exp, c)
        push!(rels, rel)
      end
    end
  end
  return rels
end

@doc raw"""
    tensor_product(A::PBWAlgebra...; exchange=nothing) -> PBWAlgebraTensorProduct

Return the tensor product of the PBW algebras `A`.

The result is a PBW algebra on the concatenated generators of the factors.
Relations inside one factor are unchanged. For generators `x` and `y` of two
distinct factors, with `x` in the earlier factor, the exchange datum supplies
the scalar `c` in

```
y * x = c * x * y.
```

If `exchange` is omitted, every such scalar is `1`, so the factors commute.

For two factors, `exchange` is a matrix whose rows index the generators of the
first factor and whose columns index the generators of the second. For more
than two factors, `exchange` is a vector of those matrices, in the pair order
`(1,2), (1,3), ..., (2,3), ...`.
"""
function tensor_product(
  A::PBWAlgebra{T},
  Bs::PBWAlgebra{T}...;
  exchange=nothing,
) where {T}
  factors = PBWAlgebra{T}[A, Bs...]
  @req !isempty(factors) "tensor product needs at least one algebra"
  C = coefficient_ring(A)
  for B in Bs
    @req coefficient_ring(B) === C "coefficient rings must agree"
  end

  offsets = _factor_offsets(factors)
  mats = _normalize_exchange(C, factors, exchange)
  rels = _tensor_relations(factors, offsets, mats)
  alg = _pbw_algebra(C, _tensor_symbols(factors), rels)
  return PBWAlgebraTensorProduct{T}(alg, factors, offsets)
end

function _embed_factor_elem(
  Tprod::PBWAlgebraTensorProduct{S},
  k::Int,
  x::PBWAlgebraElem{S},
) where {S}
  A = Tprod.algebra
  z = zero(A)
  offset = Tprod.offsets[k]
  ntot = number_of_generators(A)
  node = x.poly.head
  while node !== nothing
    add_monomial!(z.poly, _embed_exponents(node.exp, ntot, offset), node.coeff)
    node = node.next
  end
  return z
end

@doc raw"""
    (T::PBWAlgebraTensorProduct)(xs::PBWAlgebraElem...) -> PBWAlgebraTensorProductElem

Return the pure tensor of `xs[1]`, `xs[2]`, and so on.
"""
function (Tprod::PBWAlgebraTensorProduct{S})(xs::PBWAlgebraElem{S}...) where {S}
  @req length(xs) == length(Tprod.factors) "expected one element from each factor"
  z = one(Tprod.algebra)
  for k in eachindex(xs)
    @req parent(xs[k]) === Tprod.factors[k] "parent mismatch"
    z *= _embed_factor_elem(Tprod, k, xs[k])
  end
  return PBWAlgebraTensorProductElem{S}(Tprod, z)
end

function (Tprod::PBWAlgebraTensorProduct{S})() where {S}
  return zero(Tprod)
end

function (Tprod::PBWAlgebraTensorProduct{S})(a::S) where {S}
  return PBWAlgebraTensorProductElem{S}(Tprod, Tprod.algebra(a))
end

function (Tprod::PBWAlgebraTensorProduct{S})(a::RingElement) where {S}
  return PBWAlgebraTensorProductElem{S}(Tprod, Tprod.algebra(a))
end

function (Tprod::PBWAlgebraTensorProduct{S})(x::PBWAlgebraTensorProductElem{S}) where {S}
  @req parent(x) === Tprod "parent mismatch"
  return x
end

###############################################################################
#
#   Type system
#
###############################################################################

elem_type(::Type{PBWAlgebraTensorProduct{T}}) where {T} = PBWAlgebraTensorProductElem{T}

parent_type(::Type{PBWAlgebraTensorProductElem{T}}) where {T} = PBWAlgebraTensorProduct{T}

is_domain_type(::Type{PBWAlgebraTensorProductElem{T}}) where {T} = false

is_exact_type(::Type{PBWAlgebraTensorProductElem{T}}) where {T} = is_exact_type(T)

function promote_rule(::Type{PBWAlgebraTensorProductElem{T}}, ::Type{U}) where {T,U<:RingElement}
  return AbstractAlgebra.promote_rule(T, U) === T ? PBWAlgebraTensorProductElem{T} : Union{}
end

###############################################################################
#
#   Accessors
#
###############################################################################

parent(x::PBWAlgebraTensorProductElem) = x.parent

base_ring(Tprod::PBWAlgebraTensorProduct{T}) where {T} = base_ring(Tprod.algebra)::parent_type(T)

coefficient_ring(Tprod::PBWAlgebraTensorProduct) = coefficient_ring(Tprod.algebra)

base_ring_type(::Type{PBWAlgebraTensorProduct{T}}) where {T} = parent_type(T)

coefficient_ring_type(::Type{PBWAlgebraTensorProduct{T}}) where {T} = parent_type(T)

characteristic(Tprod::PBWAlgebraTensorProduct) = characteristic(Tprod.algebra)

@doc raw"""
    factors(T::PBWAlgebraTensorProduct) -> Vector

Return the PBW algebras whose tensor product is `T`.
"""
factors(Tprod::PBWAlgebraTensorProduct) = Tprod.factors

function algebra(Tprod::PBWAlgebraTensorProduct)
  return Tprod.algebra
end

number_of_generators(Tprod::PBWAlgebraTensorProduct) = number_of_generators(Tprod.algebra)

function gen(Tprod::PBWAlgebraTensorProduct, i::Int)
  return PBWAlgebraTensorProductElem(Tprod, gen(Tprod.algebra, i))
end

gens(Tprod::PBWAlgebraTensorProduct) = [gen(Tprod, i) for i in 1:number_of_generators(Tprod)]

length(x::PBWAlgebraTensorProductElem) = length(x.elem)

###############################################################################
#
#   Copying, hashing, printing
#
###############################################################################

function deepcopy_internal(Tprod::PBWAlgebraTensorProduct{T}, dict::IdDict) where {T}
  return get!(dict, Tprod) do
    factors = PBWAlgebra{T}[deepcopy_internal(A, dict) for A in Tprod.factors]
    U = PBWAlgebraTensorProduct{T}(
      deepcopy_internal(Tprod.algebra, dict),
      factors,
      copy(Tprod.offsets),
    )
    if isdefined(Tprod, :__attrs)
      U.__attrs = deepcopy_internal(Tprod.__attrs, dict)
    end
    return U
  end
end

function deepcopy_internal(x::PBWAlgebraTensorProductElem{T}, dict::IdDict) where {T}
  return get!(dict, x) do
    PBWAlgebraTensorProductElem{T}(
      get(dict, x.parent, x.parent),
      deepcopy_internal(x.elem, dict),
    )
  end
end

function hash(x::PBWAlgebraTensorProductElem, h::UInt)
  b = 0x4f1c2a90d7e35b18 % UInt
  h = hash(objectid(parent(x)), h)
  h = hash(x.elem, h)
  return xor(h, b)
end

function _tensor_symbol()
  # Default printing is ASCII. The unicode tensor sign is used only when the
  # AbstractAlgebra/Oscar unicode preference allows it.
  return is_unicode_allowed() ? "\u2297" : "(x)"
end

# `AbstractAlgebra` has no tensor operator for expressions, so a pure tensor is
# a single leaf. The coefficient in front of it is an ordinary factor of a
# product, and is put in parentheses by the same rules as for polynomials.
function _expressify_pure_tensor(monomials::Vector)
  plain = join(map(AbstractAlgebra.expr_to_string, monomials), " $(_tensor_symbol()) ")
  latex = join(map(AbstractAlgebra.expr_to_latex_string, monomials), " \\otimes ")
  return Expr(:latex_form, plain, latex)
end

function _expressify_monomial(factors::Vector)
  isempty(factors) && return 1
  length(factors) == 1 && return only(factors)
  return Expr(:call, :*, factors...)
end

function _expressify_factor_monomial(A::PBWAlgebra, exp::Vector{Int}, offset::Int)
  factors = []
  for (i, x) in enumerate(symbols(A))
    e = exp[offset + i]
    e == 0 && continue
    push!(factors, e == 1 ? x : Expr(:call, :^, x, e))
  end
  return _expressify_monomial(factors)
end

function expressify(a::PBWAlgebraTensorProductElem; context=nothing)
  Tprod = parent(a)
  sum = Expr(:call, :+)
  for (c, exp) in zip(coefficients(a.elem), exponent_vectors(a.elem))
    prod = Expr(:call, :*, expressify(c; context=context))
    if !all(iszero, exp)
      monomials = [
        _expressify_factor_monomial(A, exp, offset) for
        (A, offset) in zip(Tprod.factors, Tprod.offsets)
      ]
      push!(prod.args, _expressify_pure_tensor(monomials))
    end
    push!(sum.args, prod)
  end
  return sum
end

@enable_all_show_via_expressify PBWAlgebraTensorProductElem

function show(io::IO, mime::MIME"text/plain", Tprod::PBWAlgebraTensorProduct)
  @show_name(io, Tprod)
  @show_special(io, mime, Tprod)
  n = length(Tprod.factors)
  print(io, "Tensor product of ", ItemQuantity(n, "PBW algebra"))
  println(io)
  io = pretty(io)
  print(io, Indent(), "over ", Lowercase(), coefficient_ring(Tprod))
  print(io, Dedent())
end

function show(io::IO, Tprod::PBWAlgebraTensorProduct)
  @show_name(io, Tprod)
  @show_special(io, Tprod)
  if is_terse(io)
    print(pretty(io), LowercaseOff(), "Tensor product of PBW algebras")
  else
    io = pretty(io)
    print(io, LowercaseOff(), "Tensor product of ", ItemQuantity(length(Tprod.factors), "PBW algebra"))
    print(terse(io), " over ", Lowercase(), coefficient_ring(Tprod))
  end
end

###############################################################################
#
#   Predicates and arithmetic
#
###############################################################################

function ==(x::PBWAlgebraTensorProductElem{T}, y::PBWAlgebraTensorProductElem{T}) where {T}
  check_parent(x, y)
  return x.elem == y.elem
end

iszero(x::PBWAlgebraTensorProductElem) = iszero(x.elem)

isone(x::PBWAlgebraTensorProductElem) = isone(x.elem)

is_constant(x::PBWAlgebraTensorProductElem) = is_constant(x.elem)

is_unit(x::PBWAlgebraTensorProductElem) = is_unit(x.elem)

function one(Tprod::PBWAlgebraTensorProduct{T}) where {T}
  return PBWAlgebraTensorProductElem{T}(Tprod, one(Tprod.algebra))
end

function zero(Tprod::PBWAlgebraTensorProduct{T}) where {T}
  return PBWAlgebraTensorProductElem{T}(Tprod, zero(Tprod.algebra))
end

function one!(x::PBWAlgebraTensorProductElem)
  one!(x.elem)
  return x
end

function zero!(x::PBWAlgebraTensorProductElem)
  zero!(x.elem)
  return x
end

function add!(
  z::PBWAlgebraTensorProductElem{T},
  x::PBWAlgebraTensorProductElem{T},
  y::PBWAlgebraTensorProductElem{T},
) where {T}
  check_parent(z, x)
  check_parent(x, y)
  add!(z.elem, x.elem, y.elem)
  return z
end

function sub!(
  z::PBWAlgebraTensorProductElem{T},
  x::PBWAlgebraTensorProductElem{T},
  y::PBWAlgebraTensorProductElem{T},
) where {T}
  check_parent(z, x)
  check_parent(x, y)
  sub!(z.elem, x.elem, y.elem)
  return z
end

function neg!(z::PBWAlgebraTensorProductElem{T}, x::PBWAlgebraTensorProductElem{T}) where {T}
  check_parent(z, x)
  neg!(z.elem, x.elem)
  return z
end

function mul!(
  z::PBWAlgebraTensorProductElem{T},
  x::PBWAlgebraTensorProductElem{T},
  y::PBWAlgebraTensorProductElem{T},
) where {T}
  check_parent(z, x)
  check_parent(x, y)
  mul!(z.elem, x.elem, y.elem)
  return z
end

function mul!(z::PBWAlgebraTensorProductElem{T}, x::PBWAlgebraTensorProductElem{T}, a::T) where {T}
  check_parent(z, x)
  mul!(z.elem, x.elem, a)
  return z
end

function div!(z::PBWAlgebraTensorProductElem{T}, x::PBWAlgebraTensorProductElem{T}, a::T) where {T}
  check_parent(z, x)
  div!(z.elem, x.elem, a)
  return z
end

function +(x::PBWAlgebraTensorProductElem{T}, y::PBWAlgebraTensorProductElem{T}) where {T}
  check_parent(x, y)
  return add!(zero(x), x, y)
end

function -(x::PBWAlgebraTensorProductElem{T}, y::PBWAlgebraTensorProductElem{T}) where {T}
  check_parent(x, y)
  return sub!(zero(x), x, y)
end

function -(x::PBWAlgebraTensorProductElem)
  return neg!(zero(x), x)
end

function *(x::PBWAlgebraTensorProductElem{T}, y::PBWAlgebraTensorProductElem{T}) where {T}
  check_parent(x, y)
  return mul!(zero(x), x, y)
end

function ^(x::PBWAlgebraTensorProductElem, n::Int)
  return PBWAlgebraTensorProductElem(parent(x), x.elem^n)
end

function divexact_right(
  x::PBWAlgebraTensorProductElem{T}, a::T; check::Bool=true
) where {T<:NCRingElem}
  return PBWAlgebraTensorProductElem(parent(x), divexact_right(x.elem, a; check=check))
end

function divexact_right(
  x::PBWAlgebraTensorProductElem{T},
  y::PBWAlgebraTensorProductElem{T};
  check::Bool=true,
) where {T}
  check_parent(x, y)
  return PBWAlgebraTensorProductElem(parent(x), divexact_right(x.elem, y.elem; check=check))
end

function divexact_left(
  x::PBWAlgebraTensorProductElem{T},
  y::PBWAlgebraTensorProductElem{T};
  check::Bool=true,
) where {T}
  check_parent(x, y)
  return PBWAlgebraTensorProductElem(parent(x), divexact_left(x.elem, y.elem; check=check))
end

function AbstractAlgebra.ConformanceTests.generate_element(Tprod::PBWAlgebraTensorProduct)
  return PBWAlgebraTensorProductElem(
    Tprod,
    AbstractAlgebra.ConformanceTests.generate_element(Tprod.algebra),
  )
end

###############################################################################
#
#   Negative part of a quantum group
#
###############################################################################

function _positive_root_of_generator(U::NegQuantumGroup, i::Int)
  R = root_system(U)
  for beta in 1:number_of_positive_roots(R)
    if U.cvx[beta] == i
      cfs = oscar_coefficients(positive_root(R, beta))
      return Int[Int(cfs[k]) for k in 1:length(cfs)]
    end
  end
  error("PBW generator index out of range")
end

function _generator_root_table(U::NegQuantumGroup)
  n = number_of_generators(U)
  roots = Vector{Vector{Int}}(undef, n)
  for i in 1:n
    roots[i] = _positive_root_of_generator(U, i)
  end
  return roots
end

function _bilinear_pair(B::ZZMatrix, u::Vector{Int}, v::Vector{Int})
  s = 0
  for i in eachindex(u)
    ui = u[i]
    iszero(ui) && continue
    for j in eachindex(v)
      vj = v[j]
      iszero(vj) && continue
      s += ui * Int(B[i, j]) * vj
    end
  end
  return s
end

function _kashiwara_exchange(U::NegQuantumGroup, V::NegQuantumGroup)
  @req cartan_matrix(root_system(U)) == cartan_matrix(root_system(V)) "root systems must agree"
  @req coefficient_ring(U) === coefficient_ring(V) "coefficient rings must agree"
  @req U.bilinear_form == V.bilinear_form "bilinear forms must agree"
  q = gen(coefficient_ring(U))
  ru = _generator_root_table(U)
  rv = _generator_root_table(V)
  # Weights of the negative part lie in `Q_-`: the PBW generator for the
  # positive root `beta` has weight `-beta`. The pairing of two such weights is
  # the pairing of the positive roots. Kashiwara's convention is
  # `(a (x) b) * (x (x) y) = q^{-(wt b, wt x)} ax (x) by`, so the generator of
  # the second factor indexed by column `j` and the generator of the first
  # factor indexed by row `i` quasi-commute with scalar `q^{-(beta_j, beta_i)}`.
  E = Matrix{QuantumFieldElem}(undef, length(ru), length(rv))
  for i in eachindex(ru), j in eachindex(rv)
    E[i, j] = q^(-_bilinear_pair(U.bilinear_form, rv[j], ru[i]))
  end
  return E
end

@doc raw"""
    tensor_product(U::NegQuantumGroup...) -> PBWAlgebraTensorProduct

Return the tensor product of the negative parts of the quantum groups `U`,
as a tensor product of their PBW algebras.

The multiplication is the one compatible with Kashiwara's comultiplication
``\Delta(f_i) = f_i \otimes t_i^{-1} + 1 \otimes f_i``. For homogeneous
elements it is

```
(a \otimes b) * (x \otimes y) = q^{-(\mathrm{wt}(b), \mathrm{wt}(x))} ax \otimes by.
```

See M. Kashiwara, *On crystal bases of the `Q`-analogue of universal
enveloping algebras*, Duke Math. J. 63 (1991), (1.4.2), for the
comultiplication, and Y. Kimura, *Quantum unipotent subgroup and dual
canonical basis*, Kyoto J. Math. 52 (2012), section 2.1.10, for this form of
the twisted product. The same product, written with Lusztig's positive
grading, is in G. Lusztig, *Introduction to Quantum Groups*, section 1.2.2.
"""
function tensor_product(U::NegQuantumGroup, Vs::NegQuantumGroup...)
  factors = NegQuantumGroup[U, Vs...]
  algs = PBWAlgebra{QuantumFieldElem}[V.algebra for V in factors]
  n = length(factors)
  if n == 1
    return tensor_product(algs[1])
  end
  mats = Matrix{QuantumFieldElem}[]
  for a in 1:(n - 1)
    for b in (a + 1):n
      push!(mats, _kashiwara_exchange(factors[a], factors[b]))
    end
  end
  if n == 2
    return tensor_product(algs[1], algs[2]; exchange=mats[1])
  end
  return tensor_product(algs...; exchange=mats)
end

function (Tprod::PBWAlgebraTensorProduct{QuantumFieldElem})(xs::NegQuantumGroupElem...)
  return Tprod([x.elem for x in xs]...)
end
