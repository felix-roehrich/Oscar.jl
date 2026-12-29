###############################################################################
#
#   Negative part of a quantum group
#
#   Generators are the PBW root vectors for a convex order coming from a
#   reduced word for the longest Weyl group element. Relations are the F-F
#   commutation table, computed from the Cartan matrix and bilinear form
#   passed to the constructor. Only the F generators are built.
#
###############################################################################

@doc raw"""
    neg_quantum_group(R::RootSystem; bilinear_form::ZZMatrix=bilinear_form(R), w0::Union{Vector{<:Integer},Nothing}=nothing) -> NegQuantumGroup
    neg_quantum_group(QF::QuantumField, R::RootSystem; bilinear_form::ZZMatrix=bilinear_form(R), w0::Union{Vector{<:Integer},Nothing}=nothing) -> NegQuantumGroup

Return the negative part of a quantum group for the finite root system `R`.

The generators are the PBW root vectors for the convex order of a reduced word
`w0`. The default word is a reduced decomposition of the longest Weyl group
element. `bilinear_form` is the form used for the commutation factors.

`QF` is the coefficient field. If it is omitted, `quantum_field()` is used.
"""
function neg_quantum_group(
  R::RootSystem;
  bilinear_form::ZZMatrix=bilinear_form(R),
  w0::Union{Vector{<:Integer},Nothing}=nothing,
)
  QF, _ = quantum_field()
  return neg_quantum_group(QF, R; bilinear_form=bilinear_form, w0=w0)
end

function neg_quantum_group(
  QF::QuantumField,
  R::RootSystem;
  bilinear_form::ZZMatrix=bilinear_form(R),
  w0::Union{Vector{<:Integer},Nothing}=nothing,
)
  if !is_finite(weyl_group(R))
    error("Quantum groups are currently only supported for finite root systems.")
  end
  if isnothing(w0)
    w0 = word(longest_element(weyl_group(R)))
  end
  q = gen(QF)
  w0_int = Vector{Int}(undef, length(w0))
  vars = Vector{Symbol}(undef, length(w0))
  for i in eachindex(w0)
    w0_int[i] = Int(w0[i])
    vars[i] = Symbol("F$i")
  end

  # PBW relations among the root vectors, in the convex order of w0.
  rels = _negative_pbw_relations(q, R, bilinear_form, w0_int)

  npos = number_of_positive_roots(R)

  cvx = zeros(Int, npos)
  for i in 1:npos
    beta = w0_int[i]
    for j in (i - 1):-1:1
      beta = Int(weyl_group(R).refl[w0_int[j], beta])
    end
    cvx[beta] = i
  end

  # `qi[k] = q^((beta, beta) / 2)` for the positive root `beta` whose PBW
  # index is `k`. The form is the one passed to this constructor.
  qi = Vector{QuantumFieldElem}(undef, npos)
  for beta in 1:npos
    qi[cvx[beta]] = q^_root_square(bilinear_form, positive_root(R, beta))
  end

  n = length(w0_int)
  rel_list = Vector{PBWPoly{QuantumFieldElem}}(undef, div(n * (n - 1), 2))
  k = 1
  for i in 1:n
    for j in (i + 1):n
      rel_list[k] = rels[i, j]
      k += 1
    end
  end
  alg = _pbw_algebra(QF, vars, rel_list)
  return NegQuantumGroup(
    alg,
    R,
    bilinear_form,
    w0_int,
    cvx,
    qi,
    Dict{Vector{Int},PBWAlgebraElem{QuantumFieldElem}}(),
    _bar_automorphism(alg, R, cvx),
  )
end

function _root_square(B::ZZMatrix, r)
  c = oscar_coefficients(r)
  n = length(c)
  s = zero(ZZ)
  for i in 1:n
    ci = ZZ(c[i])
    if iszero(ci)
      continue
    end
    for j in 1:n
      cj = ZZ(c[j])
      if iszero(cj)
        continue
      end
      s += ci * B[i, j] * cj
    end
  end
  return div(Int(s), 2)
end

@doc raw"""
    neg_quantum_group(fam::Symbol, rk::Int; w0::Union{Vector{<:Integer},Nothing}=nothing) -> NegQuantumGroup

Return the negative part of a quantum group for a finite root system of family `fam` and rank `rk`.
Optionally, a reduced decomposition `w0` chooses the convex order of the positive
roots, and therefore the PBW basis.
"""
function neg_quantum_group(fam::Symbol, rk::Int; w0::Union{Vector{<:Integer},Nothing}=nothing)
  QF, _ = quantum_field()
  return neg_quantum_group(QF, fam, rk; w0=w0)
end

@doc raw"""
    neg_quantum_group(QF::QuantumField, fam::Symbol, rk::Int; w0::Union{Vector{<:Integer},Nothing}=nothing) -> NegQuantumGroup
"""
function neg_quantum_group(
  QF::QuantumField, fam::Symbol, rk::Int; w0::Union{Vector{<:Integer},Nothing}=nothing
)
  return neg_quantum_group(QF, root_system(fam, rk); w0=w0)
end

###############################################################################
#
#   Accessors
#
###############################################################################

coefficient_ring(U::NegQuantumGroup) = coefficient_ring(U.algebra)

@doc raw"""
    root_system(U::NegQuantumGroup) -> RootSystem

Return the root system of the quantum group `U`.
"""
root_system(U::NegQuantumGroup) = U.root_system

parent(x::NegQuantumGroupElem) = x.parent

###############################################################################
#
#   Type system
#
###############################################################################

elem_type(::Type{NegQuantumGroup}) = NegQuantumGroupElem

parent_type(::Type{NegQuantumGroupElem}) = NegQuantumGroup

is_domain_type(::Type{NegQuantumGroupElem}) = false

is_exact_type(::Type{NegQuantumGroupElem}) = is_exact_type(QuantumFieldElem)

###############################################################################
#
#   Basic manipulation
#
###############################################################################

function (U::NegQuantumGroup)()
  return zero(U)
end

function (U::NegQuantumGroup)(a::RingElement)
  return NegQuantumGroupElem(U, U.algebra(a))
end

function (U::NegQuantumGroup)(x::NegQuantumGroupElem)
  @req U === parent(x) "parent mismatch"
  return x
end

number_of_generators(U::NegQuantumGroup) = number_of_generators(U.algebra)

function gen(U::NegQuantumGroup, i::Int)
  return NegQuantumGroupElem(U, gen(U.algebra, i))
end

gens(U::NegQuantumGroup) = [gen(U, i) for i in 1:ngens(U)]

is_gen(x::NegQuantumGroupElem) = is_gen(x.elem)

is_gen_with_index(x::NegQuantumGroupElem) = is_gen_with_index(x.elem)

@doc raw"""
    negative_chevalley_gens(U::NegQuantumGroup) -> Vector{NegQuantumGroupElem}

Return the generators of `U` corresponding to the simple negative root vectors.
"""
function negative_chevalley_gens(U::NegQuantumGroup)
  return [gen(U, U.cvx[i]) for i in 1:rank(root_system(U))]
end

function one(U::NegQuantumGroup)
  return NegQuantumGroupElem(U, one(U.algebra))
end

function zero(U::NegQuantumGroup)
  return NegQuantumGroupElem(U, zero(U.algebra))
end

function one!(x::NegQuantumGroupElem)
  one!(x.elem)
  return x
end

function zero!(x::NegQuantumGroupElem)
  zero!(x.elem)
  return x
end

function coeff(x::NegQuantumGroupElem, i::Int)
  exp = exponent_vector(x.elem, i)
  cf = deepcopy(coeff(x.elem, i))
  qi = parent(x).qi
  for j in 1:length(exp)
    cf = mul!(cf, q_factorial(exp[j], qi[j]))
  end
  return cf
end

length(x::NegQuantumGroupElem) = length(x.elem)

exponent_vector(x::NegQuantumGroupElem, i::Int) = exponent_vector(x.elem, i)

function set_exponent_vector!(x::NegQuantumGroupElem, i::Int, exp::Vector{Int})
  set_exponent_vector!(x.elem, i, exp)
  return x
end

###############################################################################
#
#   Copying / hashing
#
###############################################################################

function deepcopy_internal(x::NegQuantumGroupElem, dict::IdDict)
  return get!(dict, x) do
    NegQuantumGroupElem(x.parent, deepcopy_internal(x.elem, dict))
  end
end

copy(x::NegQuantumGroupElem) = deepcopy(x)

function hash(x::NegQuantumGroupElem, h::UInt)
  b = 0xe2cb30215ca391a1 % UInt
  h = hash(objectid(parent(x)), h)
  h = hash(x.elem, h)
  return xor(h, b)
end

###############################################################################
#
#   Printing
#
###############################################################################

function show(io::IO, U::NegQuantumGroup)
  print(io, "Negative quantum group over ", root_system(U))
end

function show(io::IO, ::MIME"text/plain", U::NegQuantumGroup)
  show(io, U)
end

function expressify(x::NegQuantumGroupElem; context=nothing)
  expr = Expr(:call, :+)
  U = parent(x)
  exp = Vector{Int}(undef, ngens(U))
  for i in 1:length(x)
    exponent_vector!(exp, x.elem, i)
    expr2 = Expr(:call, :*, expressify(coeff(x, i); context=context))
    for j in 1:length(exp)
      if exp[j] != 0
        suffix = ""
        if exp[j] > 1
          suffix = "^($(exp[j]))"
        end
        push!(expr2.args, string("F[$j]", suffix))
      end
    end
    push!(expr.args, expr2)
  end
  return expr
end

@enable_all_show_via_expressify NegQuantumGroupElem

###############################################################################
#
#   Arithmetic
#
###############################################################################

function add!(z::NegQuantumGroupElem, x::NegQuantumGroupElem, y::NegQuantumGroupElem)
  z.elem = add!(z.elem, x.elem, y.elem)
  return z
end

function div!(z::NegQuantumGroupElem, x::NegQuantumGroupElem, a::QuantumFieldElem)
  z.elem = div!(z.elem, x.elem, a)
  return z
end

function mul!(z::NegQuantumGroupElem, x::NegQuantumGroupElem, a::QuantumFieldElem)
  z.elem = mul!(z.elem, x.elem, a)
  return z
end

function mul!(z::NegQuantumGroupElem, x::NegQuantumGroupElem, y::NegQuantumGroupElem)
  z.elem = mul!(z.elem, x.elem, y.elem)
  return z
end

function neg!(z::NegQuantumGroupElem, x::NegQuantumGroupElem)
  z.elem = neg!(z.elem, x.elem)
  return z
end

function sub!(z::NegQuantumGroupElem, x::NegQuantumGroupElem, y::NegQuantumGroupElem)
  z.elem = sub!(z.elem, x.elem, y.elem)
  return z
end

function +(x::NegQuantumGroupElem, y::NegQuantumGroupElem)
  check_parent(x, y)
  return add!(zero(x), x, y)
end

function -(x::NegQuantumGroupElem, y::NegQuantumGroupElem)
  check_parent(x, y)
  return sub!(zero(x), x, y)
end

function -(x::NegQuantumGroupElem)
  return neg!(zero(x), x)
end

function ^(x::NegQuantumGroupElem, n::Int)
  return NegQuantumGroupElem(parent(x), x.elem^n)
end

function *(x::NegQuantumGroupElem, a::QuantumFieldElem)
  return mul!(zero(x), x, a)
end

function *(a::QuantumFieldElem, x::NegQuantumGroupElem)
  return mul!(zero(x), x, a)
end

function *(x::NegQuantumGroupElem, y::NegQuantumGroupElem)
  check_parent(x, y)
  return mul!(zero(x), x, y)
end

function /(x::NegQuantumGroupElem, a::QuantumFieldElem)
  return divexact_right(x, a)
end

function divexact_right(x::NegQuantumGroupElem, a::QuantumFieldElem; check::Bool=true)
  return div!(zero(x), x, a)
end

function divexact_right(x::NegQuantumGroupElem, y::NegQuantumGroupElem; check::Bool=true)
  check_parent(x, y)
  return NegQuantumGroupElem(parent(x), divexact_right(x.elem, y.elem; check=check))
end

function divexact_left(x::NegQuantumGroupElem, y::NegQuantumGroupElem; check::Bool=true)
  check_parent(x, y)
  return NegQuantumGroupElem(parent(x), divexact_left(x.elem, y.elem; check=check))
end

###############################################################################
#
#   Comparison
#
###############################################################################

function ==(x::NegQuantumGroupElem, y::NegQuantumGroupElem)
  check_parent(x, y)
  return x.elem == y.elem
end

isone(x::NegQuantumGroupElem) = isone(x.elem)

is_unit(x::NegQuantumGroupElem) = is_unit(x.elem)

iszero(x::NegQuantumGroupElem) = iszero(x.elem)

###############################################################################
#
#   Monomials
#
###############################################################################

@doc raw"""
    monomial(U::NegQuantumGroup, i::Vector{Int}, n::Vector{Int}) -> NegQuantumGroupElem

Return the product of divided powers ``F_{i_k}^{(n_k)}`` of the negative
Chevalley generators, in the order given by `i`.
"""
function monomial(U::NegQuantumGroup, i::Vector{Int}, n::Vector{Int})
  f = one(U)
  for (idx, pow) in Iterators.zip(i, n)
    f = mul!(f, gen(U, U.cvx[idx])^pow)
    f = div!(f, q_factorial(pow, U.qi[U.cvx[idx]]))
  end
  return f
end

@doc raw"""
    pbw_monomial(U::NegQuantumGroup, n::Vector{Int}) -> NegQuantumGroupElem

Return the PBW monomial with exponent vector `n`, normalised as a divided power.
"""
function pbw_monomial(U::NegQuantumGroup, n::Vector{Int})
  @req ngens(U) == length(n) "length must match number of generators"
  f = one(U)
  set_exponent_vector!(f.elem, 1, n)
  for i in 1:length(n)
    f = div!(f, q_factorial(n[i], U.qi[i]))
  end
  return f
end

###############################################################################
#
#   Conformance
#
###############################################################################

function AbstractAlgebra.ConformanceTests.generate_element(U::NegQuantumGroup)
  return NegQuantumGroupElem(U, AbstractAlgebra.ConformanceTests.generate_element(U.algebra))
end
