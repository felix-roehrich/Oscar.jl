###############################################################################
#
#   Quantum field  QQ(q)
#
#   Elements are rational functions, stored as fractions of integer polynomials.
#   The bar automorphism sends q to q^-1.
#
###############################################################################

struct QuantumField <: Field
  d::AbstractAlgebra.Generic.FracField{ZZPolyRingElem}
  q_factorial::Dict
end

mutable struct QuantumFieldElem <: FieldElem
  parent::QuantumField
  d::AbstractAlgebra.Generic.FracFieldElem{ZZPolyRingElem}
end

struct _BarAutomorphism end

@doc raw"""
    q_integer(n::Int, q::QuantumFieldElem) -> QuantumFieldElem

Return the q-integer ``[n]_q = (q^n - q^{-n}) / (q - q^{-1})``.

# Examples
```jldoctest
julia> QF, q = Oscar.QuantumGroups.quantum_field();

julia> q_integer(3, q)
(q^4 + q^2 + 1)//q^2

julia> q_integer(3, q^2)
(q^8 + q^4 + 1)//q^4
```
"""
function q_integer(n::Int, q::QuantumFieldElem)
  return div(q^n - q^-n, q - q^-1)
end

@doc raw"""
    q_factorial(n::Int, q::QuantumFieldElem) -> QuantumFieldElem

Return the q-factorial ``[n]_q!``.

# Examples
```jldoctest
julia> QF, q = Oscar.QuantumGroups.quantum_field();

julia> q_factorial(3, q)
(q^6 + 2*q^4 + 2*q^2 + 1)//q^3

julia> q_factorial(3, q^2)
(q^12 + 2*q^8 + 2*q^4 + 1)//q^6
```
"""
function q_factorial(n::Int, q::QuantumFieldElem)
  cache = parent(q).q_factorial::Dict{Tuple{Int,QuantumFieldElem},QuantumFieldElem}
  return get!(cache, (n, q)) do
    prod(div!(q^k - q^-k, q - q^-1) for k in 2:n; init=one(q))
  end
end

@doc raw"""
    q_binomial(n::Int, k::Int, q::QuantumFieldElem) -> QuantumFieldElem

Return the q-binomial coefficient.

# Examples
```jldoctest
julia> QF, q = Oscar.QuantumGroups.quantum_field();

julia> q_binomial(4, 2, q)
(q^8 + q^6 + 2*q^4 + q^2 + 1)//q^4

julia> q_binomial(4, 2, q^2)
(q^16 + q^12 + 2*q^8 + q^4 + 1)//q^8
```
"""
function q_binomial(n::Int, k::Int, q::QuantumFieldElem)
  z = one(q)
  for i in 0:(k - 1)
    z = mul!(z, q^(n - i) - q^(i - n))
  end
  for i in 1:k
    z = div!(z, q^i - q^-i)
  end
  return z
end

function image!(z::QuantumFieldElem, ::Type{_BarAutomorphism}, x::QuantumFieldElem)
  s = degree(x.d.num) - degree(x.d.den)
  if s < 0
    z.d.num = reverse!(z.d.num, x.d.num, length(x.d.num) - s)
    z.d.den = reverse!(z.d.den, x.d.den, length(x.d.den))
  else
    z.d.num = reverse!(z.d.num, x.d.num, length(x.d.num))
    z.d.den = reverse!(z.d.den, x.d.den, length(x.d.den) + s)
  end
  return z
end

function image!(z::QuantumFieldElem, ::_BarAutomorphism, x::QuantumFieldElem)
  return image!(z, _BarAutomorphism, x)
end

###############################################################################
#
#   Constructors
#
###############################################################################

@doc raw"""
    quantum_field(s::Symbol = :q) -> QuantumField, QuantumFieldElem

Return the field of rational functions in one variable over ``\mathbb{Q}``,
together with its generator.
"""
function quantum_field(s::Symbol=:q)
  A, _ = polynomial_ring(ZZ, s; cached=false)
  QQq = fraction_field(A; cached=false)
  QF = QuantumField(QQq, Dict{Tuple{Int,QuantumFieldElem},QuantumFieldElem}())
  return QF, gen(QF)
end

function (QF::QuantumField)()
  return zero(QF)
end

function (QF::QuantumField)(a::RingElement)
  return QuantumFieldElem(QF, QF.d(a))
end

function (QF::QuantumField)(x::QuantumFieldElem)
  @req QF === parent(x) "parent mismatch"
  return x
end

###############################################################################
#
#   Accessors
#
###############################################################################

parent(x::QuantumFieldElem) = x.parent

###############################################################################
#
#   Copying / hashing
#
###############################################################################

function hash(x::QuantumFieldElem, h::UInt)
  b = 0xf37b7f4ddd4dbe54 % UInt
  # The factorial cache on the parent grows; hash the parent by identity.
  h = hash(objectid(parent(x)), h)
  h = hash(x.d, h)
  return xor(h, b)
end

function deepcopy_internal(x::QuantumFieldElem, dict::IdDict)
  return get!(dict, x) do
    QuantumFieldElem(x.parent, deepcopy_internal(x.d, dict))
  end
end

###############################################################################
#
#   Basic manipulation
#
###############################################################################

function gen(QF::QuantumField)
  return QuantumFieldElem(QF, QF.d(gen(base_ring(QF.d))))
end

function one(QF::QuantumField)
  return QuantumFieldElem(QF, one(QF.d))
end

function one!(x::QuantumFieldElem)
  x.d = one!(x.d)
  return x
end

function zero(QF::QuantumField)
  return QuantumFieldElem(QF, zero(QF.d))
end

function zero!(x::QuantumFieldElem)
  x.d = zero!(x.d)
  return x
end

function inv(x::QuantumFieldElem)
  return QuantumFieldElem(parent(x), inv(x.d))
end

function inv!(z::QuantumFieldElem, x::QuantumFieldElem)
  z.d = inv!(z.d, x.d)
  return z
end

function neg!(z::QuantumFieldElem, x::QuantumFieldElem)
  z.d = neg!(z.d, x.d)
  return z
end

function set!(x::QuantumFieldElem, y::QuantumFieldElem)
  x.d.num = set!(x.d.num, y.d.num)
  x.d.den = set!(x.d.den, y.d.den)
  return x
end

characteristic(QF::QuantumField) = characteristic(QF.d)

is_unit(x::QuantumFieldElem) = is_unit(x.d)

###############################################################################
#
#   Arithmetic
#
###############################################################################

function +(x::QuantumFieldElem, y::QuantumFieldElem)
  check_parent(x, y)
  return add!(zero(x), x, y)
end

function //(x::QuantumFieldElem, y::QuantumFieldElem)
  return divexact(x, y)
end

function *(x::QuantumFieldElem, y::QuantumFieldElem)
  check_parent(x, y)
  return mul!(zero(x), x, y)
end

function -(x::QuantumFieldElem, y::QuantumFieldElem)
  check_parent(x, y)
  return sub!(zero(x), x, y)
end

function -(x::QuantumFieldElem)
  return neg!(zero(x), x)
end

function ^(x::QuantumFieldElem, n::Int)
  return QuantumFieldElem(parent(x), x.d^n)
end

function /(x::QuantumFieldElem, y::QuantumFieldElem)
  return divexact(x, y)
end

function divexact(x::QuantumFieldElem, y::QuantumFieldElem; check::Bool=true)
  check_parent(x, y)
  return div!(zero(x), x, y)
end

###############################################################################
#
#   Comparison
#
###############################################################################

function ==(x::QuantumFieldElem, y::QuantumFieldElem)
  return x.d == y.d
end

isone(x::QuantumFieldElem) = isone(x.d)

iszero(x::QuantumFieldElem) = iszero(x.d)

###############################################################################
#
#   Printing
#
###############################################################################

function show(io::IO, ::QuantumField)
  print(io, "Rational function field over QQ")
end

function expressify(x::QuantumFieldElem; context=nothing)
  return expressify(x.d; context=context)
end

@enable_all_show_via_expressify QuantumFieldElem

###############################################################################
#
#   Type system
#
###############################################################################

elem_type(::Type{QuantumField}) = QuantumFieldElem

parent_type(::Type{QuantumFieldElem}) = QuantumField

is_domain_type(::Type{QuantumFieldElem}) = true

is_exact_type(::Type{QuantumFieldElem}) = true

###############################################################################
#
#   Unsafe arithmetic
#
###############################################################################

function add!(z::QuantumFieldElem, x::QuantumFieldElem, y::QuantumFieldElem)
  z.d = add!(z.d, x.d, y.d)
  return z
end

function addmul!(z::QuantumFieldElem, x::QuantumFieldElem, y::QuantumFieldElem)
  # Default `addmul!` reduces the product and then reduces the sum. Multiply
  # without cancelling, then let the sum perform the single reduction.
  prod = parent(z.d)(x.d.num * y.d.num, x.d.den * y.d.den; reduce=false)
  z.d = add!(z.d, z.d, prod)
  return z
end

function div!(z::QuantumFieldElem, x::QuantumFieldElem, y::QuantumFieldElem)
  z.d = div!(z.d, x.d, y.d)
  return z
end

function mul!(z::QuantumFieldElem, x::QuantumFieldElem, y::QuantumFieldElem)
  z.d = mul!(z.d, x.d, y.d)
  return z
end

function sub!(z::QuantumFieldElem, x::QuantumFieldElem, y::QuantumFieldElem)
  z.d = sub!(z.d, x.d, y.d)
  return z
end

function submul!(z::QuantumFieldElem, x::QuantumFieldElem, y::QuantumFieldElem)
  prod = parent(z.d)(x.d.num * y.d.num, x.d.den * y.d.den; reduce=false)
  z.d = sub!(z.d, z.d, prod)
  return z
end

###############################################################################
#
#   Conformance
#
###############################################################################

function AbstractAlgebra.ConformanceTests.generate_element(QF::QuantumField)
  return QuantumFieldElem(QF, AbstractAlgebra.ConformanceTests.generate_element(QF.d))
end
