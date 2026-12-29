module PBWAlgebras

import AbstractAlgebra
import Nemo: set!

# Do not `using ..Oscar`: that would bind `pbw_algebra` to the Singular
# constructor in `src/Rings/PBWAlgebra.jl`. Import only the Oscar names this
# submodule calls, and keep this module's `pbw_algebra` distinct.
import ..Oscar:
  groebner_basis,
  is_unicode_allowed,
  tensor_product

using AbstractAlgebra:
  @attributes,
  @enable_all_show_via_expressify,
  @req,
  @show_name,
  @show_special,
  Dedent,
  Indent,
  ItemQuantity,
  Lowercase,
  LowercaseOff,
  FieldElem,
  MPolyRing,
  MPolyRingElem,
  NCRing,
  NCRingElem,
  Ring,
  RingElement,
  check_parent,
  is_terse,
  pretty,
  terse

import AbstractAlgebra:
  add!,
  addmul!,
  base_ring,
  base_ring_type,
  canonical_unit,
  characteristic,
  coeff,
  coefficient_ring,
  coefficient_ring_type,
  coefficients,
  constant_coefficient,
  degree,
  degrees,
  div!,
  divexact,
  divexact_left,
  divexact_right,
  elem_type,
  exponent_vector,
  exponent_vector!,
  exponent_vectors,
  expressify,
  gen,
  gens,
  internal_ordering,
  is_constant,
  is_domain_type,
  is_exact_type,
  is_gen,
  is_monomial,
  is_term,
  is_unit,
  leading_coefficient,
  leading_exponent_vector,
  leading_monomial,
  leading_term,
  monomial,
  monomials,
  mul!,
  neg!,
  ngens,
  number_of_generators,
  number_of_variables,
  one!,
  parent_type,
  promote_rule,
  sub!,
  submul!,
  symbols,
  tail,
  term,
  terms,
  total_degree,
  trailing_coefficient,
  zero!

import Base:
  +,
  -,
  *,
  //,
  ^,
  ==,
  copy,
  deepcopy_internal,
  hash,
  inv,
  isone,
  iszero,
  length,
  one,
  parent,
  show,
  zero

include("PBWAlgebra.jl")
include("PBWAlgebraHom.jl")
include("PBWAlgebraIdeal.jl")
include("PBWAlgebraTensorProduct.jl")

include("exports.jl")

end

using .PBWAlgebras

include("exports.jl")
