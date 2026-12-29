module QuantumGroups

import AbstractAlgebra
import Nemo: ZZPolyRingElem, set!

# Do not `using ..Oscar`: that would bind `pbw_algebra` to the Singular
# constructor in `src/Rings/PBWAlgebra.jl`. Import only the Oscar names this
# submodule calls.
import ..Oscar:
  IntegerUnion,
  QQ,
  QQFieldElem,
  RationalUnion,
  RootSpaceElem,
  RootSystem,
  WeightLatticeElem,
  WeylGroup,
  WeylGroupElem,
  ZZ,
  ZZMatrix,
  basis,
  bilinear_form,
  cartan_matrix,
  change_base_ring,
  coefficients as oscar_coefficients,
  dim,
  groebner_basis,
  height,
  is_dominant,
  is_finite,
  is_integral,
  longest_element,
  number_of_positive_roots,
  number_of_simple_roots,
  positive_coroot,
  positive_root,
  positive_roots,
  q_binomial,
  q_factorial,
  q_integer,
  rank,
  reflect!,
  reflection,
  root_system,
  tensor_product,
  weyl_group,
  word,
  zero_matrix

import ..Oscar.LieAlgebras: braid_moves, dim_of_simple_module, exchange_left!

import ..Oscar.PBWAlgebras:
  PBWAlgebra,
  PBWAlgebraElem,
  PBWAlgebraHom,
  PBWAlgebraIdeal,
  PBWAlgebraModule,
  PBWAlgebraModuleElem,
  PBWAlgebraTensorProduct,
  PBWAlgebraTensorProductElem,
  PBWPoly,
  PBWTerm,
  _embed_exponents,
  _embed_poly,
  _exponent_divides,
  _monic!,
  _monomial_cmp,
  _multiplication_table,
  _pbw_algebra,
  _relation_index,
  _s_polynomial,
  add_monomial!,
  codomain,
  domain,
  generator,
  image,
  image!,
  is_gen_with_index,
  monomial_set!,
  pbw_algebra,
  pbw_algebra_module,
  rem,
  rem!,
  representative,
  set_exponent_vector!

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
  Field,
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
  fraction_field,
  gen,
  gens,
  internal_ordering,
  inv!,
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
  ncols,
  nrows,
  number_of_generators,
  number_of_variables,
  one!,
  parent_type,
  polynomial_ring,
  promote_rule,
  reverse!,
  shift_right!,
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

include("QuantumField.jl")
include("Types.jl")
include("Crystal.jl")
include("LusztigDatum.jl")
include("PathModel.jl")
include("QuantumGroupHom.jl")
include("MultiplicationTable.jl")
include("NegQuantumGroup.jl")
include("QuantumGroup.jl")
include("CanonicalBasis.jl")
include("QuantumGroupModule.jl")
include("QuantumGroupModuleHom.jl")
include("QuantumGroupTensorProduct.jl")

include("exports.jl")

end

using .QuantumGroups

include("exports.jl")
