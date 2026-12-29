mutable struct NegQuantumGroup <: NCRing
  algebra::PBWAlgebra{QuantumFieldElem}

  root_system::RootSystem
  bilinear_form::ZZMatrix
  w0::Vector{Int}

  # positive-root index -> PBW generator index, for the convex order of w0
  cvx::Vector{Int}
  qi::Vector{QuantumFieldElem}

  # Cached elements store divided-power Laurent coefficients.
  canonical_basis::Dict{Vector{Int},PBWAlgebraElem{QuantumFieldElem}}

  bar_automorphism::PBWAlgebraHom{QuantumFieldElem,QuantumFieldElem,_BarAutomorphism}
end

mutable struct NegQuantumGroupElem <: NCRingElem
  parent::NegQuantumGroup
  elem::PBWAlgebraElem{QuantumFieldElem}
end

# The whole quantum group. `algebra` is a PBW algebra in the generators
# `F_1, ..., F_N, K_1, L_1, ..., K_r, L_r, E_1, ..., E_N`, in which `K_i` and
# `L_i` are independent commuting variables. The quantum group is its quotient
# by the central elements `K_i*L_i - 1`, so `L_i` is the inverse of `K_i`.
mutable struct QuantumGroup <: NCRing
  algebra::PBWAlgebra{QuantumFieldElem}
  negative::NegQuantumGroup
  bar_automorphism::PBWAlgebraHom{QuantumFieldElem,QuantumFieldElem,_BarAutomorphism}
end

# No monomial of `elem` contains both `K_i` and `L_i`, which makes the
# representation unique.
mutable struct QuantumGroupElem <: NCRingElem
  parent::QuantumGroup
  elem::PBWAlgebraElem{QuantumFieldElem}
end

struct QuantumGroupHom{T<:Union{NegQuantumGroup,QuantumGroup}}
  domain::T
  codomain::T
  hom::PBWAlgebraHom{QuantumFieldElem,QuantumFieldElem}
end

###############################################################################
#
#   Kashiwara crystals
#
###############################################################################

abstract type AbstractCrystal <: AbstractAlgebra.Set end

abstract type AbstractCrystalElem <: AbstractAlgebra.SetElem end

abstract type AbstractPathModel <: AbstractCrystal end

abstract type AbstractPathModelElem <: AbstractCrystalElem end

struct LSPathModel <: AbstractPathModel
  wt::WeightLatticeElem
  ext::Dict{Vector{UInt8},ZZMatrix} # Weyl group elements to extremal weights
  chain_data::Base.RefValue{Any} # cached LS chain data, filled on first iteration

  function LSPathModel(wt::WeightLatticeElem)
    @req is_dominant(wt) "weight must be dominant"
    return new(wt, Dict(UInt8[] => oscar_coefficients(wt)), Ref{Any}(nothing))
  end
end

struct LSPathSegment
  t::QQFieldElem
  w::WeylGroupElem
end

struct LSPathModelElem <: AbstractPathModelElem
  parent::LSPathModel
  s::Vector{LSPathSegment}
end
