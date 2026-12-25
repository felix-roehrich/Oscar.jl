mutable struct QuantumGroup <: NCRing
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

mutable struct QuantumGroupElem <: NCRingElem
  parent::QuantumGroup
  elem::PBWAlgebraElem{QuantumFieldElem}
end

struct QuantumGroupHom
  domain::QuantumGroup
  codomain::QuantumGroup
  hom::PBWAlgebraHom{QuantumFieldElem,QuantumFieldElem}
end
