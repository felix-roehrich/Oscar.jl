###############################################################################
#
#   Highest-weight modules
#
#   The module is the quotient of the negative part by the left ideal
#   annihilating a highest-weight vector. Its Groebner basis is built one
#   degree at a time from the character: monomials outside the character
#   are basis elements, and within a weight space the surplus monomials
#   are reduced by linear algebra. A weight space is finished once it has
#   as many independent relations as surplus monomials, so later
#   S-polynomials of that weight are skipped. Nothing beyond the defining
#   relations is computed until a product, a basis, or the Groebner basis
#   is asked for. Pass `lazy = false` to compute the basis in the constructor.
#
###############################################################################

mutable struct _HighestWeightData
  roots::Vector{WeightLatticeElem}
  root_coeffs::Vector{Vector{Int}}
  heights::Vector{Int}

  weights::Vector{WeightLatticeElem}
  mult::Vector{Int}
  rep_index::Dict{WeightLatticeElem,Int}
  paths::Vector{Vector{Vector{Int}}}

  ext::Vector{WeightLatticeElem}
  ext_level::Vector{Int}
  ext_cfs::Vector{Vector{Int}}

  # Leading exponents, parallel to the ideal's Groebner basis.
  lms::Vector{Vector{Int}}
  cursor::Int
  complete::Bool
end

mutable struct QuantumGroupModule <: AbstractAlgebra.Module{QuantumFieldElem}
  group::QuantumGroup
  weight::WeightLatticeElem
  pbw::PBWAlgebraModule{QuantumFieldElem}
  data::_HighestWeightData
  # Reduced canonical-basis vectors, keyed by Lusztig datum in the word of `group`.
  canonical_basis::Dict{Vector{Int},PBWAlgebraElem{QuantumFieldElem}}
end

struct QuantumGroupModuleElem <: AbstractAlgebra.ModuleElem{QuantumFieldElem}
  parent::QuantumGroupModule
  elem::PBWAlgebraModuleElem{QuantumFieldElem}
end

function _simple_exponents(w::WeightLatticeElem)
  c = oscar_coefficients(RootSpaceElem(w))
  return Int[Int(c[i]) for i in 1:length(c)]
end

function _fundamental_key(w::WeightLatticeElem)
  c = oscar_coefficients(w)
  return ntuple(i -> Int(c[i]), length(c))
end

# The full weight-space character. `LieAlgebras` is loaded after this
# submodule, so the function is looked up when a module is built.
function _weight_character(R::RootSystem, hw::WeightLatticeElem)
  return parentmodule(QuantumGroups).LieAlgebras.character(
    R, hw
  )::Dict{WeightLatticeElem,Int}
end

function _exponent_coefficients(data::_HighestWeightData, exp::Vector{Int})
  rank = length(data.root_coeffs[1])
  cfs = zeros(Int, rank)
  for i in eachindex(exp)
    e = exp[i]
    if iszero(e)
      continue
    end
    rc = data.root_coeffs[i]
    for j in 1:rank
      cfs[j] += e * rc[j]
    end
  end
  return cfs
end

function _highest_weight_data(U::QuantumGroup, hw::WeightLatticeElem)
  R = root_system(U)
  n = number_of_positive_roots(R)
  roots = Vector{WeightLatticeElem}(undef, n)
  root_coeffs = Vector{Vector{Int}}(undef, n)
  heights = Vector{Int}(undef, n)
  for beta in 1:n
    k = U.cvx[beta]
    rt = WeightLatticeElem(positive_root(R, beta))
    roots[k] = rt
    root_coeffs[k] = _simple_exponents(rt)
    heights[k] = sum(root_coeffs[k])
  end

  char = _weight_character(R, hw)
  @req haskey(char, hw) "highest weight is missing from the character"

  weights = collect(keys(char))
  sort!(weights; by=w -> (sum(_simple_exponents(hw - w)), _fundamental_key(w)))
  mult = Int[char[w] for w in weights]
  rep_index = Dict{WeightLatticeElem,Int}(w => i for (i, w) in enumerate(weights))
  level_of = Dict{WeightLatticeElem,Int}(
    w => sum(_simple_exponents(hw - w)) for w in weights
  )

  ext = WeightLatticeElem[]
  ext_level = Int[]
  seen = Set{WeightLatticeElem}()
  for w in weights
    push!(ext, w)
    push!(ext_level, level_of[w])
    push!(seen, w)
  end
  for w in weights
    lw = level_of[w]
    for i in 1:n
      w1 = w - roots[i]
      if w1 in seen
        continue
      end
      push!(seen, w1)
      push!(ext, w1)
      push!(ext_level, lw + heights[i])
    end
  end
  order = sortperm(ext_level)
  ext = ext[order]
  ext_level = ext_level[order]
  ext_cfs = [_simple_exponents(hw - w) for w in ext]

  paths = [Vector{Int}[] for _ in weights]
  paths[rep_index[hw]] = [zeros(Int, n)]
  cursor = findfirst(>(0), ext_level)
  if cursor === nothing
    cursor = length(ext) + 1
  end

  return _HighestWeightData(
    roots,
    root_coeffs,
    heights,
    weights,
    mult,
    rep_index,
    paths,
    ext,
    ext_level,
    ext_cfs,
    Vector{Int}[],
    cursor,
    cursor > length(ext),
  )
end

function _rref!(rows::Vector{Vector{QuantumFieldElem}})
  if isempty(rows)
    return rows
  end
  cols = length(rows[1])
  lead = 1
  for col in 1:cols
    if lead > length(rows)
      break
    end
    piv = 0
    for i in lead:length(rows)
      if !iszero(rows[i][col])
        piv = i
        break
      end
    end
    if piv == 0
      continue
    end
    if piv != lead
      rows[lead], rows[piv] = rows[piv], rows[lead]
    end
    pivc = rows[lead][col]
    if !isone(pivc)
      invp = inv(pivc)
      for j in col:cols
        rows[lead][j] = rows[lead][j] * invp
      end
    end
    for i in eachindex(rows)
      if i == lead
        continue
      end
      f = rows[i][col]
      if iszero(f)
        continue
      end
      for j in col:cols
        rows[i][j] = rows[i][j] - f * rows[lead][j]
      end
    end
    lead += 1
  end
  filter!(row -> any(!iszero, row), rows)
  return rows
end

# Reduce `row` against an echelon basis of monic rows. Return whether the
# row is independent; if so, store the reduced monic row in `basis`.
function _independent_row!(
  basis::Vector{Vector{QuantumFieldElem}}, row::Vector{QuantumFieldElem}
)
  r = copy(row)
  cols = length(r)
  for b in basis
    piv = 0
    for col in 1:cols
      if !iszero(b[col])
        piv = col
        break
      end
    end
    if piv == 0
      continue
    end
    f = r[piv]
    if iszero(f)
      continue
    end
    for col in piv:cols
      r[col] = r[col] - f * b[col]
    end
  end
  piv = 0
  for col in 1:cols
    if !iszero(r[col])
      piv = col
      break
    end
  end
  if piv == 0
    return false
  end
  invp = inv(r[piv])
  if !isone(invp)
    for col in piv:cols
      r[col] = r[col] * invp
    end
  end
  push!(basis, r)
  return true
end

function _install_monomial!(M::QuantumGroupModule, exp::Vector{Int})
  A = M.group.algebra
  g = A(one(coefficient_ring(A)), exp)
  push!(M.pbw.ideal.gb, g)
  push!(M.data.lms, copy(g.poly.head.exp))
  return g
end

function _install_row!(
  M::QuantumGroupModule, row::Vector{QuantumFieldElem}, mons::Vector{Vector{Int}}
)
  A = M.group.algebra
  g = zero(A)
  for j in eachindex(row)
    if iszero(row[j])
      continue
    end
    add_monomial!(g.poly, mons[j], row[j])
  end
  _monic!(g)
  push!(M.pbw.ideal.gb, g)
  push!(M.data.lms, copy(g.poly.head.exp))
  return g
end

function _process_next_level!(M::QuantumGroupModule)
  data = M.data
  start = data.cursor
  lev = data.ext_level[start]
  finish = start
  while finish <= length(data.ext) && data.ext_level[finish] == lev
    finish += 1
  end
  batch = finish - start
  A = M.group.algebra
  K = coefficient_ring(A)
  n = length(data.heights)

  candidates = Vector{Vector{Vector{Int}}}(undef, batch)
  isrep = Vector{Bool}(undef, batch)
  isdone = Vector{Bool}(undef, batch)
  multiplicity = Vector{Int}(undef, batch)
  rep_at = Vector{Int}(undef, batch)

  for j in 1:batch
    w = data.ext[start + j - 1]
    idx = get(data.rep_index, w, 0)
    isrep[j] = idx != 0
    rep_at[j] = idx
    multiplicity[j] = 0
    if idx != 0
      multiplicity[j] = data.mult[idx]
    end
    seen = Set{Tuple{Vararg{Int}}}()
    mons = Vector{Vector{Int}}()
    for i in 1:n
      w1 = w + data.roots[i]
      src = get(data.rep_index, w1, 0)
      if src == 0
        continue
      end
      for m in data.paths[src]
        exp = copy(m)
        exp[i] += 1
        key = Tuple(exp)
        if key in seen
          continue
        end
        push!(seen, key)
        reducible = false
        for lm in data.lms
          if _exponent_divides(exp, lm)
            reducible = true
            break
          end
        end
        if reducible
          continue
        end
        push!(mons, exp)
      end
    end
    sort!(mons; lt=(a, b) -> _monomial_cmp(a, b) > 0)
    candidates[j] = mons
    isdone[j] = !isrep[j] || length(mons) == multiplicity[j]
  end

  cf_index = Dict{Tuple{Vararg{Int}},Int}()
  columns = Vector{Dict{Tuple{Vararg{Int}},Int}}(undef, batch)
  for j in 1:batch
    columns[j] = Dict{Tuple{Vararg{Int}},Int}(
      Tuple(exp) => i for (i, exp) in enumerate(candidates[j])
    )
    if !isdone[j]
      cf_index[Tuple(data.ext_cfs[start + j - 1])] = j
    end
  end

  relations = [Vector{QuantumFieldElem}[] for _ in 1:batch]
  echelon = [Vector{QuantumFieldElem}[] for _ in 1:batch]
  n0 = length(data.lms)
  buf = zero(A)
  if !isempty(cf_index)
    pairs_done = false
    for a in 1:n0
      if pairs_done
        break
      end
      for b in (a + 1):n0
        lcm = [max(data.lms[a][i], data.lms[b][i]) for i in 1:n]
        j = get(cf_index, Tuple(_exponent_coefficients(data, lcm)), 0)
        if j == 0 || isdone[j]
          continue
        end
        s = _s_polynomial(M.pbw.ideal.gb[a], M.pbw.ideal.gb[b])
        rem!(buf, s, M.pbw.ideal.gb)
        if iszero(buf)
          continue
        end
        row = [zero(K) for _ in 1:length(candidates[j])]
        node = buf.poly.head
        while node !== nothing
          col = get(columns[j], Tuple(node.exp), 0)
          @req col != 0 "S-polynomial is not supported on the monomials of this weight"
          row[col] = node.coeff
          node = node.next
        end
        push!(relations[j], row)
        if !_independent_row!(echelon[j], row)
          continue
        end
        deficit = length(candidates[j]) - multiplicity[j]
        if length(echelon[j]) == deficit
          isdone[j] = true
          delete!(cf_index, Tuple(data.ext_cfs[start + j - 1]))
          if isempty(cf_index)
            pairs_done = true
            break
          end
        end
      end
    end
  end

  for j in 1:batch
    if !isrep[j]
      for exp in candidates[j]
        _install_monomial!(M, exp)
      end
      continue
    end
    rows = _rref!(relations[j])
    deficit = length(candidates[j]) - multiplicity[j]
    @req length(rows) == deficit "expected $deficit relations at level $lev, got $(length(rows))"
    new_from = length(data.lms) + 1
    for row in rows
      _install_row!(M, row, candidates[j])
    end
    survivors = Vector{Int}[]
    for exp in candidates[j]
      reducible = false
      for t in new_from:length(data.lms)
        if _exponent_divides(exp, data.lms[t])
          reducible = true
          break
        end
      end
      if !reducible
        push!(survivors, exp)
      end
    end
    @req length(survivors) == multiplicity[j] "normal monomials do not span the weight space"
    data.paths[rep_at[j]] = survivors
  end

  data.cursor = finish
  return M
end

function _ensure_level!(M::QuantumGroupModule, level::Int)
  data = M.data
  if data.complete
    return M
  end
  while data.cursor <= length(data.ext) && data.ext_level[data.cursor] <= level
    _process_next_level!(M)
  end
  if data.cursor > length(data.ext)
    data.complete = true
  end
  return M
end

function _ensure_element!(M::QuantumGroupModule, x::PBWAlgebraElem)
  level = 0
  node = x.poly.head
  heights = M.data.heights
  while node !== nothing
    deg = 0
    for i in eachindex(heights)
      deg += node.exp[i] * heights[i]
    end
    level = max(level, deg)
    node = node.next
  end
  return _ensure_level!(M, level)
end

function _complete_groebner!(M::QuantumGroupModule)
  if isempty(M.data.ext_level)
    return M
  end
  return _ensure_level!(M, M.data.ext_level[end])
end

function _defining_relations(U::QuantumGroup, hw::WeightLatticeElem)
  A = U.algebra
  c = oscar_coefficients(hw)
  rels = PBWAlgebraElem{QuantumFieldElem}[]
  for i in 1:rank(root_system(U))
    push!(rels, gen(A, U.cvx[i])^(Int(c[i]) + 1))
  end
  return rels
end

@doc raw"""
    quantum_group_module(U::QuantumGroup, hw::WeightLatticeElem; lazy::Bool=true) -> QuantumGroupModule
    quantum_group_module(U::QuantumGroup, hw::Vector{<:Integer}; lazy::Bool=true) -> QuantumGroupModule

Return the simple highest-weight module of `U` with highest weight `hw`.

The module is the quotient of the negative part by the left ideal generated
by the divided powers `F_i^{hw_i + 1}` of the simple negative root vectors.
That ideal's Groebner basis is computed from the weight-space character.
With `lazy = true`, which is the default, basis elements are computed
through the degree of the first product that needs them.
"""
function quantum_group_module(
  U::QuantumGroup, hw::WeightLatticeElem; lazy::Bool=true
)
  @req root_system(hw) === root_system(U) "weight is not in the root system of the quantum group"
  @req is_dominant(hw) "weight must be dominant"
  data = _highest_weight_data(U, hw)
  rels = _defining_relations(U, hw)
  ideal = PBWAlgebraIdeal{QuantumFieldElem}(
    U.algebra, rels, PBWAlgebraElem{QuantumFieldElem}[]
  )
  M = QuantumGroupModule(
    U,
    hw,
    PBWAlgebraModule(ideal),
    data,
    Dict{Vector{Int},PBWAlgebraElem{QuantumFieldElem}}(),
  )
  if !lazy
    _complete_groebner!(M)
  end
  return M
end

function quantum_group_module(
  U::QuantumGroup, hw::Vector{<:Integer}; lazy::Bool=true
)
  return quantum_group_module(U, WeightLatticeElem(root_system(U), hw); lazy)
end

quantum_group(M::QuantumGroupModule) = M.group

pbw_algebra_module(M::QuantumGroupModule) = M.pbw

highest_weight(M::QuantumGroupModule) = M.weight

function is_groebner_basis_known(M::QuantumGroupModule)
  return M.data.complete
end

function groebner_basis(M::QuantumGroupModule)
  _complete_groebner!(M)
  return groebner_basis(M.pbw)
end

function dim(M::QuantumGroupModule)
  return sum(M.data.mult)
end

function basis(M::QuantumGroupModule)
  _complete_groebner!(M)
  A = M.group.algebra
  K = coefficient_ring(A)
  vectors = QuantumGroupModuleElem[]
  for mons in M.data.paths
    for exp in mons
      push!(
        vectors,
        QuantumGroupModuleElem(
          M, PBWAlgebraModuleElem(M.pbw, A(one(K), exp))
        ),
      )
    end
  end
  return vectors
end

function highest_weight_vector(M::QuantumGroupModule)
  return QuantumGroupModuleElem(M, generator(M.pbw))
end

function _reduce_in_module!(
  M::QuantumGroupModule, x::PBWAlgebraElem{QuantumFieldElem}
)
  _ensure_element!(M, x)
  r = zero(M.group.algebra)
  rem!(r, x, M.pbw.ideal.gb)
  return r
end

function _module_coordinates(
  x::PBWAlgebraElem{QuantumFieldElem}, mons::Vector{Vector{Int}}
)
  K = coefficient_ring(parent(x))
  index = Dict{Tuple{Vararg{Int}},Int}(Tuple(m) => i for (i, m) in enumerate(mons))
  coords = QuantumFieldElem[zero(K) for _ in 1:length(mons)]
  node = x.poly.head
  while node !== nothing
    i = get(index, Tuple(node.exp), 0)
    @req i != 0 "reduced element is not supported on the normal monomials of its weight"
    coords[i] = node.coeff
    node = node.next
  end
  return coords
end

# Solve `columns * x = rhs` over the quantum field. The columns are the
# preceding reduced canonical vectors of one weight space.
#
# In the quantum group, the next correction is identified by the smallest
# remaining monomial, which is the Lusztig datum of that canonical element.
# Reduction in the module can remove that monomial, and distinct reduced
# canonical vectors of one weight space can end at the same monomial. The
# bar defect therefore has to be expanded in the reduced canonical vectors
# already known for the weight space. A weight space of a simple module has
# small dimension, so this solve is negligible beside the reduction of the
# barred monomial.
function _solve_module_span(
  columns::Vector{Vector{QuantumFieldElem}},
  rhs::Vector{QuantumFieldElem},
  K::QuantumField,
)
  n = length(columns)
  k = length(rhs)
  if n == 0
    if all(iszero, rhs)
      return QuantumFieldElem[]
    end
    error("bar defect is not in the span of the preceding canonical vectors")
  end

  rows = Vector{QuantumFieldElem}[]
  for i in 1:k
    row = QuantumFieldElem[columns[j][i] for j in 1:n]
    push!(row, rhs[i])
    push!(rows, row)
  end

  pivcol = zeros(Int, k)
  lead = 1
  for col in 1:n
    if lead > k
      break
    end
    piv = 0
    for i in lead:k
      if !iszero(rows[i][col])
        piv = i
        break
      end
    end
    if piv == 0
      continue
    end
    if piv != lead
      rows[lead], rows[piv] = rows[piv], rows[lead]
    end
    pivc = rows[lead][col]
    if !isone(pivc)
      invp = inv(pivc)
      for j in col:(n + 1)
        rows[lead][j] = rows[lead][j] * invp
      end
    end
    for i in 1:k
      if i == lead
        continue
      end
      f = rows[i][col]
      if iszero(f)
        continue
      end
      for j in col:(n + 1)
        rows[i][j] = rows[i][j] - f * rows[lead][j]
      end
    end
    pivcol[lead] = col
    lead += 1
  end

  x = QuantumFieldElem[zero(K) for _ in 1:n]
  for i in 1:k
    piv = pivcol[i]
    if piv == 0
      if !all(iszero, rows[i])
        error("bar defect is not in the span of the preceding canonical vectors")
      end
      continue
    end
    x[piv] = rows[i][n + 1]
  end
  return x
end

function _bar_automorphism_generator_powers(
  hom::PBWAlgebraHom{QuantumFieldElem,QuantumFieldElem},
  maxe::Vector{Int},
)
  A = hom.codomain
  n = ngens(hom.domain)
  powers = Vector{Vector{PBWAlgebraElem{QuantumFieldElem}}}(undef, n)
  for j in 1:n
    pj = Vector{PBWAlgebraElem{QuantumFieldElem}}(undef, maxe[j] + 1)
    pj[1] = one(A)
    if maxe[j] >= 1
      pj[2] = hom.img[j]
      for e in 2:maxe[j]
        pj[e + 1] = pj[e] * hom.img[j]
      end
    end
    powers[j] = pj
  end
  return powers
end

function _bar_exponent_bounds(x::PBWAlgebraElem{QuantumFieldElem})
  n = ngens(parent(x))
  maxe = zeros(Int, n)
  node = x.poly.head
  while node !== nothing
    for j in 1:n
      maxe[j] = max(maxe[j], node.exp[j])
    end
    node = node.next
  end
  return maxe
end

function _bar_automorphism_in_module!(
  M::QuantumGroupModule,
  z::PBWAlgebraElem{QuantumFieldElem},
  x::PBWAlgebraElem{QuantumFieldElem},
)
  hom = M.group.bar_automorphism
  powers = _bar_automorphism_generator_powers(hom, _bar_exponent_bounds(x))
  z = zero!(z)
  n = ngens(hom.domain)
  A = hom.codomain
  tmp = zero(A)
  t1 = one(A)
  cf = zero(coefficient_ring(A))
  node = x.poly.head
  while node !== nothing
    t1 = one!(t1)
    for j in n:-1:1
      e = node.exp[j]
      if e != 0
        t2 = mul!(tmp, powers[j][e + 1], t1)
        t1 = _reduce_in_module!(M, t2)
      end
    end
    cf = image!(cf, _BarAutomorphism(), node.coeff)
    z = addmul!(z, t1, cf)
    node = node.next
  end
  return _reduce_in_module!(M, z)
end

function _bar_automorphism_in_module(
  M::QuantumGroupModule, x::PBWAlgebraElem{QuantumFieldElem}
)
  return _bar_automorphism_in_module!(
    M, zero(M.group.algebra), x
  )
end

function _truncate_bar_coefficient!(cf::QuantumFieldElem)
  if iszero(cf)
    return cf
  end
  # Same truncation as the canonical-basis loop of the quantum group:
  # the solved coefficient is bar-invariant, and only the non-negative
  # powers of q are added to the canonical vector.
  if leading_coefficient(cf.d.den) < 0
    cf.d.num = -cf.d.num
    cf.d.den = -cf.d.den
  end
  cf.d.num = shift_right!(cf.d.num, degree(cf.d.den))
  cf.d.den = one!(cf.d.den)
  return cf
end

function _module_canonical_laurent(
  M::QuantumGroupModule,
  b::Vector{Int},
  mons::Vector{Vector{Int}},
  prev::Vector{PBWAlgebraElem{QuantumFieldElem}},
  prev_cols::Vector{Vector{QuantumFieldElem}},
)
  U = M.group
  mon = one(U.algebra)
  monomial_set!(mon.poly, 1, b)
  ford = _to_ordinary_coefficients!(U, deepcopy(mon))
  m_ord = _reduce_in_module!(M, ford)
  mb_ord = _bar_automorphism_in_module(M, ford)
  m = _to_laurent_coefficients!(U, deepcopy(m_ord))
  delta = _to_laurent_coefficients!(U, deepcopy(mb_ord)) - m
  cf = _solve_module_span(
    prev_cols, _module_coordinates(delta, mons), coefficient_ring(U)
  )
  G = deepcopy(m)
  for j in eachindex(cf)
    if iszero(cf[j])
      continue
    end
    cj = deepcopy(cf[j])
    _truncate_bar_coefficient!(cj)
    G = addmul!(G, prev[j], cj)
  end
  return G
end

function _cache_module_canonical!(M::QuantumGroupModule, p::LSPathModelElem)
  U = M.group
  b = lusztig_datum(p, U.w0).datum
  if haskey(M.canonical_basis, b)
    return b
  end

  wt = PathModel.weight(p)
  level = sum(_simple_exponents(M.weight - wt))
  _ensure_level!(M, level)
  idx = M.data.rep_index[wt]
  mons = M.data.paths[idx]

  data = Vector{Int}[
    lusztig_datum(q, U.w0).datum for q in ls_path_model(M.weight)(wt)
  ]
  sort!(data; lt=(x, y) -> _monomial_cmp(x, y) > 0)

  prev = PBWAlgebraElem{QuantumFieldElem}[]
  prev_cols = Vector{QuantumFieldElem}[]
  for d in data
    if _monomial_cmp(d, b) < 0
      break
    end
    cached = get(M.canonical_basis, d, nothing)
    if cached === nothing
      GL = _module_canonical_laurent(M, d, mons, prev, prev_cols)
      M.canonical_basis[copy(d)] = _to_ordinary_coefficients!(U, deepcopy(GL))
    else
      GL = _to_laurent_coefficients!(U, deepcopy(cached))
    end
    push!(prev, GL)
    push!(prev_cols, _module_coordinates(GL, mons))
  end
  @req haskey(M.canonical_basis, b) "canonical basis vector was not stored"
  return b
end

@doc raw"""
    canonical_basis_elem(M::QuantumGroupModule, p::LSPathModelElem) -> QuantumGroupModuleElem

Return the canonical basis vector of `M` indexed by the LS path `p`.

The path is sent to $B(\infty)$ along the reduced word of the quantum group of `M`.
The vector is computed in `M`: the PBW monomial of that Lusztig datum is reduced
in the module, and the bar defect is corrected by the reduced canonical vectors
of the same weight. Those reduced vectors are stored on `M`.

# Examples
```jldoctest
julia> U = Oscar.QuantumGroups.quantum_group(:A, 2);

julia> M = Oscar.QuantumGroups.quantum_group_module(U, [1, 1]);

julia> P = ls_path_model(root_system(U), [1, 1]);

julia> canonical_basis_elem(M, dominant_path(P))
1

julia> v = Oscar.QuantumGroups.highest_weight_vector(M);

julia> canonical_basis_elem(M, PathModel.f(dominant_path(P), 1)) == Oscar.QuantumGroups.negative_chevalley_gens(U)[1] * v
true
```
"""
function canonical_basis_elem(M::QuantumGroupModule, p::LSPathModelElem)
  U = quantum_group(M)
  @req root_system(U) === root_system(parent(p)) "root systems do not match"
  @req highest_weight(M) == highest_weight(parent(p)) "highest weights do not match"
  b = _cache_module_canonical!(M, p)
  return QuantumGroupModuleElem(
    M, PBWAlgebraModuleElem(M.pbw, deepcopy(M.canonical_basis[b]))
  )
end

###############################################################################
#
#   Module structure
#
###############################################################################

elem_type(::Type{QuantumGroupModule}) = QuantumGroupModuleElem

parent_type(::Type{QuantumGroupModuleElem}) = QuantumGroupModule

base_ring(M::QuantumGroupModule) = coefficient_ring(M.group)

base_ring_type(::Type{QuantumGroupModule}) = QuantumField

parent(v::QuantumGroupModuleElem) = v.parent

representative(v::QuantumGroupModuleElem) = representative(v.elem)

function zero(M::QuantumGroupModule)
  return QuantumGroupModuleElem(M, zero(M.pbw))
end

function zero(v::QuantumGroupModuleElem)
  return zero(parent(v))
end

function iszero(v::QuantumGroupModuleElem)
  return iszero(v.elem)
end

function ==(x::QuantumGroupModuleElem, y::QuantumGroupModuleElem)
  return parent(x) === parent(y) && x.elem == y.elem
end

function +(x::QuantumGroupModuleElem, y::QuantumGroupModuleElem)
  check_parent(x, y)
  return QuantumGroupModuleElem(parent(x), x.elem + y.elem)
end

function -(x::QuantumGroupModuleElem, y::QuantumGroupModuleElem)
  check_parent(x, y)
  return QuantumGroupModuleElem(parent(x), x.elem - y.elem)
end

function -(x::QuantumGroupModuleElem)
  return QuantumGroupModuleElem(parent(x), -x.elem)
end

function *(x::QuantumGroupElem, v::QuantumGroupModuleElem)
  M = parent(v)
  @req parent(x) === M.group "quantum group mismatch"
  prod = mul!(zero(M.group.algebra), x.elem, v.elem.elem)
  _ensure_element!(M, prod)
  r = zero(M.group.algebra)
  rem!(r, prod, M.pbw.ideal.gb)
  return QuantumGroupModuleElem(M, PBWAlgebraModuleElem(M.pbw, r))
end

function *(c::QuantumFieldElem, v::QuantumGroupModuleElem)
  return QuantumGroupModuleElem(parent(v), c * v.elem)
end

function *(v::QuantumGroupModuleElem, c::QuantumFieldElem)
  return c * v
end

function show(io::IO, M::QuantumGroupModule)
  io = pretty(io)
  print(io, "Highest weight module of weight ")
  print(io, M.weight)
end

function show(io::IO, v::QuantumGroupModuleElem)
  print(io, representative(v))
end
