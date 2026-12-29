module PathModels

using ..Oscar

import Oscar: weyl_group, root_system, rank, longest_element, gen, reflection
import Oscar: positive_root, positive_coroot, number_of_positive_roots
import Oscar: coefficients, cartan_matrix, WeightLatticeElem, is_dominant


# ---------------------------------------------------------------------------
# Path model
# ---------------------------------------------------------------------------

"""
    PathModel

LS path model of shape `λ`. Weyl group elements are stored by integer ids.
The weight `λ * w` is cached for every Weyl element, not only minimal
representatives, so root operators can run without rebuilding weights.
"""
struct PathModel
  R::RootSystem
  λ::WeightLatticeElem
  W::WeylGroup
  rank::Int
  elems::Vector{WeylGroupElem}
  index::Dict{Vector{UInt8},Int}
  weights::Vector{Vector{Int}}          # fundamental-weight coordinates of λ * w
  pair::Matrix{Int}                     # pair[id, i] = <λ * w, α_i^∨>
  minreps::Vector{Int}                  # ids of minimal-length representatives in W^λ
  ismin::BitVector
  dim::Int                              # number of LS paths, equal to dim V(λ)
end

function PathModel(R::RootSystem, λ::WeightLatticeElem)
  @req root_system(λ) === R "weight and root system do not match"
  @req is_dominant(λ) "weight must be dominant"
  W = weyl_group(R)
  elems = collect(W)
  index = Dict{Vector{UInt8},Int}()
  sizehint!(index, length(elems))
  for (i, w) in enumerate(elems)
    index[collect(Oscar.word(w))] = i
  end
  rk = rank(R)
  weights = Vector{Vector{Int}}(undef, length(elems))
  pair = Matrix{Int}(undef, length(elems), rk)
  λc = Int.(vec(collect(coefficients(λ))))
  for (i, w) in enumerate(elems)
    μ = λ * w
    weights[i] = Int.(vec(collect(coefficients(μ))))
    for s in 1:rk
      pair[i, s] = Int(μ[s])
    end
  end
  # Minimal-length representatives of W^λ: left multiplication by a
  # stabiliser simple reflection must not decrease the length.
  stab = [s for s in 1:rk if λc[s] == 0]
  ismin = trues(length(elems))
  for (i, w) in enumerate(elems)
    for s in stab
      if length(gen(W, s) * w) < length(w)
        ismin[i] = false
        break
      end
    end
  end
  minreps = findall(ismin)
  dim = _module_dimension(R, λ)
  return PathModel(R, λ, W, rk, elems, index, weights, pair, minreps, ismin, dim)
end

# Weyl dimension formula. The number of LS paths of shape λ is dim V(λ).
function _module_dimension(R::RootSystem, λ::WeightLatticeElem)
  rho = weyl_vector(R)
  num = ZZ(1)
  den = ZZ(1)
  for α in positive_roots(R)
    num *= ZZ(dot(λ + rho, α))
    den *= ZZ(dot(rho, α))
  end
  return Int(div(num, den))
end

PathModel(R::RootSystem, λ::Vector{<:Integer}) = PathModel(R, WeightLatticeElem(R, λ))

Base.length(P::PathModel) = length(P.minreps)

function weyl_id(P::PathModel, w::WeylGroupElem)
  return P.index[collect(Oscar.word(w))]
end

id_one(P::PathModel) = P.index[UInt8[]]

"""
    LSPath

Piecewise-linear LS path. `lens[k]` is the parameter length of segment `k`,
and `wids[k]` is the Weyl-element id of that segment. Lengths sum to 1.
"""
struct LSPath
  parent::PathModel
  lens::Vector{Rational{Int}}
  wids::Vector{Int}
end

function Base.:(==)(p::LSPath, q::LSPath)
  return p.parent === q.parent && p.lens == q.lens && p.wids == q.wids
end

function Base.hash(p::LSPath, h::UInt)
  h = hash(p.lens, h)
  return hash(p.wids, h)
end

function dominant_path(P::PathModel)
  return LSPath(P, Rational{Int}[1], Int[id_one(P)])
end

function copy_path(p::LSPath)
  return LSPath(p.parent, copy(p.lens), copy(p.wids))
end

function path_weight(p::LSPath)
  P = p.parent
  accq = zeros(Rational{Int}, P.rank)
  for k in eachindex(p.lens)
    μ = P.weights[p.wids[k]]
    t = p.lens[k]
    for i in 1:P.rank
      accq[i] += t * μ[i]
    end
  end
  @assert all(denominator(x) == 1 for x in accq)
  return Int[Int(x) for x in accq]
end

function halpha(p::LSPath, i::Int)
  P = p.parent
  h = Vector{Rational{Int}}(undef, length(p.lens) + 1)
  h[1] = 0
  for k in eachindex(p.lens)
    h[k + 1] = h[k] + p.lens[k] * P.pair[p.wids[k], i]
  end
  return h
end

function eps(p::LSPath, i::Int)
  isempty(p.lens) && return 0
  return -Int(minimum(halpha(p, i)))
end

function phi(p::LSPath, i::Int)
  isempty(p.lens) && return 0
  h = halpha(p, i)
  return Int(h[end] - minimum(h))
end

function _normalize!(lens::Vector{Rational{Int}}, wids::Vector{Int})
  k = 1
  while k < length(wids)
    if wids[k] == wids[k + 1]
      lens[k] += lens[k + 1]
      deleteat!(lens, k + 1)
      deleteat!(wids, k + 1)
    elseif iszero(lens[k])
      deleteat!(lens, k)
      deleteat!(wids, k)
    else
      k += 1
    end
  end
  if !isempty(lens) && iszero(lens[end])
    pop!(lens)
    pop!(wids)
  end
  return nothing
end

"""
Apply `f_i` in place. Returns `false` and clears the path if the operator
annihilates it.
"""
function f_alpha!(p::LSPath, i::Int)
  P = p.parent
  h = halpha(p, i)
  # last time the global minimum is attained
  j = 1
  for l in 2:length(h)
    if h[l] <= h[j]
      j = l
    end
  end
  k = findnext(x -> x >= h[j] + 1, h, j + 1)
  if isnothing(k)
    empty!(p.lens)
    empty!(p.wids)
    return false
  end
  # cut the segment that contains the rise of height 1
  of = (h[k] - h[j] - 1) // P.pair[p.wids[k - 1], i]
  if !iszero(of)
    insert!(p.lens, k, of)
    insert!(p.wids, k, p.wids[k - 1])
    p.lens[k - 1] -= of
  end
  if j > 1 && length(P.elems[p.wids[j - 1]]) == length(P.elems[p.wids[j]]) + 1
    p.lens[j - 1] += p.lens[j]
    deleteat!(p.lens, j)
    deleteat!(p.wids, j)
    k -= 1
  end
  for l in j:(k - 1)
    w2 = Oscar.rmul!(deepcopy(P.elems[p.wids[l]]), i)
    p.wids[l] = weyl_id(P, w2)
  end
  _normalize!(p.lens, p.wids)
  return true
end

function e_alpha!(p::LSPath, i::Int)
  P = p.parent
  h = halpha(p, i)
  j = argmin(h)  # first time the global minimum is attained
  k = findprev(x -> x >= h[j] + 1, h, j - 1)
  if isnothing(k)
    empty!(p.lens)
    empty!(p.wids)
    return false
  end
  of = (h[j] + 1 - h[k]) // P.pair[p.wids[k], i]
  if !iszero(of)
    insert!(p.lens, k, of)
    insert!(p.wids, k, p.wids[k])
    p.lens[k + 1] -= of
    k += 1
    j += 1
  end
  if j <= length(p.lens) && length(P.elems[p.wids[j - 1]]) == length(P.elems[p.wids[j]]) + 1
    p.lens[j] += p.lens[j - 1]
    deleteat!(p.lens, j - 1)
    deleteat!(p.wids, j - 1)
    j -= 1
  end
  for l in k:(j - 1)
    w2 = Oscar.rmul!(deepcopy(P.elems[p.wids[l]]), i)
    p.wids[l] = weyl_id(P, w2)
  end
  _normalize!(p.lens, p.wids)
  return true
end

function f_alpha(p::LSPath, i::Int)
  q = copy_path(p)
  f_alpha!(q, i)
  return q
end

function apply_f!(p::LSPath, i::Int, n::Int)
  for _ in 1:n
    f_alpha!(p, i) || return false
  end
  return true
end

# ---------------------------------------------------------------------------
# 1. Crystal iterator
# ---------------------------------------------------------------------------

struct CrystalPathIterator
  model::PathModel
end

Base.IteratorSize(::Type{CrystalPathIterator}) = Base.HasLength()
Base.length(it::CrystalPathIterator) = it.model.dim
Base.eltype(::Type{CrystalPathIterator}) = LSPath

function Base.iterate(it::CrystalPathIterator)
  p = dominant_path(it.model)
  queue = LSPath[p]
  seen = Set{LSPath}([p])
  return p, (queue, seen, 1)
end

function Base.iterate(it::CrystalPathIterator, state)
  queue, seen, head = state
  P = it.model
  while head <= length(queue)
    p = queue[head]
    head += 1
    for i in 1:P.rank
      q = copy_path(p)
      if f_alpha!(q, i) && !(q in seen)
        push!(seen, q)
        push!(queue, q)
      end
    end
    if head <= length(queue)
      return queue[head], (queue, seen, head)
    end
  end
  return nothing
end

# ---------------------------------------------------------------------------
# 2. String polytope
# ---------------------------------------------------------------------------

function reduced_word(P::PathModel)
  return Int.(collect(Oscar.word(longest_element(P.W))))
end

"""
Upper bound on string coordinate `r`, given later coordinates.
Uses `a_r ≤ <λ - ∑_{j>r} a_j α_{i_j}, α_{i_r}^∨>`.
"""
function string_bound(P::PathModel, word::Vector{Int}, a::Vector{Int}, r::Int)
  C = cartan_matrix(P.R)
  ub = Int(P.λ[word[r]])
  for j in (r + 1):length(word)
    ub -= a[j] * Int(C[word[r], word[j]])
  end
  return ub
end

function string_to_path(P::PathModel, word::Vector{Int}, a::Vector{Int})
  p = dominant_path(P)
  for r in length(word):-1:1
    apply_f!(p, word[r], a[r]) || return nothing
  end
  return p
end

# Lattice points of the weight inequalities are strings. Only adapted strings
# are lattice points of Littelmann's string polytope: at every stage the
# intermediate path is killed by the corresponding raising operator.
function is_adapted_string(P::PathModel, word::Vector{Int}, a::Vector{Int})
  p = dominant_path(P)
  for r in length(word):-1:1
    i = word[r]
    eps(p, i) == 0 || return false
    a[r] <= phi(p, i) || return false
    apply_f!(p, i, a[r]) || return false
  end
  return true
end

"""
    StringPathIterator

Iterate LS paths by walking the adapted strings of Littelmann's string
polytope. A frame `(path, r, next_a, max_a)` means that coordinates
`r+1, ..., N` have already been applied, `path` is the resulting LS path,
and the next value of coordinate `r` still to try is `next_a`.
"""
struct StringPathIterator
  model::PathModel
  word::Vector{Int}
end

StringPathIterator(P::PathModel) = StringPathIterator(P, reduced_word(P))

Base.IteratorSize(::Type{StringPathIterator}) = Base.HasLength()
Base.length(it::StringPathIterator) = it.model.dim
Base.eltype(::Type{StringPathIterator}) = LSPath

mutable struct StringState
  # each frame: path, coordinate index r, next string value, maximal string value
  stack::Vector{Tuple{LSPath,Int,Int,Int}}
end

function _push_string_frame!(it::StringPathIterator, st::StringState, p::LSPath, r::Int)
  if r == 0
    push!(st.stack, (p, 0, 0, 0))
    return true
  end
  i = it.word[r]
  # adapted strings require the intermediate path to be killed by e_i
  eps(p, i) == 0 || return false
  push!(st.stack, (p, r, 0, phi(p, i)))
  return true
end

function Base.iterate(it::StringPathIterator)
  st = StringState(Tuple{LSPath,Int,Int,Int}[])
  _push_string_frame!(it, st, dominant_path(it.model), length(it.word)) || return nothing
  return iterate(it, st)
end

function Base.iterate(it::StringPathIterator, st::StringState)
  while !isempty(st.stack)
    p, r, next_a, max_a = st.stack[end]
    if r == 0
      pop!(st.stack)
      return copy_path(p), st
    end
    if next_a > max_a
      pop!(st.stack)
      continue
    end
    # record the successor before descending, then apply f if another value remains
    st.stack[end] = (p, r, next_a + 1, max_a)
    q = copy_path(p)
    if next_a > 0
      apply_f!(q, it.word[r], next_a) || continue
    end
    _push_string_frame!(it, st, q, r - 1)
  end
  return nothing
end

"""
Lattice points of Littelmann's string polytope, via polymake.
Returns the points and the time spent building the polytope and enumerating.
"""
function string_polytope_points(P::PathModel; word::Vector{Int}=reduced_word(P))
  N = length(word)
  C = cartan_matrix(P.R)
  # inequalities:
  #   -a_r ≤ 0
  #   a_r + ∑_{j>r} a_j C[i_r, i_j] ≤ λ[i_r]
  rows = 2N
  A = zeros(Int, rows, N)
  b = zeros(Int, rows)
  for r in 1:N
    A[r, r] = -1
    b[r] = 0
    A[N + r, r] = 1
    for j in (r + 1):N
      A[N + r, j] = Int(C[word[r], word[j]])
    end
    b[N + r] = Int(P.λ[word[r]])
  end
  Q = polyhedron(QQ, A, b)
  pts = lattice_points(Q)
  out = Vector{Int}[]
  for pt in pts
    push!(out, Int.(collect(pt)))
  end
  return out
end

struct PolymakeStringIterator
  model::PathModel
  word::Vector{Int}
  points::Vector{Vector{Int}}
end

function PolymakeStringIterator(P::PathModel)
  word = reduced_word(P)
  pts = [a for a in string_polytope_points(P; word) if is_adapted_string(P, word, a)]
  return PolymakeStringIterator(P, word, pts)
end

Base.IteratorSize(::Type{PolymakeStringIterator}) = Base.HasLength()
Base.length(it::PolymakeStringIterator) = it.model.dim
Base.eltype(::Type{PolymakeStringIterator}) = LSPath

function Base.iterate(it::PolymakeStringIterator, k::Int=1)
  k <= length(it.points) || return nothing
  p = string_to_path(it.model, it.word, it.points[k])
  return p, k + 1
end

# ---------------------------------------------------------------------------
# 3. LS chains and bonds
# ---------------------------------------------------------------------------

"""
Covering data for the Hasse diagram of W^λ.
`covers[u]` lists `(v, m)` where `v` is covered by `u` and
`m = |<λ * v, β^∨>|` is the bond of that cover, using the positive root
that realises the reflection.
"""
struct LSChainData
  model::PathModel
  covers::Vector{Vector{Tuple{Int,Int}}}   # indexed by position in minreps, 1-based local ids
  local_of::Dict{Int,Int}                 # weyl id -> local index
  weyl_of::Vector{Int}                    # local index -> weyl id
  denom::Int
  # admissible[u][v] = sorted list of integers k with 0 < k < denom and
  # (k/denom)-chain from u down to v. Only stored for u > v.
  admissible::Dict{Tuple{Int,Int},Vector{Int}}
end

function _coroot_pairing(P::PathModel, wid::Int, βidx::Int)
  # <λ * w, β^∨>
  μ = P.weights[wid]
  βv = positive_coroot(P.R, βidx)
  # coroot coefficients in the simple-coroot basis; pairing is the
  # corresponding combination of simple-coroot pairings μ[i]
  coeffs = vec(collect(coefficients(βv)))
  s = 0
  for i in 1:P.rank
    s += μ[i] * Int(coeffs[i])
  end
  return s
end

function _right_reflect_id(P::PathModel, wid::Int, βidx::Int)
  β = positive_root(P.R, βidx)
  s = reflection(β)
  # Crystal operators act by right multiplication, and λ * w matches the
  # Weyl labels produced by those operators. Covers are taken on the right.
  w2 = P.elems[wid] * s
  return weyl_id(P, w2)
end

function build_chain_data(P::PathModel)
  n = length(P.minreps)
  local_of = Dict{Int,Int}()
  for (li, wid) in enumerate(P.minreps)
    local_of[wid] = li
  end
  npos = number_of_positive_roots(P.R)
  covers = [Tuple{Int,Int}[] for _ in 1:n]
  maxbond = 1
  for (li, wid) in enumerate(P.minreps)
    lw = length(P.elems[wid])
    for βidx in 1:npos
      vid = _right_reflect_id(P, wid, βidx)
      P.ismin[vid] || continue
      if length(P.elems[vid]) == lw - 1
        # bond uses the lower element, matching <κ_i(λ), β_i^∨>
        m = abs(_coroot_pairing(P, vid, βidx))
        m == 0 && continue
        lj = local_of[vid]
        push!(covers[li], (lj, m))
        maxbond = lcm(maxbond, m)
      end
    end
  end
  data = LSChainData(P, covers, local_of, copy(P.minreps), maxbond, Dict{Tuple{Int,Int},Vector{Int}}())
  _fill_admissible!(data)
  return data
end

function _fill_admissible!(data::LSChainData)
  n = length(data.weyl_of)
  D = data.denom
  # For each upper element and each k, mark every lower element reachable
  # by a (k/D)-chain.
  reachable = [falses(n) for _ in 1:n]
  for u in 1:n
    for k in 1:(D - 1)
      fill!(reachable[u], false)
      # BFS downward
      stack = Int[u]
      seen = falses(n)
      seen[u] = true
      while !isempty(stack)
        x = pop!(stack)
        for (y, m) in data.covers[x]
          # (k/D) * pairing ∈ ℤ  iff  D divides k*m? pairing absolute is m,
          # and m may share factors with D. Condition: (k * m) % D == 0.
          if !seen[y] && (k * m) % D == 0
            seen[y] = true
            reachable[u][y] = true
            push!(stack, y)
          end
        end
      end
      for v in 1:n
        if reachable[u][v]
          key = (u, v)
          push!(get!(data.admissible, key, Int[]), k)
        end
      end
    end
  end
  return data
end

function chain_path(P::PathModel, data::LSChainData, chain::Vector{Int}, breaks::Vector{Int})
  # chain local ids, breaks numerators over data.denom, last break is implicit 1
  D = data.denom
  lens = Rational{Int}[]
  wids = Int[]
  prev = 0
  for t in 1:length(chain)
    num = t == length(chain) ? D : breaks[t]
    push!(lens, (num - prev) // D)
    push!(wids, data.weyl_of[chain[t]])
    prev = num
  end
  p = LSPath(P, lens, wids)
  _normalize!(p.lens, p.wids)
  return p
end

struct LSChainIterator
  data::LSChainData
end

LSChainIterator(P::PathModel) = LSChainIterator(build_chain_data(P))

Base.IteratorSize(::Type{LSChainIterator}) = Base.HasLength()
Base.length(it::LSChainIterator) = it.data.model.dim
Base.eltype(::Type{LSChainIterator}) = LSPath

mutable struct LSChainState
  # stack frames: (chain, breaks, next candidate index encoded)
  # We DFS with an explicit stack of partial paths.
  stack::Vector{Tuple{Vector{Int},Vector{Int},Int,Int}}
  # frame = (chain, breaks, next_lower_pos, next_k_index)
  started::Bool
  emit_queue::Vector{LSPath}
end

function Base.iterate(it::LSChainIterator)
  data = it.data
  P = data.model
  # seed: every minimal representative is a length-1 LS path
  q = LSPath[]
  for u in 1:length(data.weyl_of)
    push!(q, chain_path(P, data, Int[u], Int[]))
  end
  st = LSChainState(Tuple{Vector{Int},Vector{Int},Int,Int}[], true, q)
  # also seed DFS from every singleton chain
  for u in 1:length(data.weyl_of)
    push!(st.stack, (Int[u], Int[], 1, 1))
  end
  return iterate(it, st)
end

function _next_extension!(it::LSChainIterator, st::LSChainState)
  data = it.data
  n = length(data.weyl_of)
  D = data.denom
  while !isempty(st.stack)
    chain, breaks, vpos, kpos = st.stack[end]
    u = chain[end]
    prev = isempty(breaks) ? 0 : breaks[end]
    extended = false
    v = vpos
    while v <= n
      key = (u, v)
      ks = get(data.admissible, key, nothing)
      if !isnothing(ks)
        ki = (v == vpos) ? kpos : 1
        while ki <= length(ks)
          k = ks[ki]
          if k > prev
            # emit extension
            newchain = copy(chain)
            push!(newchain, v)
            newbreaks = copy(breaks)
            push!(newbreaks, k)
            # record continuation point
            st.stack[end] = (chain, breaks, v, ki + 1)
            push!(st.stack, (newchain, newbreaks, 1, 1))
            push!(st.emit_queue, chain_path(data.model, data, newchain, newbreaks))
            return true
          end
          ki += 1
        end
      end
      v += 1
    end
    pop!(st.stack)
  end
  return false
end

function Base.iterate(it::LSChainIterator, st::LSChainState)
  if !isempty(st.emit_queue)
    p = popfirst!(st.emit_queue)
    return p, st
  end
  while _next_extension!(it, st)
    if !isempty(st.emit_queue)
      p = popfirst!(st.emit_queue)
      return p, st
    end
  end
  return nothing
end

# ---------------------------------------------------------------------------
# helpers for checking
# ---------------------------------------------------------------------------

@doc raw"""
    path_model(R::RootSystem, wt) -> PathModel

Return the Lakshmibai--Seshadri path model of the dominant weight `wt`.

# Examples
```jldoctest
julia> P = path_model(root_system(:A, 2), [1, 1]);

julia> length(collect(ls_paths(P)))
8
```
"""
function path_model(R::RootSystem, wt::WeightLatticeElem)
  return PathModel(R, wt)
end

path_model(R::RootSystem, wt::Vector{<:Integer}) = PathModel(R, WeightLatticeElem(R, wt))

@doc raw"""
    ls_paths(P::PathModel)

Iterate every LS path of shape `P.λ`.

The iterator enumerates Bruhat chains of minimal-length representatives in
`W^λ`, including chains that are not maximal, and keeps those rational
breakpoints that are admitted by the bonds of the covers.
`length` of the iterator is the dimension of the irreducible module of
highest weight `P.λ`.

# Examples
```jldoctest
julia> P = path_model(root_system(:A, 1), [2]);

julia> length(collect(ls_paths(P)))
3
```
"""
ls_paths(P::PathModel) = LSChainIterator(P)

@doc raw"""
    crystal_paths(P::PathModel)

Iterate every LS path of shape `P.λ` by applying crystal operators to the
dominant path.
"""
crystal_paths(P::PathModel) = CrystalPathIterator(P)

@doc raw"""
    string_paths(P::PathModel)

Iterate every LS path of shape `P.λ` by enumerating the adapted strings of
Littelmann's string polytope and converting each string into a path.
"""
string_paths(P::PathModel) = StringPathIterator(P)

export PathModel, LSPath, path_model, ls_paths, crystal_paths, string_paths

end # module PathModels

using .PathModels

export PathModel, LSPath, path_model, ls_paths, crystal_paths, string_paths
