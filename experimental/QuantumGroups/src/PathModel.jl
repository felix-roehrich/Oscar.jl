module PathModel

import ..Crystal: e, e!, f, f!, eps, phi, weight

function h end

end

@doc raw"""
    dominant_path(P::AbstractPathModel) -> AbstractPathModelElem

Return the highest weight path of `P`.
"""
function dominant_path(::AbstractPathModel)
  error("not implemented")
end

@doc raw"""
    highest_weight(P::AbstractPathModel) -> WeightLatticeElem

Return the highest weight of `P`.
"""
function highest_weight(::AbstractPathModel)
  error("not implemented")
end

@doc raw"""
    is_dominant(p::AbstractPathModelElem) -> Bool

Return whether `p` is the highest weight path of its path model.
"""
function is_dominant(::AbstractPathModelElem)
  error("not implemented")
end

@doc raw"""
    adapted_string(p::AbstractPathModelElem, w::Vector{Int}) -> Vector{Int}

Return the string parametrization of `p` along the word `w`.
The entry in position `k` is $\varepsilon_{w_k}$ of the path obtained by applying
$\tilde{e}_{w_1}^{a_1} \cdots \tilde{e}_{w_{k-1}}^{a_{k-1}}$.
"""
function adapted_string(p::AbstractPathModelElem, w::Vector{Int})
  s = zero(w)
  b = deepcopy(p)
  for i in 1:length(w)
    s[i] = PathModel.eps(b, w[i])
    PathModel.e!(b, w[i], s[i])
  end
  return s
end

###############################################################################
#
#   LS path model
#
###############################################################################

# Stable Weyl groups act on weights from the right. An LS path uses the left
# action, which applies the letters of `w` from last to first.
function _act_from_the_left(w::WeylGroupElem, wt::WeightLatticeElem)
  acted = deepcopy(wt)
  for s in Iterators.reverse(word(w))
    reflect!(acted, Int(s))
  end
  return acted
end

function _extremal_weight(P::LSPathModel, w::WeylGroupElem)
  cached = get(P.ext, word(w), nothing)
  if !isnothing(cached)
    return cached
  end
  return get!(P.ext, deepcopy(word(w)), oscar_coefficients(_act_from_the_left(w, P.wt)))
end

function Base.show(io::IO, mime::MIME"text/plain", P::LSPathModel)
  print(io, "LS path model for ")
  show(io, mime, P.wt)
end

function Base.show(io::IO, P::LSPathModel)
  if is_terse(io)
    print(io, "LS path model")
  else
    print(io, "LS path model for $(P.wt)")
  end
end

@doc raw"""
    ls_path_model(wt::WeightLatticeElem) -> LSPathModel
    ls_path_model(R::RootSystem, wt::Vector{<:IntegerUnion}) -> LSPathModel

Return the Lakshmibai-Seshadri path model of highest weight `wt`.
`wt` must be dominant. Coefficients are taken with respect to the fundamental weights.

The model iterates its LS paths. Iteration enumerates Bruhat chains of
minimal-length representatives for the left Weyl action, including chains that
are not maximal, and keeps the rational breakpoints admitted by the bonds of
the covers. `length` of the model is the dimension of the irreducible module
of highest weight `wt`. OSCAR exposes the right action `lambda * w`, so the left
action is `lambda * inv(w)`.
"""
function ls_path_model(wt::WeightLatticeElem)
  return LSPathModel(wt)
end

function ls_path_model(R::RootSystem, wt::Vector{<:IntegerUnion})
  return ls_path_model(WeightLatticeElem(R, wt))
end

@doc raw"""
    (P::LSPathModel)(a::Vector{Tuple{RationalUnion,WeylGroupElem}}) -> LSPathModelElem

Construct the LS path in `P` with the given sequence of lengths and Weyl group elements.
The elements of `a` are the pairs $(t_k, w_k)$ of an LS sequence, starting after time $0$.
"""
function (P::LSPathModel)(a::Vector{<:Tuple{RationalUnion,WeylGroupElem}})
  return LSPathModelElem(P, [LSPathSegment(QQ(t), deepcopy(w)) for (t, w) in a])
end

function dominant_path(P::LSPathModel)
  W = weyl_group(root_system(P))
  return LSPathModelElem(P, [LSPathSegment(one(QQ), one(W))])
end

function highest_weight(P::LSPathModel)
  return P.wt
end

@doc raw"""
    root_system(P::LSPathModel) -> RootSystem

Return the root system of `P`.
"""
function root_system(P::LSPathModel)
  return root_system(P.wt)
end

function Base.hash(s::LSPathSegment, h::UInt)
  b = 0x73a37b46bd4d49b4 % UInt
  h = hash(s.t, h)
  h = hash(s.w, h)
  return xor(h, b)
end

function Base.:(==)(s1::LSPathSegment, s2::LSPathSegment)
  return s1.t == s2.t && s1.w == s2.w
end

@doc raw"""
    parent(p::LSPathModelElem) -> LSPathModel

Return the path model containing `p`.
"""
function parent(p::LSPathModelElem)
  return p.parent
end

function Base.:(==)(p::LSPathModelElem, q::LSPathModelElem)
  return parent(p) === parent(q) && p.s == q.s
end

function Base.:(<)(p::LSPathModelElem, q::LSPathModelElem)
  for i in 1:min(length(p.s), length(q.s))
    if p.s[i].w < q.s[i].w
      return true
    elseif p.s[i].w == q.s[i].w
      if p.s[i].t < q.s[i].t
        return true
      elseif p.s[i].t > q.s[i].t
        return false
      end
    else
      return false
    end
  end
  return false
end

function Base.deepcopy_internal(p::LSPathModelElem, dict::IdDict)
  if haskey(dict, p)
    return dict[p]::LSPathModelElem
  end
  p2 = LSPathModelElem(parent(p), deepcopy_internal(p.s, dict))
  dict[p] = p2
  return p2
end

function Base.hash(p::LSPathModelElem, h::UInt)
  b = 0xd379e91be1f36479 % UInt
  h = hash(parent(p), h)
  h = hash(p.s, h)
  return xor(h, b)
end

function expressify(p::LSPathModelElem, s=:e; context=nothing)
  sum = Expr(:call, :+)
  for seg in p.s
    push!(sum.args, Expr(:call, :*, expressify(seg.t; context=context), "$s($(seg.w))"))
  end
  return sum
end
@enable_all_show_via_expressify LSPathModelElem

function is_dominant(p::LSPathModelElem)
  if length(p.s) != 1
    return false
  end
  seg = only(p.s)
  return isone(seg.t) && isone(seg.w)
end

@doc raw"""
    ls_sequence(p::LSPathModelElem) -> Tuple{Vector{WeylGroupElem},Vector{QQFieldElem}}

Return the Weyl group elements and the partial sums of the segment lengths of `p`.
The second vector starts with $0$ and ends with $1$ for an LS path.
"""
function ls_sequence(p::LSPathModelElem)
  return map(s -> s.w, p.s),
  [zero(QQ); accumulate((t, s) -> t + s.t, p.s; init=zero(QQ))]
end

@doc raw"""
    PathModel.h(p::LSPathModelElem, i::Int) -> Vector{QQFieldElem}

Return the values of the height function $h_{\alpha_i}$ at the bending points of `p`.
"""
function PathModel.h(p::LSPathModelElem, i::Int)
  h = sizehint!(QQFieldElem[zero(QQ)], length(p.s) + 1)
  for k in 1:length(p.s)
    push!(h, h[k] + p.s[k].t * _extremal_weight(parent(p), p.s[k].w)[i])
  end
  return h
end

@doc raw"""
    lmul(x::WeylGroupElem, i::Integer) -> WeylGroupElem

Return the result of multiplying `x` from the left by the `i`-th simple reflection.

The result uses the same short lex normal form as `gen(parent(x), i) * x`.
"""
function lmul(x::WeylGroupElem, i::Integer)
  return lmul!(deepcopy(x), i)
end

@doc raw"""
    lmul!(x::WeylGroupElem, i::Integer) -> WeylGroupElem

Multiply `x` in-place from the left by the `i`-th simple reflection, and return the result.

The stored word is replaced by the short lex normal form of `gen(parent(x), i) * x`.
"""
function lmul!(x::WeylGroupElem, i::Integer)
  @req 1 <= i <= rank(root_system(parent(x))) "Invalid generator"
  # Short lex is produced by right multiplication. Left multiplication by a simple
  # reflection is not a single insertion or deletion in that normal form, so replace
  # the whole word by the normal form of the product.
  y = gen(parent(x), i) * x
  w = word(x)
  empty!(w)
  append!(w, word(y))
  return x
end

function PathModel.e!(p::LSPathModelElem, i::Int)
  h = PathModel.h(p, i)
  j = argmin(h) # first time the global minimum is attained
  k = findprev(>=(h[j] + 1), h, j - 1)
  if isnothing(k)
    empty!(p.s)
    return p
  end

  of = (h[j] + 1 - h[k])//_extremal_weight(parent(p), p.s[k].w)[i]
  if !iszero(of)
    insert!(p.s, k, LSPathSegment(of, deepcopy(p.s[k].w)))
    sub!(p.s[k + 1].t, p.s[k + 1].t, of)
    k += 1
    j += 1
  end
  if j <= length(p.s) && length(p.s[j - 1].w) == length(p.s[j].w) + 1
    add!(p.s[j].t, p.s[j].t, p.s[j - 1].t)
    deleteat!(p.s, j - 1)
    j -= 1
  end
  for l in k:(j - 1)
    lmul!(p.s[l].w, i)
  end
  return p
end

function PathModel.e!(p::LSPathModelElem, i::Int, n::Int)
  for _ in 1:n
    PathModel.e!(p, i)
  end
  return p
end

function PathModel.f!(p::LSPathModelElem, i::Int)
  h = PathModel.h(p, i)
  # last time the global minimum is attained
  j = 1
  for l in 2:length(h)
    if h[l] <= h[j]
      j = l
    end
  end
  k = findnext(>=(h[j] + 1), h, j + 1)
  if isnothing(k)
    empty!(p.s)
    return p
  end

  of = (h[k] - h[j] - 1)//_extremal_weight(parent(p), p.s[k - 1].w)[i]
  if !iszero(of)
    insert!(p.s, k, LSPathSegment(of, deepcopy(p.s[k - 1].w)))
    sub!(p.s[k - 1].t, p.s[k - 1].t, of)
  end
  if j > 1 && length(p.s[j - 1].w) == length(p.s[j].w) + 1
    add!(p.s[j - 1].t, p.s[j - 1].t, p.s[j].t)
    deleteat!(p.s, j)
    k -= 1
  end
  for l in j:(k - 1)
    lmul!(p.s[l].w, i)
  end
  return p
end

function PathModel.f!(p::LSPathModelElem, i::Int, n::Int)
  for _ in 1:n
    PathModel.f!(p, i)
  end
  return p
end

function PathModel.e(p::LSPathModelElem, i::Int)
  return PathModel.e!(deepcopy(p), i)
end

function PathModel.e(p::LSPathModelElem, i::Int, n::Int)
  return PathModel.e!(deepcopy(p), i, n)
end

function PathModel.f(p::LSPathModelElem, i::Int)
  return PathModel.f!(deepcopy(p), i)
end

function PathModel.f(p::LSPathModelElem, i::Int, n::Int)
  return PathModel.f!(deepcopy(p), i, n)
end

function PathModel.eps(p::LSPathModelElem, i::Int)
  return -Int(minimum(PathModel.h(p, i)))
end

function PathModel.phi(p::LSPathModelElem, i::Int)
  h = PathModel.h(p, i)
  return Int(h[end]) - Int(minimum(h))
end

function PathModel.weight(p::LSPathModelElem)
  R = root_system(parent(p))
  acc = zero_matrix(QQ, 1, rank(R))
  for seg in p.s
    acc += seg.t * change_base_ring(QQ, _extremal_weight(parent(p), seg.w))
  end
  return WeightLatticeElem(R, [ZZ(acc[1, i]) for i in 1:rank(R)])
end

@doc raw"""
    ls_string(p::LSPathModelElem, w::Vector{Int}) -> Vector{Int}

Return the LS string of `p` read along the word `w`, from the right.
For each letter, the contribution is the sum of the segment lengths whose
Weyl group element has that letter as a left descent, taken while the
descent can be removed.
"""
function ls_string(p::LSPathModelElem, w::Vector{Int})
  str = zeros(Int, length(w))
  t = deepcopy(p)
  for i in length(w):-1:1
    n = zero(QQ)
    for seg in t.s
      # `s_i` is a left descent exactly when left multiplication shortens the word.
      # The shortened word is not always the old word with one letter removed.
      y = lmul(seg.w, w[i])
      if length(y) > length(seg.w)
        break
      end
      wrd = word(seg.w)
      empty!(wrd)
      append!(wrd, word(y))
      n += seg.t * _extremal_weight(parent(p), seg.w)[w[i]]
    end
    str[i] = Int(ZZ(n))
  end
  return str
end

function (P::LSPathModel)(wt::Vector{<:IntegerUnion})
  return P(WeightLatticeElem(root_system(P), wt))
end

function (P::LSPathModel)(w::WeightLatticeElem)
  nf = oscar_coefficients(RootSpaceElem(P.wt - w))
  if !all(is_integral, nf)
    return LSPathModelElem[]
  end
  nf = [Int(ZZ(nf[i])) for i in 1:length(nf)]

  W = weyl_group(root_system(P))
  w0 = longest_element(W)
  path = zeros(Int, length(w0))
  a = dominant_path(P)
  points = LSPathModelElem[]
  num = zeros(Int, length(nf))

  i = length(w0)
  while true
    s = Int(w0[i])
    mi = min(PathModel.phi(a, s), nf[s] - num[s])
    PathModel.f!(a, s, mi)
    num[s] += mi
    path[i] += mi

    ok = num == nf
    if i == 1 || ok
      if ok && !(a in points)
        push!(points, deepcopy(a))
      end

      PathModel.e!(a, s, path[i])
      num[s] -= path[i]
      path[i] = 0

      while path[i] == 0
        i += 1
        if i > length(w0)
          @goto done
        end
      end

      s = Int(w0[i])
      PathModel.e!(a, s)
      num[s] -= 1
      path[i] -= 1
    end
    i -= 1
  end
  @label done

  return points
end

@doc raw"""
    lusztig_datum(p::LSPathModelElem, w0::Vector{<:Integer}) -> LusztigDatum

Return the Lusztig datum of `p` in the coordinates of the reduced word `w0`.
`w0` must be a reduced decomposition of the longest Weyl group element.
The datum is the image of `p` under the unique strict embedding of the crystal
of `parent(p)` into $B(\infty)$ that sends the highest weight path to $0$.
"""
function lusztig_datum(p::LSPathModelElem, w0::Vector{<:Integer})
  word = Vector{UInt8}(w0)
  d = lusztig_datum(root_system(parent(p)), word)
  s = adapted_string(p, Vector{Int}(word))
  # `s` is read by `e` from the left, so rebuild with `f` from the right.
  for k in length(word):-1:1
    n = s[k]
    iszero(n) && continue
    Crystal.f!(d, Int(word[k]), n)
  end
  _state!(d, word)
  return d
end

###############################################################################
#
#   Iteration of LS paths
#
###############################################################################

# Weyl elements, minimal representatives, and covering data for iterating
# the LS paths of an `LSPathModel`. Weights use the left action `lambda * inv(w)`.
struct LSChainData
  elems::Vector{WeylGroupElem}
  index::Dict{Vector{UInt8},Int}
  minreps::Vector{Int}
  ismin::BitVector
  covers::Vector{Vector{Tuple{Int,Int}}}
  local_of::Dict{Int,Int}
  weyl_of::Vector{Int}
  denom::Int
  admissible::Dict{Tuple{Int,Int},Vector{Int}}
end

mutable struct LSChainState
  stack::Vector{Tuple{Vector{Int},Vector{Int},Int,Int}}
  emit_queue::Vector{LSPathModelElem}
end

Base.IteratorSize(::Type{LSPathModel}) = Base.HasLength()
Base.length(P::LSPathModel) = dim_of_simple_module(root_system(P), highest_weight(P))
Base.eltype(::Type{LSPathModel}) = LSPathModelElem

function _weyl_id(index::Dict{Vector{UInt8},Int}, w::WeylGroupElem)
  return index[copy(word(w))]
end

function _left_weight_pairing(P::LSPathModel, w::WeylGroupElem, beta_idx::Int)
  # OSCAR exposes the right action `lambda * w`. The left action is `lambda * inv(w)`,
  # which is the action already cached by `_extremal_weight`.
  mu = _extremal_weight(P, w)
  beta_v = oscar_coefficients(positive_coroot(root_system(P), beta_idx))
  s = 0
  for i in 1:rank(root_system(P))
    s += Int(mu[i]) * Int(beta_v[i])
  end
  return s
end

function _build_chain_data(P::LSPathModel)
  R = root_system(P)
  W = weyl_group(R)
  elems = collect(W)
  index = Dict{Vector{UInt8},Int}()
  sizehint!(index, length(elems))
  for (i, w) in enumerate(elems)
    index[copy(word(w))] = i
  end
  lambda_c = oscar_coefficients(highest_weight(P))
  rk = rank(R)
  # Minimal-length representatives for the left action: right multiplication
  # by a stabiliser simple reflection must not decrease the length.
  stab = [s for s in 1:rk if iszero(lambda_c[s])]
  ismin = trues(length(elems))
  for (i, w) in enumerate(elems)
    for s in stab
      if length(w * gen(W, s)) < length(w)
        ismin[i] = false
        break
      end
    end
  end
  minreps = findall(ismin)
  n = length(minreps)
  local_of = Dict{Int,Int}()
  for (li, wid) in enumerate(minreps)
    local_of[wid] = li
  end
  covers = [Tuple{Int,Int}[] for _ in 1:n]
  maxbond = 1
  npos = number_of_positive_roots(R)
  for (li, wid) in enumerate(minreps)
    lw = length(elems[wid])
    for beta_idx in 1:npos
      # Covers are taken on the left, matching the left action of the Weyl group.
      vid = _weyl_id(index, reflection(positive_root(R, beta_idx)) * elems[wid])
      ismin[vid] || continue
      if length(elems[vid]) == lw - 1
        m = abs(_left_weight_pairing(P, elems[vid], beta_idx))
        m == 0 && continue
        push!(covers[li], (local_of[vid], m))
        maxbond = lcm(maxbond, m)
      end
    end
  end
  data = LSChainData(
    elems, index, minreps, ismin, covers, local_of, copy(minreps), maxbond, Dict{Tuple{Int,Int},Vector{Int}}()
  )
  _fill_admissible!(data)
  return data
end

function _fill_admissible!(data::LSChainData)
  n = length(data.weyl_of)
  D = data.denom
  reachable = [falses(n) for _ in 1:n]
  for u in 1:n
    for k in 1:(D - 1)
      fill!(reachable[u], false)
      stack = Int[u]
      seen = falses(n)
      seen[u] = true
      while !isempty(stack)
        x = pop!(stack)
        for (y, m) in data.covers[x]
          # (k/D) * pairing is integral iff D divides k*m.
          if !seen[y] && (k * m) % D == 0
            seen[y] = true
            reachable[u][y] = true
            push!(stack, y)
          end
        end
      end
      for v in 1:n
        if reachable[u][v]
          push!(get!(data.admissible, (u, v), Int[]), k)
        end
      end
    end
  end
  return data
end

function _normalize_segments!(segs::Vector{LSPathSegment})
  k = 1
  while k < length(segs)
    if segs[k].w == segs[k + 1].w
      segs[k] = LSPathSegment(segs[k].t + segs[k + 1].t, segs[k].w)
      deleteat!(segs, k + 1)
    elseif iszero(segs[k].t)
      deleteat!(segs, k)
    else
      k += 1
    end
  end
  if !isempty(segs) && iszero(segs[end].t)
    pop!(segs)
  end
  return nothing
end

function _chain_path(P::LSPathModel, data::LSChainData, chain::Vector{Int}, breaks::Vector{Int})
  D = data.denom
  segs = LSPathSegment[]
  prev = 0
  for t in 1:length(chain)
    num = t == length(chain) ? D : breaks[t]
    push!(segs, LSPathSegment(QQ((num - prev) // D), deepcopy(data.elems[data.weyl_of[chain[t]]])))
    prev = num
  end
  _normalize_segments!(segs)
  return LSPathModelElem(P, segs)
end

function _chain_data(P::LSPathModel)
  if isnothing(P.chain_data[])
    P.chain_data[] = _build_chain_data(P)
  end
  return P.chain_data[]::LSChainData
end

function Base.iterate(P::LSPathModel)
  data = _chain_data(P)
  q = LSPathModelElem[]
  for u in 1:length(data.weyl_of)
    push!(q, _chain_path(P, data, Int[u], Int[]))
  end
  st = LSChainState(Tuple{Vector{Int},Vector{Int},Int,Int}[], q)
  for u in 1:length(data.weyl_of)
    push!(st.stack, (Int[u], Int[], 1, 1))
  end
  return iterate(P, st)
end

function _next_extension!(P::LSPathModel, st::LSChainState)
  data = _chain_data(P)
  n = length(data.weyl_of)
  while !isempty(st.stack)
    chain, breaks, vpos, kpos = st.stack[end]
    u = chain[end]
    prev = isempty(breaks) ? 0 : breaks[end]
    v = vpos
    while v <= n
      ks = get(data.admissible, (u, v), nothing)
      if !isnothing(ks)
        ki = (v == vpos) ? kpos : 1
        while ki <= length(ks)
          k = ks[ki]
          if k > prev
            newchain = copy(chain)
            push!(newchain, v)
            newbreaks = copy(breaks)
            push!(newbreaks, k)
            st.stack[end] = (chain, breaks, v, ki + 1)
            push!(st.stack, (newchain, newbreaks, 1, 1))
            push!(st.emit_queue, _chain_path(P, data, newchain, newbreaks))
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

function Base.iterate(P::LSPathModel, st::LSChainState)
  if !isempty(st.emit_queue)
    p = popfirst!(st.emit_queue)
    return p, st
  end
  while _next_extension!(P, st)
    if !isempty(st.emit_queue)
      p = popfirst!(st.emit_queue)
      return p, st
    end
  end
  return nothing
end
