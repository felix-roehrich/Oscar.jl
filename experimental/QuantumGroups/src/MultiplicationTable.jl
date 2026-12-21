###############################################################################
#
#   PBW multiplication table of the negative part
#
#   The F–F relations are computed from the Cartan matrix and bilinear form
#   passed to the quantum group.
#
#   Reflections use Oscar's Cartan matrix: `C[i, j] = <α_j, α_i^∨>`.
#   The rank-2 case split uses the transpose pairing `C[j, i] = <α_i, α_j^∨>`.
#   Which simple root is long is read from those entries. Powers of `q` are
#   computed from the squared lengths in the chosen bilinear form.
#
#   An expression is a linear combination of monomials in root vectors of one
#   Weyl word. A monomial is a flat list `[index, exponent, ...]`, and the
#   index is the position of that letter in the word.
#
###############################################################################

struct _Term
  mon::Vector{Int}
  cf::QuantumFieldElem
end

struct _Ctx
  q::QuantumFieldElem
  rank::Int
  C::Matrix{Int}
  Cg::Matrix{Int}
  B::Matrix{Int}
  d::Vector{Int}
  pos::Set{Vector{Int}}
  W::WeylGroup
  units::Vector{Vector{Int}}
  # Keys are vectors, so dict methods are not specialized on every word length.
  cache::Dict{Tuple{Vector{Int},Vector{Int}},Vector{_Term}}
  lencache::Dict{Vector{Int},Int}
end

const _Pow = Tuple{Vector{Int},QuantumFieldElem}
const _STRAIGHTEN_LIMIT = 1_000_000

function _make_ctx(q::QuantumFieldElem, R::RootSystem, Bmat::ZZMatrix)
  rk = rank(R)
  Cart = cartan_matrix(R)
  C = Matrix{Int}(undef, rk, rk)
  Cg = Matrix{Int}(undef, rk, rk)
  B = Matrix{Int}(undef, rk, rk)
  for i in 1:rk, j in 1:rk
    C[i, j] = Int(Cart[i, j])
    B[i, j] = Int(Bmat[i, j])
    Cg[i, j] = Int(Cart[j, i])
  end
  pos = Set{Vector{Int}}()
  for root in positive_roots(R)
    cfs = oscar_coefficients(root)
    coeffs = Vector{Int}(undef, rk)
    for i in 1:rk
      coeffs[i] = Int(cfs[i])
    end
    push!(pos, coeffs)
  end
  units = Vector{Vector{Int}}(undef, rk)
  d = Vector{Int}(undef, rk)
  for i in 1:rk
    e = zeros(Int, rk)
    e[i] = 1
    units[i] = e
    d[i] = div(B[i, i], 2)
  end
  return _Ctx(
    q,
    rk,
    C,
    Cg,
    B,
    d,
    pos,
    weyl_group(R),
    units,
    Dict{Tuple{Vector{Int},Vector{Int}},Vector{_Term}}(),
    Dict{Vector{Int},Int}(),
  )
end

_is_pos(ctx::_Ctx, c::Vector{Int}) = c in ctx.pos

function _reflect_root!(c::Vector{Int}, s::Int, C::Matrix{Int})
  pairing = 0
  @inbounds for k in eachindex(c)
    pairing += C[s, k] * c[k]
  end
  c[s] -= pairing
  return c
end

function _apply(ctx::_Ctx, c::Vector{Int}, word::Vector{Int})
  out = copy(c)
  for t in length(word):-1:1
    _reflect_root!(out, word[t], ctx.C)
  end
  return out
end

_unit(ctx::_Ctx, i::Int) = copy(ctx.units[i])

_image(ctx::_Ctx, letter::Int, word::Vector{Int}) = _apply(ctx, _unit(ctx, letter), word)

function _pair(B::Matrix{Int}, u::Vector{Int}, v::Vector{Int})
  s = 0
  @inbounds for i in eachindex(u)
    ui = u[i]
    if iszero(ui)
      continue
    end
    for j in eachindex(v)
      vj = v[j]
      if iszero(vj)
        continue
      end
      s += ui * B[i, j] * vj
    end
  end
  return s
end

function _coxlen(ctx::_Ctx, w::Vector{Int})
  hit = get(ctx.lencache, w, nothing)
  if hit !== nothing
    return hit
  end
  len = length(ctx.W(copy(w)))
  ctx.lencache[copy(w)] = len
  return len
end

function _exchange(ctx::_Ctx, w::Vector{Int}, ind::Int)
  alph = _unit(ctx, ind)
  pos = length(w)
  while pos >= 1
    _reflect_root!(alph, w[pos], ctx.C)
    if !_is_pos(ctx, alph)
      break
    end
    pos -= 1
  end
  @req pos >= 1 "Weyl exchange failed for a word that does not get shorter"
  shortened = Vector{Int}(undef, length(w) - 1)
  j = 1
  for k in eachindex(w)
    if k != pos
      shortened[j] = w[k]
      j += 1
    end
  end
  return shortened
end

function _copy_expr(expr::Vector{_Term})
  copied = Vector{_Term}(undef, length(expr))
  for i in eachindex(expr)
    t = expr[i]
    copied[i] = _Term(copy(t.mon), t.cf)
  end
  return copied
end

function _add!(expr::Vector{_Term}, mon::Vector{Int}, cf::QuantumFieldElem)
  if iszero(cf)
    return expr
  end
  for (k, t) in enumerate(expr)
    if t.mon == mon
      ncf = t.cf + cf
      if iszero(ncf)
        deleteat!(expr, k)
      else
        expr[k] = _Term(t.mon, ncf)
      end
      return expr
    end
  end
  push!(expr, _Term(mon, cf))
  return expr
end

function _append!(a::Vector{_Term}, b::Vector{_Term})
  for t in b
    _add!(a, copy(t.mon), t.cf)
  end
  return a
end

function _scale(expr::Vector{_Term}, c::QuantumFieldElem)
  out = _Term[]
  if iszero(c)
    return out
  end
  for t in expr
    ncf = t.cf * c
    if !iszero(ncf)
      push!(out, _Term(copy(t.mon), ncf))
    end
  end
  return out
end

function _stretch(mon::Vector{Int})
  out = Int[]
  for t in 1:2:length(mon) - 1
    for _ in 1:mon[t + 1]
      push!(out, mon[t])
    end
  end
  return out
end

function _compress(m::Vector{Int})
  mon = Int[]
  n = length(m)
  s = 1
  while s <= n
    ex = 1
    while s < n && m[s + 1] == m[s]
      s += 1
      ex += 1
    end
    push!(mon, m[s], ex)
    s += 1
  end
  return mon
end

function _cat(a::Vector{_Pow}, b::Vector{_Pow})
  out = _Pow[]
  for (ma, ca) in a, (mb, cb) in b
    c = ca * cb
    if !iszero(c)
      push!(out, (vcat(ma, mb), c))
    end
  end
  return out
end

function _npow(base::Vector{_Pow}, b::Int)
  if b == 1
    return base
  end
  acc = base
  for _ in 2:b
    acc = _cat(acc, base)
  end
  return acc
end

# `pair` is the out-of-order adjacent pair, before `m` is swapped into order.
function _straighten(todo::Vector{_Pow}, @nospecialize(rule))
  res = _Term[]
  steps = 0
  while !isempty(todo)
    steps += 1
    if steps > _STRAIGHTEN_LIMIT
      error("PBW straightening did not terminate")
    end
    m, cf = popfirst!(todo)
    i = 0
    for t in 1:(length(m) - 1)
      if m[t] > m[t + 1]
        i = t
        break
      end
    end
    if iszero(i)
      _add!(res, _compress(m), cf)
      continue
    end
    pair = (m[i], m[i + 1])
    m[i], m[i + 1] = m[i + 1], m[i]
    newcf, extras = rule(m, i, cf, pair)
    pushfirst!(todo, (m, newcf))
    for ex in extras
      push!(todo, ex)
    end
  end
  return res
end

function _substitute(expr::Vector{_Term}, @nospecialize(letter))
  todo = _Pow[]
  for t in expr
    acc = _Pow[([], t.cf)]
    mon = t.mon
    for s in 1:2:length(mon) - 1
      acc = _cat(acc, letter(mon[s], mon[s + 1]))
    end
    append!(todo, acc)
  end
  return todo
end

function _a2_rewrite(expr::Vector{_Term}, qa::QuantumFieldElem)
  if isempty(expr)
    return _Term[]
  end
  qinv = inv(qa)
  diff = qa - qinv
  neg = -qa
  oneq = one(qa)
  todo = _substitute(expr, function(idx, ex)
    if idx == 1
      return _Pow[(fill(3, ex), oneq)]
    elseif idx == 3
      return _Pow[(fill(1, ex), oneq)]
    elseif idx == 2
      return _npow(_Pow[([1, 3], diff), ([2], neg)], ex)
    else
      error("A2 generator index $idx is out of range")
    end
  end)
  return _straighten(todo, function(m, i, cf, pair)
    if pair == (2, 1) || pair == (3, 2)
      return cf * qinv, _Pow[]
    elseif pair == (3, 1)
      extra = vcat(m[1:(i - 1)], 2, m[(i + 2):end])
      return cf * qa, _Pow[(extra, cf * neg)]
    else
      error("unexpected A2 descent $pair")
    end
  end)
end

function _b2_rewrite_1(expr::Vector{_Term}, qs::QuantumFieldElem, ql::QuantumFieldElem)
  if isempty(expr)
    return _Term[]
  end
  oneq = one(qs)
  base2 = _Pow[
    ([3], ql),
    ([2, 4], -(qs * (ql - oneq))),
    ([1, 4, 4], qs * ql - 2 * qs + inv(qs)),
  ]
  base3 = _Pow[([2], -ql), ([1, 4], ql - inv(ql))]
  todo = _substitute(expr, function(idx, ex)
    if idx == 1
      return _Pow[(fill(4, ex), oneq)]
    elseif idx == 4
      return _Pow[(fill(1, ex), oneq)]
    elseif idx == 2
      return _npow(base2, ex)
    elseif idx == 3
      return _npow(base3, ex)
    else
      error("B2 generator index $idx is out of range")
    end
  end)
  qinvl = inv(ql)
  short = qs + inv(qs)
  return _straighten(todo, function(m, i, cf, pair)
    if pair == (2, 1) || pair == (3, 2) || pair == (4, 3)
      return cf * qinvl, _Pow[]
    elseif pair == (3, 1)
      scalar = (ql - oneq) / short
      extra = vcat(m[1:(i - 1)], [2, 2], m[(i + 2):end])
      return cf, _Pow[(extra, cf * (-scalar))]
    elseif pair == (4, 1)
      extra = vcat(m[1:(i - 1)], 2, m[(i + 2):end])
      return cf * ql, _Pow[(extra, cf * (-ql))]
    elseif pair == (4, 2)
      extra = vcat(m[1:(i - 1)], 3, m[(i + 2):end])
      return cf, _Pow[(extra, cf * (-short))]
    else
      error("unexpected B2 descent $pair")
    end
  end)
end

function _b2_rewrite_2(expr::Vector{_Term}, qs::QuantumFieldElem, ql::QuantumFieldElem)
  if isempty(expr)
    return _Term[]
  end
  oneq = one(qs)
  base2 = _Pow[([3], -ql), ([1, 4], ql - inv(ql))]
  base3 = _Pow[
    ([2], ql),
    ([1, 3], -(qs * (ql - oneq))),
    ([1, 1, 4], qs * ql - 2 * qs + inv(qs)),
  ]
  todo = _substitute(expr, function(idx, ex)
    if idx == 1
      return _Pow[(fill(4, ex), oneq)]
    elseif idx == 4
      return _Pow[(fill(1, ex), oneq)]
    elseif idx == 2
      return _npow(base2, ex)
    elseif idx == 3
      return _npow(base3, ex)
    else
      error("B2 generator index $idx is out of range")
    end
  end)
  qinvl = inv(ql)
  short = qs + inv(qs)
  return _straighten(todo, function(m, i, cf, pair)
    if pair == (2, 1) || pair == (3, 2) || pair == (4, 3)
      return cf * qinvl, _Pow[]
    elseif pair == (3, 1)
      extra = vcat(m[1:(i - 1)], 2, m[(i + 2):end])
      return cf, _Pow[(extra, cf * (-short))]
    elseif pair == (4, 1)
      extra = vcat(m[1:(i - 1)], 3, m[(i + 2):end])
      return cf * ql, _Pow[(extra, cf * (-ql))]
    elseif pair == (4, 2)
      scalar = (ql - oneq) / short
      extra = vcat(m[1:(i - 1)], [3, 3], m[(i + 2):end])
      return cf, _Pow[(extra, cf * (-scalar))]
    else
      error("unexpected B2 descent $pair")
    end
  end)
end

function _shift_indices!(mon::Vector{Int}, delta::Int)
  for t in 1:2:length(mon) - 1
    mon[t] += delta
  end
  return mon
end

function _elt_commute(expr::Vector{_Term}, k::Int)
  a = k + 1
  b = k + 2
  res = _Term[]
  for t in expr
    mon = copy(t.mon)
    s = 1
    while s < length(mon)
      idx = mon[s]
      if idx == a
        if s + 2 < length(mon) && mon[s + 2] == b
          mon[s + 1], mon[s + 3] = mon[s + 3], mon[s + 1]
        else
          mon[s] = b
        end
        break
      elseif idx == b
        mon[s] = a
        break
      end
      s += 2
    end
    _add!(res, mon, t.cf)
  end
  return res
end

function _elt_block(expr::Vector{_Term}, k::Int, width::Int, @nospecialize(rewrite))
  up = k + width
  res = _Term[]
  for t in expr
    mon = t.mon
    k1 = 0
    k2 = length(mon) + 1
    s = 1
    while s < length(mon)
      idx = mon[s]
      if iszero(k1) && idx > k && idx <= up
        k1 = s
      end
      if idx > up
        k2 = s
        break
      end
      s += 2
    end
    if iszero(k1)
      _add!(res, copy(mon), t.cf)
      continue
    end
    start = mon[1:(k1 - 1)]
    tail = Int[]
    if k2 <= length(mon)
      tail = mon[k2:end]
    end
    mid = mon[k1:(k2 - 1)]
    _shift_indices!(mid, -k)
    for r in rewrite([_Term(mid, t.cf)])
      out = vcat(start, _shift_indices!(copy(r.mon), k), tail)
      _add!(res, out, r.cf)
    end
  end
  return res
end

function _elt_move(ctx::_Ctx, expr::Vector{_Term}, move::Vector{Int})
  if isempty(expr)
    return expr
  end
  k = move[1] - 1
  if length(move) == 4
    return _elt_commute(expr, k)
  elseif length(move) == 6
    qa = ctx.q^ctx.d[move[2]]
    return _elt_block(expr, k, 3, e -> _a2_rewrite(e, qa))
  elseif length(move) == 8
    a = move[2]
    b = move[4]
    # `Cg[a, b] = -2` means `a` is the long root, so the new word starts long.
    if ctx.Cg[a, b] == -2
      return _elt_block(expr, k, 4, e -> _b2_rewrite_1(e, ctx.q^ctx.d[b], ctx.q^ctx.d[a]))
    elseif ctx.Cg[a, b] == -1
      return _elt_block(expr, k, 4, e -> _b2_rewrite_2(e, ctx.q^ctx.d[a], ctx.q^ctx.d[b]))
    else
      error("double bond has Cartan entries $(ctx.Cg[a, b]) and $(ctx.Cg[b, a])")
    end
  else
    error("elementary move of length $(length(move)) is not implemented")
  end
end

function _braids(ctx::_Ctx, w1::Vector{Int}, w2::Vector{Int})
  if w1 == w2
    return Vector{Vector{Int}}()
  end
  @req length(w1) == length(w2) "braid words have different lengths"
  n = length(w1)
  i = w1[n]
  j = w2[n]
  if i == j
    return _braids(ctx, w1[1:(n - 1)], w2[1:(n - 1)])
  end
  a = ctx.Cg[i, j]
  b = ctx.Cg[j, i]
  if a == 0
    u = _exchange(ctx, w1, j)
    push!(u, j)
    st2 = _braids(ctx, u[1:(n - 1)], w2[1:(n - 1)])
    u[n] = i
    u[n - 1] = j
    st1 = _braids(ctx, w1[1:(n - 1)], u[1:(n - 1)])
    push!(st1, Int[n - 1, i, n, j])
    append!(st1, st2)
    return st1
  elseif a == -1 && b == -1
    u = _exchange(ctx, w1, j)
    push!(u, j)
    u = _exchange(ctx, u, i)
    push!(u, i)
    st1 = _braids(ctx, w1[1:(n - 1)], u[1:(n - 1)])
    push!(st1, Int[n - 2, j, n - 1, i, n, j])
    u[n - 2] = j
    u[n - 1] = i
    u[n] = j
    append!(st1, _braids(ctx, u[1:(n - 1)], w2[1:(n - 1)]))
    return st1
  elseif a == -2 || b == -2
    u = _exchange(ctx, w1, j)
    push!(u, j)
    u = _exchange(ctx, u, i)
    push!(u, i)
    u = _exchange(ctx, u, j)
    push!(u, j)
    up = copy(u)
    up[n - 3] = j
    up[n - 2] = i
    up[n - 1] = j
    up[n] = i
    st1 = _braids(ctx, w1[1:(n - 1)], up[1:(n - 1)])
    push!(st1, Int[n - 3, i, n - 2, j, n - 1, i, n, j])
    append!(st1, _braids(ctx, u[1:(n - 1)], w2[1:(n - 1)]))
    return st1
  elseif a == -3 || b == -3
    u = _exchange(ctx, w1, j)
    push!(u, j)
    u = _exchange(ctx, u, i)
    push!(u, i)
    u = _exchange(ctx, u, j)
    push!(u, j)
    u = _exchange(ctx, u, i)
    push!(u, i)
    u = _exchange(ctx, u, j)
    push!(u, j)
    up = copy(u)
    up[n - 5] = j
    up[n - 4] = i
    up[n - 3] = j
    up[n - 2] = i
    up[n - 1] = j
    up[n] = i
    st1 = _braids(ctx, w1[1:(n - 1)], up[1:(n - 1)])
    push!(st1, Int[n - 5, i, n - 4, j, n - 3, i, n - 2, j, n - 1, i, n, j])
    append!(st1, _braids(ctx, u[1:(n - 1)], w2[1:(n - 1)]))
    return st1
  else
    error("unsupported braid with Cartan entries $a, $b")
  end
end

function _move_it(ctx::_Ctx, expr::Vector{_Term}, w1::Vector{Int}, w2::Vector{Int})
  if w1 == w2
    return expr
  end
  for move in _braids(ctx, w1, w2)
    expr = _elt_move(ctx, expr, move)
  end
  return expr
end

# `q1*expr*T_x(E_j) - q2*T_x(E_j)*expr`, straightened on the word `x` followed by `j`.
function _collect(
  ctx::_Ctx,
  expr::Vector{_Term},
  j::Int,
  x::Vector{Int},
  q1::QuantumFieldElem,
  q2::QuantumFieldElem,
)
  if isempty(expr)
    return _Term[]
  end
  k = length(x) + 1
  v = copy(x)
  push!(v, j)
  todo = _Pow[]
  for t in expr
    left = _stretch(t.mon)
    push!(left, k)
    c1 = t.cf * q1
    if !iszero(c1)
      push!(todo, (left, c1))
    end
    right = Int[k]
    append!(right, _stretch(t.mon))
    c2 = -(t.cf * q2)
    if !iszero(c2)
      push!(todo, (right, c2))
    end
  end
  return _straighten(todo, function(m, i, cf, pair)
    left = pair[1]
    right = pair[2]
    u1 = v[1:(right - 1)]
    u2 = v[right:(left - 1)]
    rel = _com_rel(ctx, u1, u2, v[left], v[right])
    r1 = _apply(ctx, _unit(ctx, v[left]), u2)
    expo = -_pair(ctx.B, r1, _unit(ctx, v[right]))
    start = m[1:(i - 1)]
    tail = m[(i + 2):end]
    extras = _Pow[]
    for term in rel
      mon = vcat(start, _stretch(term.mon), tail)
      c = cf * term.cf
      if !iszero(c)
        push!(extras, (mon, c))
      end
    end
    return cf * ctx.q^expo, extras
  end)
end

function _a2_branch(ctx::_Ctx, u::Vector{Int}, i::Int, j::Int, m::Int)
  qa = ctx.q^ctx.d[j]
  v = copy(u)
  push!(v, j)
  q0 = -one(ctx.q)
  if _coxlen(ctx, v) > length(u)
    sigma = _com_rel(ctx, Int[], u, j, m)
    omega = _com_rel(ctx, Int[], u, i, m)
    rt2 = _image(ctx, i, u)
    rt2[m] += 1
    ip = _pair(ctx.B, _image(ctx, j, u), rt2)
    rel = _collect(ctx, omega, j, u, -(ctx.q^(-ip)), q0)
    rel = _scale(rel, -inv(qa))
    ip = _pair(ctx.B, _unit(ctx, m), _image(ctx, i, u))
    return _append!(rel, _collect(ctx, sigma, i, u, -(inv(qa) * ctx.q^(-ip)), q0))
  end
  v = _exchange(ctx, u, j)
  if isempty(v) || v[1] != u[1]
    return [_Term([length(u) + 1, 1], -qa)]
  end
  rel = _com_rel(ctx, Int[], v, i, m)
  push!(v, j)
  return _move_it(ctx, rel, v, u)
end

function _b2_short_long_extended(
  ctx::_Ctx, u::Vector{Int}, i::Int, j::Int, m::Int, qs::QuantumFieldElem, ql::QuantumFieldElem
)
  sigma = _com_rel(ctx, Int[], u, j, m)
  omega = _com_rel(ctx, Int[], u, i, m)
  rt2 = _image(ctx, i, u)
  rt2[m] += 1
  ip = _pair(ctx.B, _image(ctx, j, u), rt2)
  q0 = -one(ctx.q)
  omp = _collect(ctx, omega, j, u, -(ctx.q^(-ip)), q0)
  pi = _scale(omp, -inv(ql))
  ip = _pair(ctx.B, _unit(ctx, m), _image(ctx, i, u))
  pi = _append!(pi, _collect(ctx, sigma, i, u, -(inv(ql) * ctx.q^(-ip)), q0))
  U = _collect(ctx, pi, i, u, -(ctx.q^(-ip)), q0)
  V = _collect(ctx, omp, i, u, -(inv(ql)^2 * ctx.q^(-ip)), q0)
  omp = _collect(ctx, omega, i, u, -(inv(ql) * ctx.q^(-ip)), q0)
  ip = _pair(ctx.B, _unit(ctx, m), _image(ctx, j, u))
  omp = _collect(ctx, omp, j, u, -(ql^2 * ctx.q^(-ip)), q0)
  rel = _scale(omp, inv(ql))
  rel = _append!(rel, U)
  rel = _append!(rel, _scale(V, -one(ctx.q)))
  return _scale(rel, inv(qs + inv(qs)))
end

function _b2_distressed(
  ctx::_Ctx, u::Vector{Int}, v::Vector{Int}, i::Int, j::Int, m::Int, qs::QuantumFieldElem, ql::QuantumFieldElem
)
  omega = _move_it(ctx, _com_rel(ctx, Int[], u, i, m), u, vcat(v, j))
  pi = _Term[]
  ip = _pair(ctx.B, _unit(ctx, m), _image(ctx, i, v))
  q0 = -one(ctx.q)
  va = vcat(v, j)
  for term in omega
    mon = term.mon
    if length(mon) < 2 || mon[end - 1] != length(va)
      omp = _collect(ctx, [_Term(mon, -term.cf)], i, v, -(ctx.q^(-ip)), q0)
      _append!(pi, _move_it(ctx, omp, va, u))
    else
      mon1 = mon[1:(end - 2)]
      cf = -term.cf
      s = mon[end]
      expo = -ip + s * ctx.B[i, j]
      omp = _collect(ctx, [_Term(copy(mon1), cf)], i, v, -(ctx.q^expo), q0)
      cf *= ctx.q^expo
      for t in omp
        append!(t.mon, length(va), s)
      end
      _append!(pi, _move_it(ctx, omp, va, u))
      cf1 = ql^s
      for tpow in 1:(s - 1)
        cf1 += ql^(s - 2 * tpow)
      end
      if s > 1
        append!(mon1, length(va), s - 1)
      end
      ome2 = _move_it(ctx, [_Term(mon1, -(cf * cf1))], va, u)
      for t in ome2
        append!(t.mon, length(u) + 1, 1)
      end
      _append!(pi, ome2)
    end
  end
  sigma = _move_it(ctx, _com_rel(ctx, Int[], v, i, m), va, u)
  ip = _pair(ctx.B, _unit(ctx, m), _image(ctx, i, u))
  rel = _append!(pi, _collect(ctx, sigma, i, u, -(ctx.q^(-ip)), q0))
  return _scale(rel, inv(qs + inv(qs)))
end

function _b2_short_long_reduced(
  ctx::_Ctx, u::Vector{Int}, i::Int, j::Int, m::Int, qs::QuantumFieldElem, ql::QuantumFieldElem
)
  v = _exchange(ctx, u, j)
  if isempty(v) || v[1] != u[1]
    scalar = -((ql - one(ctx.q)) / (qs + inv(qs)))
    return [_Term([length(u) + 1, 2], scalar)]
  end
  x = vcat(v, i)
  if _coxlen(ctx, x) > length(v)
    return _b2_distressed(ctx, u, v, i, j, m, qs, ql)
  end
  x = _exchange(ctx, v, i)
  if isempty(x) || x[1] != v[1]
    return [_Term([length(u) + 1, 1], -ql)]
  end
  rel = _com_rel(ctx, Int[], x, j, m)
  push!(x, i, j)
  return _move_it(ctx, rel, x, u)
end

function _b2_long_short(
  ctx::_Ctx, u::Vector{Int}, i::Int, j::Int, m::Int, qs::QuantumFieldElem, ql::QuantumFieldElem
)
  v = vcat(u, j)
  q0 = -one(ctx.q)
  if _coxlen(ctx, v) > length(u)
    sigma = _com_rel(ctx, Int[], u, j, m)
    omega = _com_rel(ctx, Int[], u, i, m)
    ip = _pair(ctx.B, _image(ctx, j, u), _unit(ctx, m))
    rel = _collect(ctx, omega, j, u, -(ql * ctx.q^(-ip)), q0)
    rel = _scale(rel, -inv(ql))
    ip = _pair(ctx.B, _unit(ctx, m), _image(ctx, i, u))
    return _append!(rel, _collect(ctx, sigma, i, u, -(inv(ql) * ctx.q^(-ip)), q0))
  end
  v = _exchange(ctx, u, j)
  if isempty(v) || v[1] != u[1]
    return [_Term([length(u) + 1, 1], -(qs + inv(qs)))]
  end
  x = vcat(v, i)
  if _coxlen(ctx, x) > length(v)
    sigma = _com_rel(ctx, Int[], v, i, m)
    omega = _com_rel(ctx, Int[], v, j, m)
    ip = _pair(ctx.B, _unit(ctx, m), _image(ctx, i, v))
    rel = _collect(ctx, omega, i, v, -(ql * ctx.q^(-ip)), q0)
    rel = _scale(rel, -inv(ql))
    ip = _pair(ctx.B, _unit(ctx, m), _image(ctx, j, v))
    rel = _append!(rel, _collect(ctx, sigma, j, v, -(inv(ql) * ctx.q^(-ip)), q0))
    return _move_it(ctx, rel, vcat(v, j), u)
  end
  x = _exchange(ctx, v, i)
  if isempty(x) || x[1] != v[1]
    rel = [_Term([length(v) + 1, 1], -ql)]
    return _move_it(ctx, rel, vcat(v, j), u)
  end
  rel = _com_rel(ctx, Int[], x, j, m)
  push!(x, i, j)
  return _move_it(ctx, rel, x, u)
end

function _g2_branch(ctx::_Ctx, u::Vector{Int}, i::Int, j::Int, m::Int, wp::Vector{Int})
  if m != i && m != j
    return _Term[]
  end
  xg = Int[]
  for letter in u
    if letter == i || letter == j
      push!(xg, letter)
    end
  end
  push!(xg, i)
  if ctx.Cg[j, i] == -3
    short, long = i, j
    case1 = xg[1] == i
  else
    short, long = j, i
    case1 = xg[1] == j
  end
  qs = ctx.q^ctx.d[short]
  ql = ctx.q^ctx.d[long]
  len = length(xg)
  oneq = one(ctx.q)
  if len == 1
    rel = _Term[]
  elseif case1 && len == 2
    rel = [_Term([2, 1], -(qs + inv(qs) + inv(ql)))]
  elseif case1 && len == 3
    rel = [_Term([3, 2], oneq - qs^2)]
  elseif case1 && len == 4
    rel = [_Term([3, 1], -(oneq + qs^2))]
  elseif case1 && len == 5
    rel = [_Term([5, 1], -ql)]
  elseif !case1 && len == 2
    rel = [_Term([2, 3], -((oneq - 2 * qs^2 + qs^4) / (oneq + qs^2 + qs^4)))]
  elseif !case1 && len == 3
    rel = [_Term([2, 2], oneq - qs^2)]
  elseif !case1 && len == 4
    rel = [
      _Term([2, 1, 4, 1], qs^2 - qs^4),
      _Term([3, 1], qs^4 + qs^2 - oneq),
    ]
  elseif !case1 && len == 5
    rel = [_Term([2, 1], -ql)]
  else
    error("unexpected rank-2 word of length $len")
  end
  x = copy(xg)
  for letter in u
    if letter != i && letter != j
      push!(x, letter)
    end
  end
  return _move_it(ctx, rel, x, wp)
end

function _com_rel(ctx::_Ctx, w::Vector{Int}, wp::Vector{Int}, j::Int, m::Int)
  wd1 = copy(w)
  append!(wd1, wp)
  push!(wd1, j)
  wd2 = copy(w)
  push!(wd2, m)
  key = (wd1, wd2)
  hit = get(ctx.cache, key, nothing)
  if hit !== nothing
    return _copy_expr(hit)
  end
  if !isempty(w)
    rel = _com_rel(ctx, Int[], wp, j, m)
    shift = length(w)
    for t in rel
      mon = t.mon
      for s in 1:2:length(mon) - 1
        mon[s] += shift
      end
    end
  elseif length(wp) <= 1
    rel = _Term[]
  else
    i = wp[end]
    u = wp[1:(end - 1)]
    a = ctx.Cg[i, j]
    b = ctx.Cg[j, i]
    if a == 0
      rel = _com_rel(ctx, Int[], u, j, m)
    elseif a == -1 && b == -1
      rel = _a2_branch(ctx, u, i, j, m)
    elseif a == -1 && b == -2
      qs = ctx.q^ctx.d[i]
      ql = ctx.q^ctx.d[j]
      v = vcat(u, j)
      if _coxlen(ctx, v) > length(u)
        rel = _b2_short_long_extended(ctx, u, i, j, m, qs, ql)
      else
        rel = _b2_short_long_reduced(ctx, u, i, j, m, qs, ql)
      end
    elseif a == -2 && b == -1
      rel = _b2_long_short(ctx, u, i, j, m, ctx.q^ctx.d[j], ctx.q^ctx.d[i])
    elseif a == -3 || b == -3
      rel = _g2_branch(ctx, u, i, j, m, wp)
    else
      error("Cartan entries a_$i$j = $a and a_$j$i = $b are not covered")
    end
  end
  ctx.cache[key] = _copy_expr(rel)
  return rel
end

function _convex_roots(w0::Vector{Int}, C::Matrix{Int})
  rk = size(C, 1)
  rts = Vector{Vector{Int}}(undef, length(w0))
  for i in eachindex(w0)
    c = zeros(Int, rk)
    c[w0[i]] = 1
    for t in (i - 1):-1:1
      _reflect_root!(c, w0[t], C)
    end
    rts[i] = c
  end
  return rts
end

function _f_coefficients(ctx::_Ctx, rts::Vector{Vector{Int}}, w0::Vector{Int})
  oneq = one(ctx.q)
  cfs = Vector{QuantumFieldElem}(undef, length(w0))
  for i in eachindex(w0)
    c = oneq
    root = rts[i]
    s = w0[i]
    for j in 1:ctx.rank
      aj = root[j]
      if j == s
        aj -= 1
      end
      if iszero(aj)
        continue
      end
      pow = ctx.q^(-ctx.d[j] * aj)
      if isodd(aj)
        c *= -pow
      else
        c *= pow
      end
    end
    cfs[i] = c
  end
  return cfs
end

function _e_tab(ctx::_Ctx, w0::Vector{Int})
  etab = Tuple{Int,Int,Vector{_Term}}[]
  n = length(w0)
  for i in 0:(n - 1), j in (i + 1):(n - 1)
    prefix = Int[]
    if i != 0
      prefix = w0[1:i]
    end
    rel = _com_rel(ctx, prefix, w0[(i + 1):j], w0[j + 1], w0[i + 1])
    push!(etab, (j + 1, i + 1, rel))
  end
  return etab
end

function _f_transform(etab, cfs::Vector{QuantumFieldElem})
  out = Tuple{Int,Int,Vector{_Term}}[]
  for (p, r, sigma) in etab
    scale = inv(cfs[p] * cfs[r])
    rel = _Term[]
    for t in sigma
      c = scale
      mon = t.mon
      for s in 1:2:length(mon) - 1
        c *= cfs[mon[s]]^mon[s + 1]
      end
      _add!(rel, copy(mon), t.cf * c)
    end
    push!(out, (p, r, rel))
  end
  return out
end

function _negative_pbw_relations(
  q::QuantumFieldElem,
  R::RootSystem,
  Bmat::ZZMatrix,
  w0::Vector{Int},
)
  ctx = _make_ctx(q, R, Bmat)
  rts = _convex_roots(w0, ctx.C)
  for root in rts
    @req _is_pos(ctx, root) "reduced word does not give a positive convex root"
  end
  ftab = _f_transform(_e_tab(ctx, w0), _f_coefficients(ctx, rts, w0))
  n = length(w0)
  rels = Matrix{PBWPoly{QuantumFieldElem}}(undef, n, n)
  qi = Vector{QuantumFieldElem}(undef, n)
  for i in 1:n
    qi[i] = q^div(_pair(ctx.B, rts[i], rts[i]), 2)
  end
  oneq = one(q)
  for r in 1:(n - 1), p in (r + 1):n
    rel = PBWPoly{QuantumFieldElem}()
    dot = _pair(ctx.B, rts[p], rts[r])
    factor = q^(-dot)
    if iszero(dot)
      factor = oneq
    end
    exp = zeros(Int, n)
    exp[r] = 1
    exp[p] = 1
    add_monomial!(rel, exp, factor)
    rels[r, p] = rel
  end
  for (p, r, sigma) in ftab
    for term in sigma
      fac = oneq
      exp = zeros(Int, n)
      has_factor = false
      mon = term.mon
      for s in 1:2:length(mon) - 1
        idx = mon[s]
        ex = mon[s + 1]
        if !iszero(ex)
          exp[idx] += ex
          has_factor = true
        end
        if ex > 1
          fac *= q_factorial(ex, qi[idx]) / q_factorial(ex, q)
        end
      end
      if !has_factor
        continue
      end
      add_monomial!(rels[r, p], exp, term.cf * fac)
    end
  end
  return rels
end
