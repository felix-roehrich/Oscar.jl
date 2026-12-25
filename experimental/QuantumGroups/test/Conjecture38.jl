# Conjecture 3.8 of arXiv:2611.05183, for an arbitrary highest-weight module.

QG = Oscar.QuantumGroups

# Height data of an LS path for one simple coroot.
# `x` is maximal so that H_i is non-increasing on [0, x]: the paper's "decreasing"
# includes the flat that ends at the minimum, since x^- is allowed to precede x.
# Indices point into the breakpoint arrays, which start at time 0.
function _height_profile(p::LSPathModelElem, i::Int)
  heights = PathModel.h(p, i)
  _, times = QG.ls_sequence(p)
  x = 1
  for k in 1:length(p.s)
    if heights[k + 1] > heights[k]
      break
    end
    x = k + 1
  end
  xm = x
  while xm > 1 && heights[xm - 1] == heights[x]
    xm -= 1
  end
  xp = x
  for k in x:length(p.s)
    if heights[k + 1] < heights[k]
      break
    end
    xp = k + 1
  end
  return times, heights, x, xm, xp
end

# Greatest integer rise of H_i on the first non-decreasing stretch after the
# initial non-increase. The endpoint of that stretch need not have integral
# height (Example 3.1 has rise 3/2), so t1 stops at the last integral value.
function _modified_M(p::LSPathModelElem, i::Int)
  _, heights, x, _, xp = _height_profile(p, i)
  rise = heights[xp] - heights[x]
  return Int(div(numerator(rise), denominator(rise)))
end

function _merge_path(P::LSPathModel, pieces::Vector{Tuple{QQFieldElem,WeylGroupElem}})
  segs = QG.LSPathSegment[]
  for (t, w) in pieces
    iszero(t) && continue
    if !isempty(segs) && segs[end].w == w
      segs[end] = QG.LSPathSegment(segs[end].t + t, segs[end].w)
    else
      push!(segs, QG.LSPathSegment(t, deepcopy(w)))
    end
  end
  return LSPathModelElem(P, segs)
end

# Reflect segments `first:last`. For the lowering operator the split is at the
# end of that range; for the raising operator it is at the start.
function _reflect_segments(
  p::LSPathModelElem, i::Int, first::Int, last::Int, y::QQFieldElem; at_end::Bool
)
  pieces = Tuple{QQFieldElem,WeylGroupElem}[]
  acc = zero(QQ)
  for k in 1:(first - 1)
    push!(pieces, (p.s[k].t, p.s[k].w))
    acc += p.s[k].t
  end
  if at_end
    for k in first:(last - 1)
      push!(pieces, (p.s[k].t, QG.lmul(p.s[k].w, i)))
      acc += p.s[k].t
    end
    reflected = y - acc
    kept = p.s[last].t - reflected
    if !iszero(reflected)
      push!(pieces, (reflected, QG.lmul(p.s[last].w, i)))
    end
    if !iszero(kept)
      push!(pieces, (kept, p.s[last].w))
    end
  else
    kept = y - acc
    reflected = p.s[first].t - kept
    if !iszero(kept)
      push!(pieces, (kept, p.s[first].w))
    end
    if !iszero(reflected)
      push!(pieces, (reflected, QG.lmul(p.s[first].w, i)))
    end
    for k in (first + 1):last
      push!(pieces, (p.s[k].t, QG.lmul(p.s[k].w, i)))
    end
  end
  for k in (last + 1):length(p.s)
    push!(pieces, (p.s[k].t, p.s[k].w))
  end
  return _merge_path(parent(p), pieces)
end

function _modified_f(p::LSPathModelElem, i::Int)
  times, heights, x, _, xp = _height_profile(p, i)
  gain = zero(QQ)
  y = times[x]
  last = 0
  for k in x:(xp - 1)
    dh = heights[k + 1] - heights[k]
    if dh <= 0
      break
    end
    if gain + dh <= 1
      gain += dh
      y = times[k + 1]
      last = k
      gain == 1 && break
    else
      dt = times[k + 1] - times[k]
      y = times[k] + (1 - gain) * dt / dh
      last = k
      gain = one(QQ)
      break
    end
  end
  gain == 1 || return nothing
  return _reflect_segments(p, i, x, last, y; at_end=true)
end

function _modified_e(p::LSPathModelElem, i::Int)
  times, heights, _, xm, _ = _height_profile(p, i)
  drop = zero(QQ)
  y = times[xm]
  first = 0
  for k in (xm - 1):-1:1
    dh = heights[k] - heights[k + 1]
    if dh <= 0
      break
    end
    if drop + dh <= 1
      drop += dh
      y = times[k]
      first = k
      drop == 1 && break
    else
      dt = times[k + 1] - times[k]
      y = times[k + 1] - (1 - drop) * dt / dh
      first = k
      drop = one(QQ)
      break
    end
  end
  drop == 1 || return nothing
  return _reflect_segments(p, i, first, xm - 1, y; at_end=false)
end

function _modified_f(p::LSPathModelElem, i::Int, n::Int)
  q = p
  for _ in 1:n
    q = _modified_f(q, i)
    q === nothing && return nothing
  end
  return q
end

function _modified_eps(p::LSPathModelElem, i::Int)
  diff = highest_weight(parent(p)) - PathModel.weight(p)
  bound = Int(ZZ(Oscar.coefficients(RootSpaceElem(diff))[i]))
  k = 0
  q = p
  while true
    nxt = _modified_e(q, i)
    nxt === nothing && return k
    k += 1
    k > bound && error("modified raising operator did not terminate")
    q = nxt
  end
end

function _path_geometry(p::LSPathModelElem)
  rk = rank(root_system(parent(p)))
  times = QQFieldElem[zero(QQ)]
  coords = Vector{QQFieldElem}[[zero(QQ) for _ in 1:rk]]
  acc = [zero(QQ) for _ in 1:rk]
  weyls = WeylGroupElem[]
  for seg in p.s
    ext = QG._extremal_weight(parent(p), seg.w)
    for j in 1:rk
      acc[j] += seg.t * QQ(ext[j])
    end
    push!(times, times[end] + seg.t)
    push!(coords, copy(acc))
    push!(weyls, seg.w)
  end
  return (times=times, coords=coords, weyls=weyls)
end

function _coords_at(g, t::QQFieldElem)
  for k in 1:(length(g.times) - 1)
    t0 = g.times[k]
    t1 = g.times[k + 1]
    if t <= t1 || k == length(g.times) - 1
      t == t0 && return g.coords[k]
      t == t1 && return g.coords[k + 1]
      lam = (t - t0) / (t1 - t0)
      c0 = g.coords[k]
      c1 = g.coords[k + 1]
      return [c0[j] + lam * (c1[j] - c0[j]) for j in eachindex(c0)]
    end
  end
  return g.coords[end]
end

function _support_after(g, x::QQFieldElem)
  for k in 1:(length(g.times) - 1)
    if g.times[k + 1] > x
      return g.weyls[k]
    end
  end
  error("no support after the last breakpoint")
end

function _sample_times(g, gp)
  return unique!(sort!(vcat(g.times, gp.times)))
end

# π'(t) - π(t) is a scalar multiple of α_i.
function _diff_is_simple(g, gp, t, alpha_col)
  left = _coords_at(g, t)
  right = _coords_at(gp, t)
  scale = zero(QQ)
  pivot = 0
  for j in eachindex(alpha_col)
    if !iszero(alpha_col[j])
      scale = (right[j] - left[j]) / alpha_col[j]
      pivot = j
      break
    end
  end
  pivot == 0 && return all(j -> right[j] == left[j], eachindex(left))
  for j in eachindex(alpha_col)
    if right[j] - left[j] != scale * alpha_col[j]
      return false
    end
  end
  return true
end

function _in_root_cone(Ainv::QQMatrix, fund::Vector{QQFieldElem})
  for i in 1:nrows(Ainv)
    s = zero(QQ)
    for j in 1:ncols(Ainv)
      s += Ainv[i, j] * fund[j]
    end
    s < 0 && return false
  end
  return true
end

function _agreement_time(g, gp, alpha_col)
  times = _sample_times(g, gp)
  x = times[1]
  for a in 1:(length(times) - 1)
    t0 = times[a]
    t1 = times[a + 1]
    t0 == t1 && continue
    if _diff_is_simple(g, gp, t0, alpha_col) && _diff_is_simple(g, gp, t1, alpha_col)
      x = t1
    else
      break
    end
  end
  return x
end

function _is_integral_laurent(c::QuantumFieldElem)
  iszero(c) && return true
  den = denominator(c.d)
  lc = leading_coefficient(den)
  (isone(lc) || isone(-lc)) || return false
  # `length` counts dense coefficients, so a pure power q^k has many zeros.
  for i in 0:(degree(den) - 1)
    iszero(coeff(den, i)) || return false
  end
  return true
end

function _pbw_column(v::QuantumGroupModuleElem)
  rep = QG.representative(v)
  col = Dict{Vector{Int},QuantumFieldElem}()
  z = zero(base_ring(parent(v)))
  for t in 1:length(rep)
    exp = QG.exponent_vector(rep, t)
    col[exp] = get(col, exp, z) + QG.coeff(rep, t)
  end
  return col
end

# Solve `columns * coeffs = rhs` over the coefficient field.
# `nothing` means the columns do not form a basis of a space containing `rhs`.
function _solve_basis(
  columns::Vector{Dict{Vector{Int},QuantumFieldElem}},
  rhs::Dict{Vector{Int},QuantumFieldElem},
  K::QuantumField,
)
  seen = Dict{Vector{Int},Int}()
  monoms = Vector{Vector{Int}}()
  function row_of(exp::Vector{Int})
    return get!(seen, exp) do
      push!(monoms, exp)
      return length(monoms)
    end
  end
  for col in columns
    for exp in keys(col)
      row_of(exp)
    end
  end
  for exp in keys(rhs)
    row_of(exp)
  end
  m = length(monoms)
  n = length(columns)
  A = [zero(K) for _ in 1:m, _ in 1:(n + 1)]
  for (j, col) in enumerate(columns)
    for (exp, c) in col
      A[seen[exp], j] = c
    end
  end
  for (exp, c) in rhs
    A[seen[exp], n + 1] = c
  end

  pivot_row = 1
  pivots = Int[]
  for col in 1:n
    piv = 0
    for r in pivot_row:m
      if !iszero(A[r, col])
        piv = r
        break
      end
    end
    piv == 0 && continue
    if piv != pivot_row
      for j in col:(n + 1)
        A[pivot_row, j], A[piv, j] = A[piv, j], A[pivot_row, j]
      end
    end
    pv = A[pivot_row, col]
    for j in col:(n + 1)
      A[pivot_row, j] = A[pivot_row, j] / pv
    end
    for r in 1:m
      r == pivot_row && continue
      factor = A[r, col]
      iszero(factor) && continue
      for j in col:(n + 1)
        A[r, j] = A[r, j] - factor * A[pivot_row, j]
      end
    end
    push!(pivots, col)
    pivot_row += 1
  end
  for r in pivot_row:m
    iszero(A[r, n + 1]) || return nothing
  end
  length(pivots) == n || return nothing
  coeffs = [zero(K) for _ in 1:n]
  for (r, col) in enumerate(pivots)
    coeffs[col] = A[r, n + 1]
  end
  return coeffs
end

function _divided_power(U::QuantumGroup, i::Int, n::Int)
  return QG.monomial(U, [i], [n])
end

function _record!(problems::Vector{String}, msg::String)
  if length(problems) < 20
    push!(problems, msg)
  elseif length(problems) == 20
    push!(problems, "further failures omitted")
  end
  return problems
end

# The running stage stays on one line. A finished stage keeps its own line.
function _progress(progress::Bool, msg::String; done::Bool=false)
  progress || return nothing
  print(stderr, "\r\e[2K", msg)
  if done
    println(stderr)
  else
    flush(stderr)
  end
  return nothing
end

function _finish(progress::Bool, label::String, problems::Vector{String})
  n = count(msg -> msg != "further failures omitted", problems)
  _progress(progress, "$label: done, $n failures"; done=true)
  return problems
end

"""
    test_conjecture_38(M::QuantumGroupModule; progress::Bool=true) -> Vector{String}

Check Conjecture 3.8 of arXiv:2611.05183 on every LS path of `M`.

For each path `π`, each simple index `i`, and each `n` up to the largest
`φ_i` of the crystal, expand `f_i^{(n)} G(b_π)` in the canonical basis and
test conditions (i)–(iii). The result is empty when every check holds.
With `progress = true`, the current stage is printed on one updating line.
"""
function test_conjecture_38(M::QuantumGroupModule; progress::Bool=true)
  problems = String[]
  U = quantum_group(M)
  R = root_system(U)
  rk = rank(R)
  label = string(highest_weight(M))
  P = ls_path_model(highest_weight(M))
  paths = LSPathModelElem[]
  nwt = 0
  for (wt, mult) in character(R, highest_weight(M))
    nwt += 1
    _progress(progress, "$label: enumerating weight $nwt")
    found = P(wt)
    if length(found) != mult
      _record!(problems, "path count $(length(found)) != multiplicity $mult at $wt")
    end
    append!(paths, found)
  end
  if !isempty(problems)
    return _finish(progress, label, problems)
  end
  _progress(progress, "$label: $(length(paths)) LS paths"; done=true)

  A = cartan_matrix(R)
  Ainv = Oscar.cartan_matrix_inv(R)
  alpha_col = [[QQ(A[j, i]) for j in 1:rk] for i in 1:rk]
  alpha = [WeightLatticeElem(simple_root(R, i)) for i in 1:rk]

  geoms = Dict(p => _path_geometry(p) for p in paths)
  vectors = Dict{LSPathModelElem,QuantumGroupModuleElem}()
  for (k, p) in enumerate(paths)
    _progress(progress, "$label: canonical basis $k/$(length(paths))")
    vectors[p] = canonical_basis_elem(M, p)
  end
  _progress(progress, "$label: canonical basis of $(length(paths)) paths"; done=true)
  by_weight = Dict{WeightLatticeElem,Vector{LSPathModelElem}}()
  for p in paths
    push!(get!(by_weight, PathModel.weight(p), LSPathModelElem[]), p)
  end

  nmax = zeros(Int, rk)
  rise = zeros(Int, rk)
  for p in paths
    for i in 1:rk
      nmax[i] = max(nmax[i], PathModel.phi(p, i))
      rise[i] = max(rise[i], _modified_M(p, i))
    end
  end

  npow = sum(max(nmax[i], rise[i]) for i in 1:rk)
  kpow = 0
  powers = Dict{Tuple{Int,Int},QuantumGroupElem}()
  for i in 1:rk
    for n in 1:max(nmax[i], rise[i])
      kpow += 1
      _progress(progress, "$label: divided power $kpow/$npow")
      powers[(i, n)] = _divided_power(U, i, n)
    end
  end
  if npow > 0
    _progress(progress, "$label: $npow divided powers"; done=true)
  end

  K = base_ring(M)
  columns = Dict{WeightLatticeElem,Vector{Dict{Vector{Int},QuantumFieldElem}}}()
  index_of = Dict{WeightLatticeElem,Dict{LSPathModelElem,Int}}()
  _progress(progress, "$label: weight-space matrices")
  for (wt, ps) in by_weight
    columns[wt] = [_pbw_column(vectors[p]) for p in ps]
    index_of[wt] = Dict(p => j for (j, p) in enumerate(ps))
  end

  nchecks = length(paths) * npow
  step = 0
  for (k, p) in enumerate(paths)
    gp = geoms[p]
    wt = PathModel.weight(p)
    for i in 1:rk
      cap = max(nmax[i], rise[i])
      cap == 0 && continue
      Mi = _modified_M(p, i)
      eps = Mi == 0 ? 0 : _modified_eps(p, i)
      binom = Mi == 0 ? nothing : QG.q_binomial(eps + 1, 1, U.qi[U.cvx[i]])
      for n in 1:cap
        step += 1
        _progress(
          progress,
          "$label: $step/$nchecks (path $k/$(length(paths)), i=$i, n=$n, $(length(problems)) failures)",
        )
        lhs = powers[(i, n)] * vectors[p]
        target = wt - n * alpha[i]
        ps = get(by_weight, target, LSPathModelElem[])
        rhs = _pbw_column(lhs)
        coeffs = _solve_basis(get(columns, target, typeof(rhs)[]), rhs, K)
        head = "weight $label, path $p, i=$i, n=$n"
        if isnothing(coeffs)
          _record!(problems, "$head: no canonical-basis expansion")
          length(problems) > 20 && return _finish(progress, label, problems)
          continue
        end
        rebuilt = zero(M)
        for (c, q) in zip(coeffs, ps)
          iszero(c) && continue
          rebuilt += c * vectors[q]
        end
        if rebuilt != lhs
          _record!(problems, "$head: expansion does not reproduce the vector")
          length(problems) > 20 && return _finish(progress, label, problems)
          continue
        end
        for (c, q) in zip(coeffs, ps)
          iszero(c) && continue
          if !_is_integral_laurent(c)
            _record!(problems, "$head: coefficient of $q is not in Z[q, q^{-1}]")
          end
          gq = geoms[q]
          times = _sample_times(gp, gq)
          for t in times
            here = _coords_at(gq, t)
            there = _coords_at(gp, t)
            shifted = [here[j] - there[j] + n * alpha_col[i][j] for j in 1:rk]
            if !_in_root_cone(Ainv, shifted)
              _record!(problems, "$head: condition (i) fails for $q at t=$t")
              break
            end
          end
          x = _agreement_time(gp, gq, alpha_col[i])
          if x < 1
            tau = _support_after(gp, x)
            sigma = _support_after(gq, x)
            si_tau = QG.lmul(tau, i)
            if tau < si_tau
              larger = si_tau
            elseif si_tau < tau
              larger = tau
            else
              _record!(problems, "$head: τ and s_i τ are not comparable")
              continue
            end
            if !(sigma < larger)
              _record!(problems, "$head: condition (ii) fails for $q")
            end
            at_x = _coords_at(gq, x)
            from_p = _coords_at(gp, x)
            exact = all(j -> at_x[j] - from_p[j] == -n * alpha_col[i][j], 1:rk)
            if exact && !(sigma < tau)
              _record!(problems, "$head: condition (ii) requires σ < τ for $q")
            end
          end
        end
        if n <= Mi
          modified = _modified_f(p, i, n)
          if modified === nothing
            _record!(problems, "$head: modified operator vanishes for n ≤ M=$Mi")
          elseif PathModel.weight(modified) != target || !haskey(index_of[target], modified)
            _record!(problems, "$head: modified path $modified is not in the crystal")
          else
            got = coeffs[index_of[target][modified]]
            expected = n == 1 ? binom : QG.q_binomial(eps + n, n, U.qi[U.cvx[i]])
            if got != expected
              _record!(problems, "$head: leading coefficient $got, expected $expected")
            end
          end
        end
        length(problems) > 20 && return _finish(progress, label, problems)
      end
    end
  end
  return _finish(progress, label, problems)
end

function _roundtrip_failures(P::LSPathModel)
  failures = String[]
  rk = rank(root_system(P))
  for (wt, _) in character(root_system(P), highest_weight(P))
    for p in P(wt)
      for i in 1:rk
        raised = _modified_e(p, i)
        if raised !== nothing && _modified_f(raised, i) != p
          push!(failures, "f̌ ě ≠ id at $p for i=$i")
          return failures
        end
      end
    end
  end
  return failures
end

@testset "QuantumGroups.Conjecture38" begin
  @testset "modified operators, Example 3.1" begin
    R = root_system(:A, 2)
    W = weyl_group(R)
    s1 = gen(W, 1)
    s2 = gen(W, 2)
    P = ls_path_model(R, [4, 4])
    p = P([(3//8, s2 * s1), (3//8, s1), (1//4, one(W))])
    lowered = P([
      (1//4, s1 * (s2 * s1)),
      (1//8, s2 * s1),
      (3//8, s1),
      (1//4, one(W)),
    ])
    @test _modified_f(p, 1) == lowered
    @test _modified_M(p, 1) == 1
    @test PathModel.f(p, 1) == P([(3//8, s2 * s1), (5//8, s1)])
    @test _modified_e(lowered, 1) == p
  end

  @testset "modified operators invert on $fam$rk of weight $hw" for (fam, rk, hw) in
                                                                    [
    (:A, 2, [1, 1]),
    (:A, 2, [2, 1]),
    (:A, 2, [2, 2]),
    (:B, 2, [1, 0]),
    (:B, 2, [1, 1]),
    (:G, 2, [1, 0]),
  ]
    @test _roundtrip_failures(ls_path_model(root_system(fam, rk), hw)) == String[]
  end

  @testset "conjecture 3.8 for $fam$rk of weight $hw" for (fam, rk, hw) in
                                                          [
    (:A, 1, [3]),
    (:A, 2, [1, 0]),
    (:A, 2, [1, 1]),
    (:A, 2, [2, 0]),
    (:B, 2, [1, 0]),
    (:B, 2, [0, 1]),
  ]
    U = QG.quantum_group(fam, rk)
    M = QG.quantum_group_module(U, hw)
    @test test_conjecture_38(M; progress=false) == String[]
  end

  @testset "Example 3.11" begin
    R = root_system(:A, 2)
    W = weyl_group(R)
    s1 = gen(W, 1)
    s2 = gen(W, 2)
    U = QG.quantum_group(R)
    M = QG.quantum_group_module(U, [4, 4])
    P = ls_path_model(R, [4, 4])
    v = highest_weight_vector(M)
    id = one(W)
    p = P([(1//8, s2 * s1), (1//8, s1), (3//4, id)])
    p1 = P([(1//4, s1 * s2), (3//4, id)])
    p2 = P([(1//8, s2 * s1), (3//8, s1), (1//2, id)])
    F1 = gen(U, U.cvx[1])
    @test canonical_basis_elem(M, p) == QG.monomial(U, [2, 1], [1, 1]) * v
    @test canonical_basis_elem(M, p1) == QG.monomial(U, [1, 2], [2, 1]) * v
    @test canonical_basis_elem(M, p2) == QG.monomial(U, [2, 1], [1, 2]) * v
    @test F1 * canonical_basis_elem(M, p) ==
      canonical_basis_elem(M, p1) + canonical_basis_elem(M, p2)

    p = P([(3//8, s2 * s1), (3//8, s1), (1//4, id)])
    p1 = P([(1//4, s1 * (s2 * s1)), (1//8, s2 * s1), (3//8, s1), (1//4, id)])
    @test _modified_f(p, 1) == p1
    @test _modified_eps(p, 1) == 0
    @test canonical_basis_elem(M, p) == QG.monomial(U, [2, 1], [3, 3]) * v
    @test canonical_basis_elem(M, p1) == QG.monomial(U, [2, 1, 2], [2, 4, 1]) * v
    # The second monomial is not itself a canonical basis vector.
    @test F1 * canonical_basis_elem(M, p) ==
      canonical_basis_elem(M, p1) + QG.monomial(U, [2, 1], [3, 4]) * v
  end
end
