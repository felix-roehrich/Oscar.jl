module Crystal

function e end

function e! end

function f end

function f! end

function eps end

function phi end

function weight end

end

@doc raw"""
    Crystal.e!(b::AbstractCrystalElem, i::Int) -> Union{AbstractCrystalElem,Nothing}

Apply the crystal operator $\tilde{e}_i$ to `b` in place.
Return `nothing` if $\tilde{e}_i(b) = 0$.
"""
function Crystal.e!(::AbstractCrystalElem, ::Int)
  error("not implemented")
end

@doc raw"""
    Crystal.f!(b::AbstractCrystalElem, i::Int) -> AbstractCrystalElem

Apply the crystal operator $\tilde{f}_i$ to `b` in place.
"""
function Crystal.f!(::AbstractCrystalElem, ::Int)
  error("not implemented")
end

@doc raw"""
    Crystal.eps(b::AbstractCrystalElem, i::Int) -> Int

Return $\varepsilon_i(b)$.
"""
function Crystal.eps(::AbstractCrystalElem, ::Int)
  error("not implemented")
end

@doc raw"""
    Crystal.phi(b::AbstractCrystalElem, i::Int) -> Int

Return $\varphi_i(b)$.
"""
function Crystal.phi(::AbstractCrystalElem, ::Int)
  error("not implemented")
end

@doc raw"""
    Crystal.weight(b::AbstractCrystalElem) -> WeightLatticeElem

Return the weight of `b`.
"""
function Crystal.weight(::AbstractCrystalElem)
  error("not implemented")
end

@doc raw"""
    Crystal.e(b::AbstractCrystalElem, i::Int) -> Union{AbstractCrystalElem,Nothing}

Return $\tilde{e}_i(b)$, or `nothing` if $\tilde{e}_i(b) = 0$.
"""
function Crystal.e(b::AbstractCrystalElem, i::Int)
  return Crystal.e!(deepcopy(b), i)
end

@doc raw"""
    Crystal.e(b::AbstractCrystalElem, i::Int, n::Int) -> Union{AbstractCrystalElem,Nothing}

Return $\tilde{e}_i^n(b)$.
"""
function Crystal.e(b::AbstractCrystalElem, i::Int, n::Int)
  return Crystal.e!(deepcopy(b), i, n)
end

@doc raw"""
    Crystal.e!(b::AbstractCrystalElem, i::Int, n::Int) -> Union{AbstractCrystalElem,Nothing}

Apply $\tilde{e}_i^n$ to `b` in place.
"""
function Crystal.e!(b::AbstractCrystalElem, i::Int, n::Int)
  for _ in 1:n
    Crystal.e!(b, i)
  end
  return b
end

@doc raw"""
    Crystal.e(b::AbstractCrystalElem, i::Vector{Int}, n::Vector{Int}) -> Union{AbstractCrystalElem,Nothing}

Return $\tilde{e}_{i_1}^{n_1} \cdots \tilde{e}_{i_r}^{n_r}(b)$.
"""
function Crystal.e(b::AbstractCrystalElem, i::Vector{Int}, n::Vector{Int})
  return Crystal.e!(deepcopy(b), i, n)
end

@doc raw"""
    Crystal.e!(b::AbstractCrystalElem, i::Vector{Int}, n::Vector{Int}) -> Union{AbstractCrystalElem,Nothing}

Apply $\tilde{e}_{i_1}^{n_1} \cdots \tilde{e}_{i_r}^{n_r}$ to `b` in place.
"""
function Crystal.e!(b::AbstractCrystalElem, i::Vector{Int}, n::Vector{Int})
  @req length(i) == length(n) "length mismatch"
  for l in 1:length(i)
    Crystal.e!(b, i[l], n[l])
  end
  return b
end

@doc raw"""
    Crystal.f(b::AbstractCrystalElem, i::Int) -> AbstractCrystalElem

Return $\tilde{f}_i(b)$.
"""
function Crystal.f(b::AbstractCrystalElem, i::Int)
  return Crystal.f!(deepcopy(b), i)
end

@doc raw"""
    Crystal.f(b::AbstractCrystalElem, i::Int, n::Int) -> AbstractCrystalElem

Return $\tilde{f}_i^n(b)$.
"""
function Crystal.f(b::AbstractCrystalElem, i::Int, n::Int)
  return Crystal.f!(deepcopy(b), i, n)
end

@doc raw"""
    Crystal.f!(b::AbstractCrystalElem, i::Int, n::Int) -> AbstractCrystalElem

Apply $\tilde{f}_i^n$ to `b` in place.
"""
function Crystal.f!(b::AbstractCrystalElem, i::Int, n::Int)
  for _ in 1:n
    Crystal.f!(b, i)
  end
  return b
end

@doc raw"""
    Crystal.f(b::AbstractCrystalElem, i::Vector{Int}, n::Vector{Int}) -> AbstractCrystalElem

Return $\tilde{f}_{i_1}^{n_1} \cdots \tilde{f}_{i_r}^{n_r}(b)$.
"""
function Crystal.f(b::AbstractCrystalElem, i::Vector{Int}, n::Vector{Int})
  return Crystal.f!(deepcopy(b), i, n)
end

@doc raw"""
    Crystal.f!(b::AbstractCrystalElem, i::Vector{Int}, n::Vector{Int}) -> AbstractCrystalElem

Apply $\tilde{f}_{i_1}^{n_1} \cdots \tilde{f}_{i_r}^{n_r}$ to `b` in place.
"""
function Crystal.f!(b::AbstractCrystalElem, i::Vector{Int}, n::Vector{Int})
  @req length(i) == length(n) "i and n must have same length"
  for l in 1:length(i)
    Crystal.f!(b, i[l], n[l])
  end
  return b
end
