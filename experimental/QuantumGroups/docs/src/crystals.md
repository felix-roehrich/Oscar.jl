# Crystals

A Kashiwara crystal is a set $B$ together with maps
```math
\begin{aligned}
  \tilde{e}_i, \tilde{f}_i &\colon B \to B \cup \{0\}, \\
  \varepsilon_i, \varphi_i &\colon B \to \mathbb{Z}, \\
  \operatorname{wt} &\colon B \to P.
\end{aligned}
```
OSCAR realises this through `AbstractCrystal` and `AbstractCrystalElem`.

```@docs
Crystal.e(::AbstractCrystalElem, ::Int)
Crystal.f(::AbstractCrystalElem, ::Int)
Crystal.eps(::AbstractCrystalElem, ::Int)
Crystal.phi(::AbstractCrystalElem, ::Int)
Crystal.weight(::AbstractCrystalElem)
```

In-place and iterated variants are also provided.

```@docs
Crystal.e!(::AbstractCrystalElem, ::Int)
Crystal.e(::AbstractCrystalElem, ::Int, ::Int)
Crystal.e!(::AbstractCrystalElem, ::Int, ::Int)
Crystal.e(::AbstractCrystalElem, ::Vector{Int}, ::Vector{Int})
Crystal.e!(::AbstractCrystalElem, ::Vector{Int}, ::Vector{Int})
Crystal.f!(::AbstractCrystalElem, ::Int)
Crystal.f(::AbstractCrystalElem, ::Int, ::Int)
Crystal.f!(::AbstractCrystalElem, ::Int, ::Int)
Crystal.f(::AbstractCrystalElem, ::Vector{Int}, ::Vector{Int})
Crystal.f!(::AbstractCrystalElem, ::Vector{Int}, ::Vector{Int})
```

# Lakshmibai–Seshadri paths

The LS path model of a dominant weight is a crystal isomorphic to the crystal
of the corresponding irreducible highest weight module.

```@docs
ls_path_model(::WeightLatticeElem)
dominant_path(::AbstractPathModel)
highest_weight(::AbstractPathModel)
is_dominant(::AbstractPathModelElem)
adapted_string(::AbstractPathModelElem, ::Vector{Int})
ls_sequence(::LSPathModelElem)
ls_string(::LSPathModelElem, ::Vector{Int})
```

# Lusztig data

Lusztig data parametrize the crystal $B(\infty)$. Changing the reduced word applies
the piecewise-linear transition maps coming from the braid relations.

```@docs
lusztig_datum(::RootSystem, ::Vector{<:Integer})
adapted_string(::LusztigDatum)
lusztig_datum(::LSPathModelElem, ::Vector{<:Integer})
```
