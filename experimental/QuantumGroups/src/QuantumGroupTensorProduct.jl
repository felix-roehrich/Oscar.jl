###############################################################################
#
#   Negative part of a quantum group
#
###############################################################################

function _positive_root_of_generator(U::NegQuantumGroup, i::Int)
  R = root_system(U)
  for beta in 1:number_of_positive_roots(R)
    if U.cvx[beta] == i
      cfs = oscar_coefficients(positive_root(R, beta))
      return Int[Int(cfs[k]) for k in 1:length(cfs)]
    end
  end
  error("PBW generator index out of range")
end

function _generator_root_table(U::NegQuantumGroup)
  n = number_of_generators(U)
  roots = Vector{Vector{Int}}(undef, n)
  for i in 1:n
    roots[i] = _positive_root_of_generator(U, i)
  end
  return roots
end

function _bilinear_pair(B::ZZMatrix, u::Vector{Int}, v::Vector{Int})
  s = 0
  for i in eachindex(u)
    ui = u[i]
    iszero(ui) && continue
    for j in eachindex(v)
      vj = v[j]
      iszero(vj) && continue
      s += ui * Int(B[i, j]) * vj
    end
  end
  return s
end

function _kashiwara_exchange(U::NegQuantumGroup, V::NegQuantumGroup)
  @req cartan_matrix(root_system(U)) == cartan_matrix(root_system(V)) "root systems must agree"
  @req coefficient_ring(U) === coefficient_ring(V) "coefficient rings must agree"
  @req U.bilinear_form == V.bilinear_form "bilinear forms must agree"
  q = gen(coefficient_ring(U))
  ru = _generator_root_table(U)
  rv = _generator_root_table(V)
  # Weights of the negative part lie in `Q_-`: the PBW generator for the
  # positive root `beta` has weight `-beta`. The pairing of two such weights is
  # the pairing of the positive roots. Kashiwara's convention is
  # `(a (x) b) * (x (x) y) = q^{-(wt b, wt x)} ax (x) by`, so the generator of
  # the second factor indexed by column `j` and the generator of the first
  # factor indexed by row `i` quasi-commute with scalar `q^{-(beta_j, beta_i)}`.
  E = Matrix{QuantumFieldElem}(undef, length(ru), length(rv))
  for i in eachindex(ru), j in eachindex(rv)
    E[i, j] = q^(-_bilinear_pair(U.bilinear_form, rv[j], ru[i]))
  end
  return E
end

@doc raw"""
    tensor_product(U::NegQuantumGroup...) -> PBWAlgebraTensorProduct

Return the tensor product of the negative parts of the quantum groups `U`,
as a tensor product of their PBW algebras.

The multiplication is the one compatible with Kashiwara's comultiplication
``\Delta(f_i) = f_i \otimes t_i^{-1} + 1 \otimes f_i``. For homogeneous
elements it is

```
(a \otimes b) * (x \otimes y) = q^{-(\mathrm{wt}(b), \mathrm{wt}(x))} ax \otimes by.
```

See M. Kashiwara, *On crystal bases of the `Q`-analogue of universal
enveloping algebras*, Duke Math. J. 63 (1991), (1.4.2), for the
comultiplication, and Y. Kimura, *Quantum unipotent subgroup and dual
canonical basis*, Kyoto J. Math. 52 (2012), section 2.1.10, for this form of
the twisted product. The same product, written with Lusztig's positive
grading, is in G. Lusztig, *Introduction to Quantum Groups*, section 1.2.2.
"""
function tensor_product(U::NegQuantumGroup, Vs::NegQuantumGroup...)
  factors = NegQuantumGroup[U, Vs...]
  algs = PBWAlgebra{QuantumFieldElem}[V.algebra for V in factors]
  n = length(factors)
  if n == 1
    return tensor_product(algs[1])
  end
  mats = Matrix{QuantumFieldElem}[]
  for a in 1:(n - 1)
    for b in (a + 1):n
      push!(mats, _kashiwara_exchange(factors[a], factors[b]))
    end
  end
  if n == 2
    return tensor_product(algs[1], algs[2]; exchange=mats[1])
  end
  return tensor_product(algs...; exchange=mats)
end

function (Tprod::PBWAlgebraTensorProduct{QuantumFieldElem})(xs::NegNegQuantumGroupElem...)
  return Tprod([x.elem for x in xs]...)
end
