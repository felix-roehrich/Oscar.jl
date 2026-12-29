# Image of a quantum field element in GAP, with `q` mapped to `v`.
function _to_gap(c::QuantumFieldElem, v)
  ev(f) = sum((GAP.Obj(coeff(f, k)) * v^k for k in 0:degree(f)); init=GAP.Globals.Zero(v))
  return ev(numerator(c.d)) / ev(denominator(c.d))
end

# Image of an element of a quantum group in the QuaGroup algebra with generators `g`.
function _to_gap(x::QuantumGroupElem, g, v)
  z = GAP.Globals.Zero(g[1])
  for t in 1:length(x)
    m = GAP.Globals.One(g[1])
    for (j, e) in enumerate(exponent_vector(x, t))
      e != 0 && (m = m * g[j]^e)
    end
    z = z + _to_gap(coeff(x.elem, t), v) * m
  end
  return z
end

_is_associative(G) = all((a * b) * c == a * (b * c) for a in G, b in G, c in G)

@testset "QuantumGroups.QuantumGroup" begin
  QG = Oscar.QuantumGroups

  @testset "Loaded after PBWAlgebras" begin
    pkgs = Oscar.exppkgs
    @test findfirst(==("PBWAlgebras"), pkgs) < findfirst(==("QuantumGroups"), pkgs)
  end

  @testset "root system constructor" begin
    R = root_system(:B, 2)
    N = neg_quantum_group(R)
    @test root_system(N) === R
    @test ngens(N) == number_of_positive_roots(R)
    QF, q = quantum_field()
    M = neg_quantum_group(QF, R)
    @test coefficient_ring(M) === QF
    @test gen(coefficient_ring(M)) == q

    U = quantum_group(R)
    @test root_system(U) === R
    @test ngens(U) == 2 * number_of_positive_roots(R) + 2 * rank(R)
    V = quantum_group(M)
    @test coefficient_ring(V) === QF
    @test negative_part(V) === M
    @test coefficient_ring(quantum_group(QF, R)) === QF
    @test coefficient_ring(quantum_group(QF, :B, 2)) === QF
  end

  @testset "Conformance Tests" begin
    AbstractAlgebra.ConformanceTests.test_NCRing_interface(neg_quantum_group(:A, 2))
    AbstractAlgebra.ConformanceTests.test_NCRing_interface(quantum_group(:A, 2))
  end

  @testset "copy" begin
    # Generic powering and callers need copy on algebra elements.
    N = neg_quantum_group(:A, 1)
    U = quantum_group(N)
    @test copy(gen(N, 1)) == gen(N, 1)
    @test copy(gen(N, 1)) !== gen(N, 1)
    @test copy(gen(U, 1)) == gen(U, 1)
    @test copy(gen(U, 1)) !== gen(U, 1)
    bar = QG.bar_automorphism(U)
    @test bar(gen(U, 1)) == gen(U, 1)
  end

  @testset "negative_chevalley_gens" begin
    for (fam, rk) in [(:A, 5), (:B, 3), (:C, 3), (:D, 4), (:G, 2)]
      U = QG.neg_quantum_group(fam, rk)
      R = root_system(U)
      F = QG.negative_chevalley_gens(U)
      @test length(F) == rank(R)
      for i in 1:rank(R)
        @test QG.is_gen_with_index(F[i]) == (true, U.cvx[i])
      end
    end
  end

  @testset "bar_automorphism" begin
    for (fam, rk) in [(:A, 5), (:B, 3), (:C, 3), (:D, 4), (:G, 2)]
      U = QG.neg_quantum_group(fam, rk)
      bar = QG.bar_automorphism(U)
      for g in gens(U)
        @test bar(bar(g)) == g
      end
      for g in QG.negative_chevalley_gens(U)
        @test bar(g) == g
      end
    end
  end

  @testset "canonical_basis_elem" begin
    for (fam, rk) in [(:A, 5), (:B, 3), (:C, 3), (:D, 4), (:G, 2)]
      U = QG.neg_quantum_group(fam, rk)
      bar = QG.bar_automorphism(U)

      for _ in 1:5
        empty!(U.canonical_basis)
        b = zeros(Int, ngens(U))
        for _ in 1:2
          b[rand(1:ngens(U))] = rand(0:2)
        end
        elem = QG.canonical_basis_elem(U, b)
        @test bar(elem) == elem
        @test exponent_vector(elem, length(elem)) == b
        @test coeff(elem, length(elem)) == one(coefficient_ring(U))

        for i in 1:(length(elem) - 1)
          cf = coeff(elem, i).d
          k = 0
          while iszero(coeff(numerator(cf), k))
            k += 1
          end
          @test k > degree(denominator(cf))
          @test is_monomial(denominator(cf))
        end
      end
    end

    # Larger exponents make the divided-power conversion divide by nontrivial q-factorials.
    U = QG.neg_quantum_group(:A, 2)
    empty!(U.canonical_basis)
    elem = QG.canonical_basis_elem(U, [0, 6, 0])
    @test QG.bar_automorphism(U)(elem) == elem
    @test coeff(elem, length(elem)) == one(coefficient_ring(U))
    @test length(elem) == 7
  end

  @testset "canonical_basis_expansion" begin
    for (fam, rk) in [(:A, 5), (:B, 3), (:C, 3), (:D, 4), (:G, 2)]
      U = QG.neg_quantum_group(fam, rk)
      for _ in 1:5
        empty!(U.canonical_basis)
        b = zeros(Int, ngens(U))
        for _ in 1:2
          b[rand(1:ngens(U))] = rand(0:2)
        end
        F = QG.pbw_monomial(U, b)
        exp = QG.canonical_basis_expansion(F)
        @test first(exp) == (one(coefficient_ring(U)), b)
        @test F == sum(c * QG.canonical_basis_elem(U, b) for (c, b) in exp)
      end

      for _ in 1:5
        empty!(U.canonical_basis)
        b = zeros(Int, ngens(U))
        for _ in 1:2
          b[rand(1:ngens(U))] = rand(0:2)
        end
        elem = QG.canonical_basis_elem(U, b)
        exp = QG.canonical_basis_expansion(elem)
        @test only(exp) == (one(coefficient_ring(U)), b)
      end
    end

    U = QG.neg_quantum_group(:A, 4)
    q = gen(coefficient_ring(U))

    f = monomial(U, [1, 2, 3, 4, 1, 2, 3, 4], [4, 3, 2, 1, 1, 2, 3, 4])
    exp = QG.canonical_basis_expansion(f)
    @test length(exp) == 12
    @test exp[1] == (one(q), [4, 1, 2, 0, 2, 2, 0, 0, 1, 4])
    @test exp[2] == ((q^2 + 1)//q, [4, 1, 2, 0, 2, 3, 0, 0, 0, 5])
    @test exp[3] == ((q^6 + 2 * q^4 + 2 * q^2 + 1)//q^3, [4, 1, 3, 0, 1, 3, 0, 0, 1, 4])
    @test exp[10] == (
      (q^14 + 4 * q^12 + 8 * q^10 + 11 * q^8 + 11 * q^6 + 8 * q^4 + 4 * q^2 + 1)//q^7,
      [5, 0, 4, 0, 1, 4, 0, 0, 0, 5],
    )
    @test exp[11] == (
      (q^14 + 3 * q^12 + 6 * q^10 + 8 * q^8 + 8 * q^6 + 6 * q^4 + 3 * q^2 + 1)//q^7,
      [5, 0, 5, 0, 0, 4, 0, 0, 1, 4],
    )
    @test exp[12] == (
      (
        q^20 + 4 * q^18 + 9 * q^16 + 15 * q^14 + 20 * q^12 + 22 * q^10 + 20 * q^8 +
        15 * q^6 + 9 * q^4 + 4 * q^2 + 1
      )//q^10,
      [5, 0, 5, 0, 0, 5, 0, 0, 0, 5],
    )

    U = QG.neg_quantum_group(:G, 2)
    q = gen(coefficient_ring(U))

    f = monomial(U, [1, 2, 1, 2, 1], [1, 1, 2, 1, 1])
    exp = QG.canonical_basis_expansion(f)
    @test length(exp) == 2
    @test exp[1] == (one(q), [1, 0, 1, 0, 1, 0])
    @test exp[2] == (one(q), [2, 0, 0, 0, 2, 0])
  end

  @testset "canonical basis vector of an LS path" begin
    R = root_system(:A, 2)
    U = QG.neg_quantum_group(R; w0=[1, 2, 1])
    M = QG.quantum_group_module(quantum_group(U), [1, 1])
    P = ls_path_model(R, [1, 1])
    p0 = dominant_path(P)
    v = QG.highest_weight_vector(M)
    F = QG.negative_chevalley_gens(U)
    @test parent(canonical_basis_elem(M, p0)) === M
    @test canonical_basis_elem(M, p0) == v
    @test canonical_basis_elem(M, PathModel.f(p0, 1)) == F[1] * v
    @test canonical_basis_elem(M, PathModel.f(p0, 2)) == F[2] * v
    @test canonical_basis_elem(M, PathModel.f(PathModel.f(p0, 1), 2)) ==
      canonical_basis_elem(U, [0, 1, 0]) * v
    @test canonical_basis_elem(M, PathModel.f(PathModel.f(p0, 2), 1)) ==
      canonical_basis_elem(U, [1, 0, 1]) * v

    for (fam, rk) in [(:B, 2), (:G, 2)]
      R = root_system(fam, rk)
      U = QG.neg_quantum_group(R)
      M = QG.quantum_group_module(quantum_group(U), ones(Int, rk))
      P = ls_path_model(R, ones(Int, rk))
      p0 = dominant_path(P)
      v = QG.highest_weight_vector(M)
      F = QG.negative_chevalley_gens(U)
      @test canonical_basis_elem(M, p0) == v
      for i in 1:rk
        @test PathModel.phi(p0, i) >= 1
        @test canonical_basis_elem(M, PathModel.f(p0, i)) == F[i] * v
      end
    end

    R = root_system(:B, 2)
    U = QG.neg_quantum_group(R)
    P = ls_path_model(R, [1, 0])
    M = QG.quantum_group_module(quantum_group(U), [1, 0])
    v = QG.highest_weight_vector(M)
    vecs = QuantumGroupModuleElem[]
    for p in P
      d = lusztig_datum(p, U.w0)
      root_wt = zero(WeightLatticeElem(R, zeros(Int, rank(R))))
      for i in eachindex(d.datum)
        iszero(d.datum[i]) && continue
        beta = findfirst(==(i), U.cvx)
        root_wt += d.datum[i] * WeightLatticeElem(positive_root(R, beta))
      end
      @test root_wt == highest_weight(P) - PathModel.weight(p)
      @test adapted_string(d) == adapted_string(p, Vector{Int}(U.w0))
      vec = canonical_basis_elem(M, p)
      @test vec == canonical_basis_elem(U, d) * v
      @test !iszero(vec)
      push!(vecs, vec)
    end
    @test length(vecs) == dim(M)
    for i in 1:length(vecs)
      for j in (i + 1):length(vecs)
        @test vecs[i] != vecs[j]
      end
    end

    # The module stores the reduced canonical basis vectors it computed.
    @test length(M.canonical_basis) == dim(M)
    for p in P
      d = lusztig_datum(p, U.w0).datum
      @test haskey(M.canonical_basis, d)
      @test M.canonical_basis[d] == QG.representative(canonical_basis_elem(M, p))
      @test QG.rem(M.canonical_basis[d], QG.groebner_basis(M)) ==
        M.canonical_basis[d]
    end
  end

  @testset "Kashiwara tensor product" begin
    # Homogeneous elements multiply by
    # `(a (x) b) * (x (x) y) = q^{-(wt b, wt x)} ax (x) by`.
    U = QG.neg_quantum_group(:A, 2)
    q = gen(coefficient_ring(U))
    T = tensor_product(U, U)
    F = gens(U)
    Fi = QG.negative_chevalley_gens(U)

    @test T(one(U), F[1]) * T(F[1], one(U)) == q^-2 * T(F[1], F[1])
    @test T(one(U), Fi[2]) * T(Fi[1], one(U)) == q * T(Fi[1], Fi[2])
    @test T(F[1], one(U)) * T(one(U), F[2]) == T(F[1], F[2])

    a = F[1] + F[2]
    b = Fi[1]
    x = Fi[2]
    y = F[2]
    # `b` and `x` are homogeneous of weights `-alpha_1` and `-alpha_2`.
    @test T(a, b) * T(x, y) == q * T(a * x, b * y)

    rF1 = T(Fi[1], one(U)) + T(one(U), Fi[1])
    rF2 = T(Fi[2], one(U)) + T(one(U), Fi[2])
    @test rF2 * rF1 == T(Fi[2] * Fi[1], one(U)) +
      T(Fi[2], Fi[1]) + q * T(Fi[1], Fi[2]) +
      T(one(U), Fi[2] * Fi[1])

    T3 = tensor_product(U, U, U)
    @test T3(one(U), one(U), Fi[1]) * T3(Fi[1], one(U), one(U)) ==
      q^-2 * T3(Fi[1], one(U), Fi[1])
  end

  @testset "bar automorphism of $fam$rk" for (fam, rk) in [
    (:A, 1), (:A, 2), (:B, 2), (:C, 2), (:G, 2), (:A, 3)
  ]
    U = quantum_group(fam, rk)
    N = negative_part(U)
    q = gen(coefficient_ring(U))
    bar = bar_automorphism(U)
    for x in vcat(negative_chevalley_gens(U), positive_chevalley_gens(U))
      @test bar(q * x) == q^-1 * x
    end
    @test bar.(cartan_gens(U)) == cartan_inv_gens(U)
    @test all(bar(U(x)) == U(bar_automorphism(N)(x)) for x in gens(N))
    for x in gens(U)
      @test bar(bar(x)) == x
      for y in gens(U)
        @test bar(x * y) == bar(x) * bar(y)
      end
    end
  end

  @testset "root vectors" begin
    # Convention for the braid automorphism, in both parts.
    U = quantum_group(:A, 2)
    q = gen(coefficient_ring(U))
    F = negative_pbw_gens(U)
    E = positive_pbw_gens(U)
    @test F[2] == F[3] * F[1] - q * F[1] * F[3]
    @test E[2] == E[1] * E[3] - q^-1 * E[3] * E[1]

    for (fam, rk) in [(:A, 2), (:B, 2), (:C, 2), (:G, 2)], w in ([1, 2], [2, 1])
      R = root_system(fam, rk)
      n = number_of_positive_roots(R)
      U = quantum_group(R; w0=[w[mod1(k, 2)] for k in 1:n])
      F = negative_pbw_gens(U)
      E = positive_pbw_gens(U)
      i, j = w
      f = negative_chevalley_gens(U)
      e = positive_chevalley_gens(U)
      m = -Int(cartan_matrix(R)[i, j])
      qi = gen(coefficient_ring(U))^div(Int(Oscar.bilinear_form(R)[i, i]), 2)
      c(r) = inv(QG.q_factorial(r, qi) * QG.q_factorial(m - r, qi))
      @test F[2] == sum((-1)^r * qi^r * c(r) * f[i]^r * f[j] * f[i]^(m - r) for r in 0:m)
      @test E[2] == sum((-1)^r * qi^-r * c(r) * e[i]^(m - r) * e[j] * e[i]^r for r in 0:m)
    end
  end

  @testset "defining relations" begin
    # Relations between Chevalley and Cartan generators, and the quotient by K_i L_i = 1.
    for (fam, rk) in [(:A, 1), (:A, 3), (:B, 3), (:C, 3), (:G, 2)]
      U = quantum_group(fam, rk)
      q = gen(coefficient_ring(U))
      B = Oscar.bilinear_form(root_system(U))
      f = negative_chevalley_gens(U)
      e = positive_chevalley_gens(U)
      K = cartan_gens(U)
      L = cartan_inv_gens(U)
      for i in 1:rk
        @test isone(K[i] * L[i])
        @test isone(L[i] * K[i])
        qi = q^div(Int(B[i, i]), 2)
        for j in 1:rk
          @test K[i] * K[j] == K[j] * K[i]
          @test K[i] * e[j] == q^Int(B[i, j]) * e[j] * K[i]
          @test K[i] * f[j] == q^-Int(B[i, j]) * f[j] * K[i]
          @test e[i] * f[j] - f[j] * e[i] ==
            (i == j ? inv(qi - inv(qi)) * (K[i] - L[i]) : zero(U))
        end
      end
    end

    # A bilinear form which is not the default one.
    for (fam, rk) in [(:B, 2), (:G, 2)]
      R = root_system(fam, rk)
      U = quantum_group(R; bilinear_form=2 * Oscar.bilinear_form(R))
      @test _is_associative(gens(negative_part(U)))
      @test _is_associative(gens(U))
    end
  end

  @testset "units" begin
    U = quantum_group(:A, 2)
    q = gen(coefficient_ring(U))
    F = negative_pbw_gens(U)
    K = cartan_gens(U)
    L = cartan_inv_gens(U)
    @test inv(K[1]) == L[1]
    @test K[1]^-2 == L[1]^2
    @test (K[1] * F[1] * L[1])^2 == q^-4 * F[1]^2
    @test inv(q * K[1] * L[2]) == q^-1 * L[1] * K[2]
    @test is_unit(q * K[1] * K[2])
    @test !is_unit(F[1])
    @test !is_unit(K[1] + 1)
    @test !is_unit(zero(U))
    @test_throws ArgumentError inv(F[1])
  end

  @testset "negative part" begin
    # Coercion from the negative part is multiplicative.
    U = quantum_group(:B, 2)
    N = negative_part(U)
    @test U.(gens(N)) == negative_pbw_gens(U)
    @test all(U(x * y) == U(x) * U(y) for x in gens(N), y in gens(N))
    @test_throws ArgumentError U(gen(neg_quantum_group(:B, 2), 1))
  end

  @testset "printing" begin
    # Coefficients with several terms are printed in parentheses.
    N = neg_quantum_group(:A, 2)
    U = quantum_group(N)
    q = gen(coefficient_ring(U))
    F = negative_pbw_gens(U)
    E = positive_pbw_gens(U)
    K = cartan_gens(U)
    @test string((q + 1) * gen(N, 1)) == "(q + 1)*F[1]"
    @test string((q + 1) * F[1] * E[1]) == "(q + 1)*F[1]*E[1]"
    @test string(F[1] + (1 - q^2) * E[3]) in
      ("F[1] + (-q^2 + 1)*E[3]", "(-q^2 + 1)*E[3] + F[1]")
    @test string(-q * F[1]) == "-q*F[1]"
    @test string(F[1]^2) == "(q^2 + 1)//q*F[1]^(2)"
    @test string(K[1]^2 * inv(K[2])) == "K[1]^2*K[2]^-1"
    @test string(U(1 - q^2)) == "-q^2 + 1"
    @test string(zero(U)) == "0"
    @test string(one(U)) == "1"
    @test sprint(show, "text/plain", (q + 1) * F[1]) == "(q + 1)*F[1]"
  end

  @testset "comparison with QuaGroup" begin
    # All products of two generators, and some products of squares.
    @test GAP.Globals.LoadPackage(GAP.GapObj("quagroup")) == true
    for (fam, rk) in [(:A, 2), (:B, 2), (:C, 2), (:G, 2), (:A, 3)]
      A = GAP.Globals.QuantizedUEA(GAP.Globals.RootSystem(GAP.GapObj(string(fam)), rk))
      g = GAP.Globals.GeneratorsOfAlgebra(A)
      v = GAP.Globals.QuantumParameter(A)
      G = gens(quantum_group(fam, rk))
      n = length(G)
      @test all(_to_gap(G[i] * G[j], g, v) == g[i] * g[j] for i in 1:n, j in 1:n)
      @test all(
        _to_gap(G[i]^2 * G[j]^2, g, v) == g[i]^2 * g[j]^2 for i in (n - 2):n, j in 1:3
      )
    end
  end
end
