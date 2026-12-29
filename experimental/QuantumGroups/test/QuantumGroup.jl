@testset "QuantumGroups.QuantumGroup" begin
  QG = Oscar.QuantumGroups

  @testset "root system constructor" begin
    R = root_system(:B, 2)
    U = quantum_group(R)
    @test root_system(U) === R
    @test ngens(U) == number_of_positive_roots(R)
    QF, q = quantum_field()
    V = quantum_group(QF, R)
    @test coefficient_ring(V) === QF
    @test gen(coefficient_ring(V)) == q
    @test quantum_group === QG.quantum_group
  end

  @testset "Conformance Tests" begin
    AbstractAlgebra.ConformanceTests.test_NCRing_interface(QG.quantum_group(:A, 2))
  end

  @testset "negative_chevalley_gens" begin
    for (fam, rk) in [(:A, 5), (:B, 3), (:C, 3), (:D, 4), (:G, 2)]
      U = QG.quantum_group(fam, rk)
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
      U = QG.quantum_group(fam, rk)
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
      U = QG.quantum_group(fam, rk)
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
    U = QG.quantum_group(:A, 2)
    empty!(U.canonical_basis)
    elem = QG.canonical_basis_elem(U, [0, 6, 0])
    @test QG.bar_automorphism(U)(elem) == elem
    @test coeff(elem, length(elem)) == one(coefficient_ring(U))
    @test length(elem) == 7
  end

  @testset "canonical_basis_expansion" begin
    for (fam, rk) in [(:A, 5), (:B, 3), (:C, 3), (:D, 4), (:G, 2)]
      U = QG.quantum_group(fam, rk)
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

    U = QG.quantum_group(:A, 4)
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

    U = QG.quantum_group(:G, 2)
    q = gen(coefficient_ring(U))

    f = monomial(U, [1, 2, 1, 2, 1], [1, 1, 2, 1, 1])
    exp = QG.canonical_basis_expansion(f)
    @test length(exp) == 2
    @test exp[1] == (one(q), [1, 0, 1, 0, 1, 0])
    @test exp[2] == (one(q), [2, 0, 0, 0, 2, 0])
  end

  @testset "canonical basis vector of an LS path" begin
    R = root_system(:A, 2)
    U = QG.quantum_group(R; w0=[1, 2, 1])
    M = QG.quantum_group_module(U, [1, 1])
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
      U = QG.quantum_group(R)
      M = QG.quantum_group_module(U, ones(Int, rk))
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
    U = QG.quantum_group(R)
    P = ls_path_model(R, [1, 0])
    M = QG.quantum_group_module(U, [1, 0])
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
    U = QG.quantum_group(:A, 2)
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
end
