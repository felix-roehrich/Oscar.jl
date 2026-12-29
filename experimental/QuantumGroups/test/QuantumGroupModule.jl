@testset "QuantumGroups.QuantumGroupModule" begin
  using Random
  QG = Oscar.QuantumGroups

  @testset "A1" begin
    U = quantum_group(:A, 1)
    M = QG.quantum_group_module(U, [1])
    @test !QG.is_groebner_basis_known(M)
    @test dim(M) == 2
    v = QG.highest_weight_vector(M)
    F = gen(U, 1)
    @test QG.representative(F * v) == F.elem
    @test !QG.is_groebner_basis_known(M)
    @test iszero(F^2 * v)
    @test QG.is_groebner_basis_known(M)
    B = basis(M)
    @test length(B) == 2
    @test QG.is_groebner_basis_known(M)
    @test copy(v) == v
    @test copy(v) !== v
    @test deepcopy(v) == v
    @test parent(deepcopy(v)) === parent(v)
    @test deepcopy(v) !== v
  end

  @testset "eager basis" begin
    U = quantum_group(:A, 1)
    M = QG.quantum_group_module(U, [2]; lazy=false)
    @test QG.is_groebner_basis_known(M)
    @test dim(M) == 3
    @test length(basis(M)) == 3
    F = gen(U, 1)
    v = QG.highest_weight_vector(M)
    @test iszero(F^3 * v)
    @test !iszero(F^2 * v)
  end

  @testset "dimensions" begin
    for (fam, rk, hw) in [
      (:A, 2, [1, 0]),
      (:A, 2, [0, 1]),
      (:A, 2, [1, 1]),
      (:A, 2, [2, 0]),
      (:A, 3, [1, 0, 0]),
      (:B, 2, [1, 0]),
      (:B, 2, [0, 1]),
      (:C, 2, [1, 0]),
      (:G, 2, [1, 0]),
    ]
      U = quantum_group(fam, rk)
      R = root_system(U)
      M = QG.quantum_group_module(U, hw)
      @test dim(M) == dim_of_simple_module(R, hw)
      @test length(basis(M)) == dim(M)
      v = QG.highest_weight_vector(M)
      for i in 1:rk
        Fi = negative_chevalley_gens(U)[i]
        @test iszero(Fi^(hw[i] + 1) * v)
      end
    end
  end

  @testset "same ideal as the simple-power presentation" begin
    for (fam, rk, hw) in [(:A, 2, [1, 0]), (:A, 2, [1, 1]), (:B, 2, [0, 1])]
      U = quantum_group(fam, rk)
      M = QG.quantum_group_module(U, hw; lazy=false)
      N = negative_part(U)
      rels = [x.elem^(hw[i] + 1) for (i, x) in enumerate(negative_chevalley_gens(N))]
      gb = QG.groebner_basis(M)
      simple_power_gb = QG.groebner_basis(QG.pbw_algebra_module(rels))
      gbN = [U(QG.NegQuantumGroupElem(N, g)).elem for g in simple_power_gb]
      for g in gb[(end - length(M.data.lms) + 1):end]
        @test iszero(QG.rem(g, gbN))
      end
      for g in vcat(gbN, M.pbw.ideal.gens)
        @test iszero(QG.rem(g, gb))
      end
    end
  end

  # Action of the whole quantum group: highest-weight vector, sl2 strings, weights,
  # and associativity of the action.
  @testset "action of $fam$rk on weight $hw" for (fam, rk, hw) in [
    (:A, 1, [3]), (:A, 2, [1, 1]), (:A, 2, [2, 0]), (:B, 2, [1, 1]), (:C, 2, [0, 1]),
    (:G, 2, [1, 0]), (:A, 3, [1, 0, 1]),
  ]
    U = quantum_group(fam, rk)
    R = root_system(U)
    q = gen(coefficient_ring(U))
    M = quantum_group_module(U, hw)
    @test quantum_group(M) === U
    v = highest_weight_vector(M)
    B = basis(M)
    @test length(B) == dim(M) == dim_of_simple_module(R, hw)

    form = Oscar.bilinear_form(R)
    qi = [q^div(Int(form[i, i]), 2) for i in 1:rk]
    E = positive_chevalley_gens(U)
    F = negative_chevalley_gens(U)
    K = cartan_gens(U)
    L = cartan_inv_gens(U)
    @test all(x -> iszero(x * v), positive_pbw_gens(U))
    for i in 1:rk
      @test K[i] * v == qi[i]^hw[i] * v
      @test L[i] * v == qi[i]^(-hw[i]) * v
      @test E[i] * (F[i] * v) == QG.q_integer(hw[i], qi[i]) * v
      for k in 1:(hw[i] + 1)
        @test E[i] * (F[i]^k * v) ==
          QG.q_integer(k, qi[i]) * QG.q_integer(hw[i] - k + 1, qi[i]) * (F[i]^(k - 1) * v)
      end
    end

    # The eigenvalues of the `K_i` give the character.
    mult = Dict{Vector{QuantumFieldElem},Int}()
    for b in B
      key = QuantumFieldElem[]
      for i in 1:rk
        c = QG.coeff(QG.representative(K[i] * b), 1) / QG.coeff(QG.representative(b), 1)
        @test K[i] * b == c * b
        push!(key, c)
      end
      mult[key] = get(mult, key, 0) + 1
    end
    char = Dict(
      [qi[i]^Int(Oscar.coefficients(w)[i]) for i in 1:rk] => m for (w, m) in character(R, hw)
    )
    @test mult == char

    # The highest-weight vector is the only singular vector among the basis vectors.
    @test count(b -> all(e -> iszero(e * b), E), B) == 1

    for x in gens(U), y in gens(U), b in B[1:min(end, 8)]
      @test (x * y) * b == x * (y * b)
    end
    x = negative_part(U)
    @test all(g * v == U(g) * v for g in gens(x))
    @test_throws ArgumentError gen(quantum_group(fam, rk), 1) * v
  end

  # The bar automorphism of the module and of the whole group are compatible.
  @testset "bar automorphism and whole group, $fam$rk" for (fam, rk, hw) in [
    (:A, 1, [2]), (:A, 2, [1, 1]), (:B, 2, [1, 1]), (:G, 2, [1, 0]), (:A, 3, [1, 0, 1])
  ]
    U = quantum_group(fam, rk)
    q = gen(coefficient_ring(U))
    M = quantum_group_module(U, hw)
    barU = bar_automorphism(U)
    barM = bar_automorphism(M)
    v = highest_weight_vector(M)
    @test barM(v) == v
    for b in basis(M)
      @test barM(barM(b)) == b
      for x in gens(U)
        @test barM(q * (x * b)) == q^-1 * (barU(x) * barM(b))
      end
    end
    for x in gens(U), y in gens(U)
      z = x * y + q * y
      # `z` as a representative of `z * v` is not reduced.
      w = QG.QuantumGroupModuleElem(M, QG.PBWAlgebraModuleElem(M.pbw, z.elem))
      @test barM(w) == barU(z) * v
    end
  end

  # Module bar: agreement with the algebra bar, quantum-group action, and involution.
  @testset "module bar automorphism" begin
    rng = Random.MersenneTwister(42)

    function monomial_from_datum(U, b::Vector{Int})
      N = negative_part(U)
      mon = one(N.algebra)
      QG.monomial_set!(mon.poly, 1, b)
      return U(QG.NegQuantumGroupElem(N, QG._to_ordinary_coefficients!(N, mon))).elem
    end

    function check_module_bar(bar, v::QG.QuantumGroupModuleElem)
      M = parent(v)
      U = M.group
      x = QG.representative(v.elem)
      ref = QG._reduce_in_module!(M, U.bar_automorphism(x))
      got = QG.representative(QG.image(bar, v).elem)
      @test got == ref
    end

    U = quantum_group(:A, 1)
    M = QG.quantum_group_module(U, [3]; lazy = false)
    v = QG.highest_weight_vector(M)
    F = QG.negative_chevalley_gens(U)[1]
    barM = QG.bar_automorphism(M)
    barU = QG.bar_automorphism(U)
    q = gen(coefficient_ring(U))

    @testset "agrees with quantum group action" begin
      for x in (F^2, F * F)
        @test barM(x * v) == barU(x) * v
      end
      for (fam, rk, hw) in [(:A, 2, [2, 0]), (:B, 2, [1, 1]), (:G, 2, [1, 1])]
        U2 = quantum_group(fam, rk)
        M2 = QG.quantum_group_module(U2, hw; lazy = false)
        v2 = QG.highest_weight_vector(M2)
        Fs = QG.negative_chevalley_gens(U2)
        barM2 = QG.bar_automorphism(M2)
        barU2 = QG.bar_automorphism(U2)
        for w in (Fs[1]^2, Fs[1] * Fs[2] * Fs[1], Fs[2]^2 * Fs[1])
          @test barM2(w * v2) == barU2(w) * v2
        end
      end
    end

    w = F^2 * v
    @test barM(barM(w)) == w
    @test barM(q * w) == inv(q) * barM(w)

    for p in QG.ls_path_model(M.weight)
      b = QG.canonical_basis_elem(M, p)
      @test barM(b) == b
    end

    U3 = quantum_group(:A, 3)
    Mlazy = QG.quantum_group_module(U3, [3, 2, 1]; lazy = true)
    @test !QG.is_groebner_basis_known(Mlazy)
    P = QG.ls_path_model(Mlazy.weight)
    p0 = QG.dominant_path(P)
    QG.canonical_basis_elem(Mlazy, p0)
    @test !QG.is_groebner_basis_known(Mlazy)

    for (fam, rk, hw) in [
        (:A, 2, [4, 4]),
        (:A, 2, [6, 6]),
        (:A, 3, [2, 1, 0]),
        (:A, 3, [3, 2, 1]),
        (:B, 2, [2, 1]),
        (:B, 2, [3, 2]),
        (:G, 2, [1, 1]),
        (:G, 2, [2, 1]),
      ]
      U = quantum_group(fam, rk)
      q = gen(coefficient_ring(U))
      M = QG.quantum_group_module(U, hw; lazy = false)
      bar = QG.bar_automorphism(M)
      @test QG.domain(bar) === M
      @test QG.codomain(bar) === M
      paths = collect(QG.ls_path_model(M.weight))
      for p in paths
        b = QG.lusztig_datum(p, negative_part(U).w0).datum
        check_module_bar(
          bar,
          QG.QuantumGroupModuleElem(M, QG.PBWAlgebraModuleElem(M.pbw, monomial_from_datum(U, b))),
        )
      end
      if length(paths) >= 2
        b1 = QG.lusztig_datum(paths[1], negative_part(U).w0).datum
        b2 = QG.lusztig_datum(paths[end], negative_part(U).w0).datum
        x = monomial_from_datum(U, b1) + monomial_from_datum(U, b2)
        check_module_bar(
          bar, QG.QuantumGroupModuleElem(M, QG.PBWAlgebraModuleElem(M.pbw, x))
        )
        check_module_bar(
          bar,
          QG.QuantumGroupModuleElem(
            M, QG.PBWAlgebraModuleElem(M.pbw, QG._reduce_in_module!(M, deepcopy(x)))
          ),
        )
      end
      reps = [QG.representative(v) for v in basis(M)]
      if length(reps) >= 4
        for _ in 1:4
          nsel = rand(rng, 2:min(4, length(reps)))
          idx = rand(rng, 1:length(reps), nsel)
          x = zero(U.algebra)
          for i in idx
            c = rand(rng, (-1, 1)) * q^rand(rng, -1:1)
            x = x + c * reps[i]
          end
          if !iszero(x)
            check_module_bar(
              bar, QG.QuantumGroupModuleElem(M, QG.PBWAlgebraModuleElem(M.pbw, x))
            )
          end
        end
      end
    end
  end
end
