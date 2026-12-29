@testset "QuantumGroups.QuantumGroupModule" begin
  using Random
  QG = Oscar.QuantumGroups

  @testset "A1" begin
    U = QG.neg_quantum_group(:A, 1)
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
  end

  @testset "eager basis" begin
    U = QG.neg_quantum_group(:A, 1)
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
      U = QG.neg_quantum_group(fam, rk)
      R = root_system(U)
      M = QG.quantum_group_module(U, hw)
      @test dim(M) == dim_of_simple_module(R, hw)
      @test length(basis(M)) == dim(M)
      v = QG.highest_weight_vector(M)
      for i in 1:rk
        Fi = gen(U, U.cvx[i])
        @test iszero(Fi^(hw[i] + 1) * v)
      end
    end
  end

  @testset "same ideal as the simple-power presentation" begin
    for (fam, rk, hw) in [(:A, 2, [1, 0]), (:A, 2, [1, 1]), (:B, 2, [0, 1])]
      U = QG.neg_quantum_group(fam, rk)
      M = QG.quantum_group_module(U, hw; lazy=false)
      rels = [
        gen(U.algebra, U.cvx[i])^(hw[i] + 1) for i in 1:rk
      ]
      N = QG.pbw_algebra_module(rels)
      for g in QG.groebner_basis(M)
        @test iszero(QG.rem(g, QG.groebner_basis(N)))
      end
      for g in QG.groebner_basis(N)
        @test iszero(QG.rem(g, QG.groebner_basis(M)))
      end
    end
  end

  # Module bar: agreement with the algebra bar, quantum-group action, and involution.
  @testset "module bar automorphism" begin
    rng = Random.MersenneTwister(42)

    function monomial_from_datum(U, b::Vector{Int})
      mon = one(U.algebra)
      QG.monomial_set!(mon.poly, 1, b)
      return QG._to_ordinary_coefficients!(U, deepcopy(mon))
    end

    function check_module_bar(bar, v::QG.QuantumGroupModuleElem)
      M = parent(v)
      U = M.group
      x = QG.representative(v.elem)
      ref = QG._reduce_in_module!(M, U.bar_automorphism(x))
      got = QG.representative(QG.image(bar, v).elem)
      @test got == ref
    end

    U = QG.quantum_group(:A, 1)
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
        U2 = QG.quantum_group(fam, rk)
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

    U3 = QG.quantum_group(:A, 3)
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
      U = QG.quantum_group(fam, rk)
      q = gen(coefficient_ring(U))
      M = QG.quantum_group_module(U, hw; lazy = false)
      bar = QG.bar_automorphism(M)
      @test QG.domain(bar) === M
      @test QG.codomain(bar) === M
      paths = collect(QG.ls_path_model(M.weight))
      for p in paths
        b = QG.lusztig_datum(p, U.w0).datum
        check_module_bar(
          bar,
          QG.QuantumGroupModuleElem(M, QG.PBWAlgebraModuleElem(M.pbw, monomial_from_datum(U, b))),
        )
      end
      if length(paths) >= 2
        b1 = QG.lusztig_datum(paths[1], U.w0).datum
        b2 = QG.lusztig_datum(paths[end], U.w0).datum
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
