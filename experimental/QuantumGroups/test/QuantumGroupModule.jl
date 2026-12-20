@testset "QuantumGroups.QuantumGroupModule" begin
  QG = Oscar.QuantumGroups

  @testset "A1" begin
    U = QG.quantum_group(:A, 1)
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
    U = QG.quantum_group(:A, 1)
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
      U = QG.quantum_group(fam, rk)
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
      U = QG.quantum_group(fam, rk)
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
end
