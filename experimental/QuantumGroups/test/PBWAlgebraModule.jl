@testset "QuantumGroups.PBWAlgebraModule" begin
  QG = Oscar.QuantumGroups

  @testset "commutative quotient" begin
    R, (x, y) = polynomial_ring(QQ, [:x, :y])
    A = QG.pbw_algebra(R, [x * y])
    M = QG.pbw_algebra_module([gen(A, 1)^2 + gen(A, 2)])
    v = QG.generator(M)
    @test gen(A, 1)^2 * v == -(gen(A, 2) * v)
    @test !iszero(gen(A, 2) * v)
    @test iszero((gen(A, 1)^2 + gen(A, 2)) * v)
    @test length(QG.groebner_basis(M)) == 1
  end

  @testset "monomial ideal" begin
    R, (x, y) = polynomial_ring(QQ, [:x, :y])
    A = QG.pbw_algebra(R, [x * y])
    M = QG.pbw_algebra_module([gen(A, 1)^2, gen(A, 2)^2])
    v = QG.generator(M)
    @test iszero(gen(A, 1)^2 * v)
    @test iszero(gen(A, 2)^2 * v)
    @test iszero(gen(A, 1)^2 * (gen(A, 2) * v))
    @test !iszero(gen(A, 1) * v)
    @test !iszero(gen(A, 1) * (gen(A, 2) * v))
    w = gen(A, 1) * v
    @test w + w == QQ(2) * w
  end
end
