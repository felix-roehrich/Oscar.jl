@testset "PBWAlgebras.PBWAlgebraModule" begin
  PBW = Oscar.PBWAlgebras

  @testset "commutative quotient" begin
    R, (x, y) = polynomial_ring(QQ, [:x, :y])
    A = PBW.pbw_algebra(R, [x * y])
    M = PBW.pbw_algebra_module([gen(A, 1)^2 + gen(A, 2)])
    v = PBW.generator(M)
    @test gen(A, 1)^2 * v == -(gen(A, 2) * v)
    @test !iszero(gen(A, 2) * v)
    @test iszero((gen(A, 1)^2 + gen(A, 2)) * v)
    @test length(PBW.groebner_basis(M)) == 1
    @test copy(v) == v
    @test deepcopy(v) == v
    @test parent(deepcopy(v)) === parent(v)
    @test deepcopy(v) !== v
  end

  @testset "monomial ideal" begin
    R, (x, y) = polynomial_ring(QQ, [:x, :y])
    A = PBW.pbw_algebra(R, [x * y])
    M = PBW.pbw_algebra_module([gen(A, 1)^2, gen(A, 2)^2])
    v = PBW.generator(M)
    @test iszero(gen(A, 1)^2 * v)
    @test iszero(gen(A, 2)^2 * v)
    @test iszero(gen(A, 1)^2 * (gen(A, 2) * v))
    @test !iszero(gen(A, 1) * v)
    @test !iszero(gen(A, 1) * (gen(A, 2) * v))
    w = gen(A, 1) * v
    @test w + w == QQ(2) * w
  end
end
