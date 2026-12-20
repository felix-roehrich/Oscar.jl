function make_Usl3()
  R, y = polynomial_ring(QQ, :y => 1:6)
  rels = [
    y[1] * y[2] + y[4], y[1] * y[3], y[1] * y[4], y[1] * y[5] + y[6], y[1] * y[6],
    y[2] * y[3] + y[5], y[2] * y[4], y[2] * y[5], y[2] * y[6],
    y[3] * y[4] - y[6], y[3] * y[5], y[3] * y[6],
    y[4] * y[5], y[4] * y[6],
    y[5] * y[6],
  ]
  return Oscar.QuantumGroups.pbw_algebra(R, rels)
end

@testset "QuantumGroups.PBWAlgebra" begin
  @testset "Conformance tests" begin
    U = make_Usl3()
    AbstractAlgebra.ConformanceTests.test_NCRing_interface(U)
  end

  @testset "Multiplication table growth" begin
    # Order of table fills: (2,1), ..., (2,4); (3,1), ..., (6,3).
    U = make_Usl3()
    F = gens(U)
    _ = F[2]^2 * F[1]^4
    @test leading_monomial(F[2]^6 * F[1]^3) == F[1]^3 * F[2]^6

    # Order of table fills: (2,1), ..., (6,1), ..., (6,3).
    U = make_Usl3()
    F = gens(U)
    @test leading_monomial(F[2]^6 * F[1]^3) == F[1]^3 * F[2]^6
  end

  @testset "Weyl algebra" begin
    R, (x, dx) = polynomial_ring(QQ, [:x, :dx])
    A = Oscar.QuantumGroups.pbw_algebra(R, [x * dx + 1])
    M = matrix(R, [zero(R) x * dx + 1; zero(R) zero(R)])
    B = Oscar.QuantumGroups.pbw_algebra(R, M)
    x, dx = gens(A)

    @test dx.poly.head isa Oscar.QuantumGroups.PBWTerm
    @test string(dx * x) == "x*dx + 1"
    @test dx * x == x * dx + 1
    @test dx * x^2 == x^2 * dx + 2 * x
    @test (dx * x) * dx == dx * (x * dx)
    @test (dx * x) - (x * dx) == 1
    @test x + x == 2 * x
    @test iszero((x + dx) - (x + dx))

    y, dy = gens(B)
    @test dy * y^2 == y^2 * dy + 2 * y

    @test string(A) == "PBW algebra in 2 variables over QQ"
    @test sprint(show, "text/plain", A) ==
      "PBW algebra in 2 variables x, dx\n  over rational field\nwith relations dx*x = x*dx + 1"
    @test sprint(show, "text/plain", dx * x) == "x*dx + 1"
    @test sprint(show, "text/latex", dx * x) isa String
    @test sprint(show, "text/html", dx * x) isa String
    @test sprint(show, A) == "PBW algebra in 2 variables over QQ"
  end

  @testset "Quasi-commutation" begin
    R, (x, y) = polynomial_ring(QQ, [:x, :y])
    A = Oscar.QuantumGroups.pbw_algebra(R, [2 * x * y])
    x, y = gens(A)
    @test y * x == 2 * x * y
    @test y^2 * x == 4 * x * y^2
    @test y * x^2 == 4 * x^2 * y
    @test string(y * x) == "2*x*y"
  end

  @testset "Separate from Singular PBW algebras" begin
    @test Oscar.QuantumGroups.pbw_algebra !== Oscar.pbw_algebra
  end
end
