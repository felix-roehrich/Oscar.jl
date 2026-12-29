function make_Usl3()
  R, y = polynomial_ring(QQ, :y => 1:6)
  rels = [
    y[1] * y[2] + y[4], y[1] * y[3], y[1] * y[4], y[1] * y[5] + y[6], y[1] * y[6],
    y[2] * y[3] + y[5], y[2] * y[4], y[2] * y[5], y[2] * y[6],
    y[3] * y[4] - y[6], y[3] * y[5], y[3] * y[6],
    y[4] * y[5], y[4] * y[6],
    y[5] * y[6],
  ]
  return Oscar.PBWAlgebras.pbw_algebra(R, rels)
end

@testset "PBWAlgebras.PBWAlgebra" begin
  @testset "Conformance tests" begin
    U = make_Usl3()
    AbstractAlgebra.ConformanceTests.test_NCRing_interface(U)
  end

  @testset "Leading terms and copy" begin
    # Empty polynomials must not be read as if they had a leading term.
    U = make_Usl3()
    z = zero(U)
    @test is_constant(z)
    @test !is_monomial(z)
    @test !isone(z)
    F = gen(U, 1)
    @test copy(F) == F
    @test copy(F) !== F
    @test leading_coefficient(F) == 1
    @test trailing_coefficient(F + 1) == 1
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
    A = Oscar.PBWAlgebras.pbw_algebra(R, [x * dx + 1])
    M = matrix(R, [zero(R) x * dx + 1; zero(R) zero(R)])
    B = Oscar.PBWAlgebras.pbw_algebra(R, M)
    x, dx = gens(A)

    @test dx.poly.head isa Oscar.PBWAlgebras.PBWTerm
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
    A = Oscar.PBWAlgebras.pbw_algebra(R, [2 * x * y])
    x, y = gens(A)
    @test y * x == 2 * x * y
    @test y^2 * x == 4 * x * y^2
    @test y * x^2 == 4 * x^2 * y
    @test string(y * x) == "2*x*y"
  end

  @testset "Separate from Singular PBW algebras" begin
    @test Oscar.PBWAlgebras.pbw_algebra !== Oscar.pbw_algebra
    @test Oscar.PBWAlgebra === Oscar.PBWAlgebras.PBWAlgebra
  end

  @testset "Tensor product" begin
    PBW = Oscar.PBWAlgebras
    R, (x, dx) = polynomial_ring(QQ, [:x, :dx])
    A = PBW.pbw_algebra(R, [x * dx + 1])
    S, (y, dy) = polynomial_ring(QQ, [:y, :dy])
    B = PBW.pbw_algebra(S, [y * dy + 1])
    x, dx = gens(A)
    y, dy = gens(B)

    T = tensor_product(A, B)
    AbstractAlgebra.ConformanceTests.test_NCRing_interface(T)
    @test T(dx, one(B)) * T(x, one(B)) == T(x * dx + 1, one(B))
    @test T(one(A), dy) * T(one(A), y) == T(one(A), y * dy + 1)
    @test T(one(A), y) * T(x, one(B)) == T(x, y)
    @test T(dx, one(B)) * T(one(A), y) == T(dx, y)
    @test string(T(x, y)) == "x (x) y"
    @test string(T(x, one(B))) == "x (x) 1"
    @test string(T(one(A), y) + T(x, dy)) == "x (x) dy + 1 (x) y"
    Oscar.with_unicode() do
      @test string(T(x, y)) == "x \u2297 y"
    end
    @test sprint(show, T) == "Tensor product of 2 PBW algebras over QQ"

    # Exchange matrix `E[i, j]` is the scalar `c` in `gens(B)[j] * gens(A)[i] = c * gens(A)[i] * gens(B)[j]`.
    E = [2 3; 5 7]
    Tw = tensor_product(A, B; exchange=E)
    @test Tw(one(A), y) * Tw(x, one(B)) == 2 * Tw(x, y)
    @test Tw(one(A), dy) * Tw(x, one(B)) == 3 * Tw(x, dy)
    @test Tw(one(A), y) * Tw(dx, one(B)) == 5 * Tw(dx, y)
    @test Tw(one(A), y)^2 * Tw(x, one(B)) == 4 * Tw(x, y^2)
    Tid = tensor_product(A, B; exchange=matrix(QQ, [1 1; 1 1]))
    @test Tid(one(A), y) * Tid(x, one(B)) == Tid(x, y)

    U = tensor_product(A, B, A)
    @test U(x, one(B), one(A)) * U(one(A), y, one(A)) == U(x, y, one(A))
    @test U(one(A), one(B), dx) * U(one(A), y, one(A)) == U(one(A), y, dx)
    @test string(U(x, y, dx)) == "x (x) y (x) dx"

    # Coefficients with several terms are printed in parentheses.
    C, t = rational_function_field(QQ, :t)
    R, (x, y) = polynomial_ring(C, [:x, :y])
    A = PBW.pbw_algebra(R, [x * y])
    x, y = gens(A)
    T = tensor_product(A, A)
    @test string((t + 1) * T(x, y)) == "(t + 1)*x (x) y"
    @test string(T(x, y) + (1 - t^2) * T(y, one(A))) == "x (x) y + (-t^2 + 1)*y (x) 1"
    @test string(T(x, y) - t * T(y, one(A))) == "x (x) y - t*y (x) 1"
    @test string(-T(x^2 * y, y)) == "-x^2*y (x) y"
    @test string((t + 1) // t * T(x, y)) == "(t + 1)//t*x (x) y"
    @test string(T(x, y) + 1 - t) == "x (x) y - t + 1"
    @test string(zero(T)) == "0"
    @test string(one(T)) == "1"
    @test sprint(show, "text/plain", (t + 1) * T(x, y)) == "(t + 1)*x (x) y"
    @test sprint(show, "text/latex", (t + 1) * T(x, y)) ==
      "\\left(t + 1\\right) x \\otimes y"
  end
end
