@testset "QuantumGroups.QuantumField" begin
  QG = Oscar.QuantumGroups

  @testset "Conformance Tests" begin
    QF, _ = QG.quantum_field()
    AbstractAlgebra.ConformanceTests.test_Field_interface(QF)
  end

  @testset "q_integer" begin
    QF, q = QG.quantum_field()
    for _ in 1:10
      n = rand(0:10)
      @test evaluate(q_integer(n, q).d, 1) == n
    end
  end

  @testset "q_factorial" begin
    QF, q = QG.quantum_field()
    for _ in 1:10
      n = rand(0:10)
      @test evaluate(q_factorial(n, q).d, 1) == factorial(n)
    end
  end

  @testset "q_binomial" begin
    QF, q = QG.quantum_field()
    for _ in 1:10
      n = rand(0:10)
      k = rand(0:n)
      @test evaluate(q_binomial(n, k, q).d, 1) == binomial(n, k)
    end
  end

  @testset "copy" begin
    # Ring elements need copy for generic powering and callers.
    QF, q = QG.quantum_field()
    @test copy(q) == q
    @test copy(q) !== q
  end
end
