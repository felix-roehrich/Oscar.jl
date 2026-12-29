# Crystal operators on LS paths and Lusztig data, including the embedding into B(infty).

@testset "QuantumGroups.PathModel" begin
  @testset "dominant path" begin
    R = root_system(:A, 2)
    P = ls_path_model(R, [1, 1])
    p0 = dominant_path(P)
    @test highest_weight(P) == WeightLatticeElem(R, [1, 1])
    @test PathModel.weight(p0) == highest_weight(P)
    @test is_dominant(p0)
    @test all(i -> PathModel.eps(p0, i) == 0, 1:2)
    @test [PathModel.phi(p0, i) for i in 1:2] == [1, 1]

    p = PathModel.f(p0, 1)
    @test PathModel.weight(p) == highest_weight(P) - WeightLatticeElem(simple_root(R, 1))
    @test PathModel.e(p, 1) == p0
  end

  @testset "paths of weight $hw in $fam$rk" for (fam, rk, hw) in
                                                [
    (:A, 1, [2]), (:A, 2, [1, 1]), (:B, 2, [1, 0])
  ]
    R = root_system(fam, rk)
    P = ls_path_model(R, hw)
    w0 = Vector{Int}(word(longest_element(weyl_group(R))))
    counts = Dict{WeightLatticeElem,Int}()
    for p in P
      wt = PathModel.weight(p)
      counts[wt] = get(counts, wt, 0) + 1
      s = adapted_string(p, w0)
      @test adapted_string(lusztig_datum(p, w0)) == s
      @test ls_string(p, w0) == reverse(adapted_string(p, reverse(w0)))
      rebuilt = dominant_path(P)
      for k in length(w0):-1:1
        PathModel.f!(rebuilt, w0[k], s[k])
      end
      @test rebuilt == p
    end
    for (wt, mult) in character(R, hw)
      @test get(counts, wt, 0) == mult
    end
    @test sum(values(counts); init=0) == length(P)
  end

  @testset "left action" begin
    R = root_system(:A, 2)
    P = ls_path_model(R, [1, 0])
    W = weyl_group(R)
    w = W([1, 2])
    p = P([(1, w)])
    acted = deepcopy(highest_weight(P))
    for s in Iterators.reverse(word(w))
      reflect!(acted, Int(s))
    end
    right = highest_weight(P) * w
    @test PathModel.weight(p) == acted
    @test acted != right
    @test only(PathModel.f(dominant_path(P), 1).s).w == W[1]
  end

  @testset "A2 embedding into B(infty)" begin
    R = root_system(:A, 2)
    P = ls_path_model(R, [1, 1])
    p0 = dominant_path(P)
    word = [1, 2, 1]
    @test lusztig_datum(p0, word).datum == [0, 0, 0]
    @test lusztig_datum(PathModel.f(p0, 1), word).datum == [1, 0, 0]
    @test lusztig_datum(PathModel.f(p0, 2), word).datum == [0, 0, 1]
    @test lusztig_datum(PathModel.f(PathModel.f(p0, 1), 2), word).datum == [0, 1, 0]
    @test lusztig_datum(PathModel.f(PathModel.f(p0, 2), 1), word).datum == [1, 0, 1]
  end

  @testset "B3 crystal operators" begin
    R = root_system(:B, 3)
    word = UInt8[1, 2, 1, 3, 2, 3, 1, 2, 3]
    d = lusztig_datum(R, word)
    Crystal.f!(d, [2, 1, 3, 2, 3, 1, 2], [2, 2, 4, 4, 4, 2, 2])
    @test lusztig_datum(d, word).datum == [0, 2, 0, 0, 2, 0, 0, 2, 0]
  end

  @testset "braid transitions for $fam$rk" for (fam, rk) in
                                               [(:A, 3), (:B, 2), (:C, 2), (:G, 2)]
    R = root_system(fam, rk)
    n = number_of_positive_roots(R)
    words = collect(reduced_expressions(longest_element(weyl_group(R))))
    data = [
      zeros(Int, n),
      ones(Int, n),
      [mod(i, 4) for i in 1:n],
      [mod(3 * i + 1, 5) for i in 1:n],
    ]
    w1 = first(words)
    for datum in data
      d0 = lusztig_datum(R, datum, w1)
      for w in words
        @test lusztig_datum(lusztig_datum(d0, w), w1).datum == datum
      end
    end
  end

  @testset "lmul! for $fam$rk" for (fam, rk) in [(:A, 3), (:B, 3), (:D, 4), (:G, 2)]
    # left multiplication agrees with the group product and stays in normal form
    lmul! = Oscar.QuantumGroups.lmul!
    W = weyl_group(fam, rk)
    for _ in 1:10
      x = rand(W)
      for i in 1:rk
        y = lmul!(deepcopy(x), i)
        @test y == W[i] * x
        @test word(parent(y)(word(y))) == word(y)
      end
    end
  end

  @testset "lmul! rewrites the whole word" begin
    # In A3, s3 * (s2 * s3 * s2 * s1) is s2 * s1 * s3. That is not the old word
    # with one letter inserted or deleted.
    lmul = Oscar.QuantumGroups.lmul
    W = weyl_group(:A, 3)
    x = W([2, 3, 2, 1])
    @test word(lmul(x, 3)) == word(W[3] * x) == UInt8[2, 1, 3]
  end

  @testset "iteration of LS paths" begin
    # An LS path model iterates its paths, and the number of paths equals the
    # dimension of the irreducible module.
    cases = [
      (:A, 1, [2]),
      (:A, 2, [1, 1]),
      (:B, 2, [0, 1]),
      (:B, 2, [1, 0]),
      (:G, 2, [1, 0]),
      (:F, 4, [0, 0, 0, 1]),
      (:F, 4, [0, 1, 0, 0]),
    ]
    for (fam, rk, wt) in cases
      R = root_system(fam, rk)
      P = ls_path_model(R, wt)
      d = dim_of_simple_module(R, wt)
      collected = collect(P)
      @test length(P) == d
      @test Base.IteratorSize(typeof(P)) == Base.HasLength()
      @test length(collected) == d
      @test length(unique(collected)) == d
      @test dominant_path(P) in collected
    end
  end
end
