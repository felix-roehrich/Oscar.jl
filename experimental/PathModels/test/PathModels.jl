@testset "PathModels" begin
  # The three iterators enumerate the same LS paths, and the number of paths
  # equals the dimension of the irreducible module.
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
    P = path_model(R, wt)
    d = dim_of_simple_module(R, wt)
    chains = collect(ls_paths(P))
    crystal = collect(crystal_paths(P))
    strings = collect(string_paths(P))
    @test length(chains) == d
    @test length(unique(chains)) == d
    @test length(ls_paths(P)) == d
    @test length(crystal_paths(P)) == d
    @test length(string_paths(P)) == d
    @test Base.IteratorSize(typeof(ls_paths(P))) == Base.HasLength()
    @test Set(chains) == Set(crystal)
    @test Set(strings) == Set(crystal)
  end

  # Weight inequalities admit lattice points that are not adapted strings.
  R = root_system(:A, 2)
  P = path_model(R, [2, 1])
  word = Oscar.PathModels.reduced_word(P)
  pts = Oscar.PathModels.string_polytope_points(P; word)
  adapted = count(a -> Oscar.PathModels.is_adapted_string(P, word, a), pts)
  @test adapted == dim_of_simple_module(R, [2, 1])
  @test length(pts) > adapted
  @test length(collect(Oscar.PathModels.PolymakeStringIterator(P))) == adapted
  @test Set(collect(Oscar.PathModels.PolymakeStringIterator(P))) == Set(collect(string_paths(P)))
end
