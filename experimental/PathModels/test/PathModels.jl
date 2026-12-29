@testset "PathModels" begin
  # The chain iterator enumerates the LS paths of a dominant weight, and the
  # number of paths equals the dimension of the irreducible module.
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
    paths = ls_paths(P)
    collected = collect(paths)
    @test length(paths) == d
    @test Base.IteratorSize(typeof(paths)) == Base.HasLength()
    @test length(collected) == d
    @test length(unique(collected)) == d
  end
end
