# Run all unit tests:  julia --project=. tests/runtests.jl
using Test

@testset "TB QSP" begin
    for f in ("test_pk.jl", "test_lesion_pk.jl", "test_bacterial_dynamics.jl",
              "test_resistance.jl", "test_synergy.jl")
        @testset "$f" begin
            include(joinpath(@__DIR__, f))
        end
    end
end
