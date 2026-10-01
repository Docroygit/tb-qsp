"""Unit tests for bacterial subpopulation dynamics."""

using Test

include(joinpath(@__DIR__, "..", "src", "bacterial_dynamics", "drug_kill_rates.jl"))
using .DrugKillRates

@testset "Drug Kill Rates" begin
    @testset "Emax model properties" begin
        p = KillRateParams(0.3, 0.1, 2.0)
        @test emax_kill(0.0, p) == 0.0
        @test emax_kill(0.1, p) ≈ 0.15 atol=0.01  # at EC50, should be ~kmax/2
        @test emax_kill(100.0, p) ≈ 0.3 atol=0.01  # saturated
    end

    @testset "Kill rate monotonicity" begin
        p = KillRateParams(0.3, 0.1, 1.5)
        concentrations = [0.01, 0.05, 0.1, 0.5, 1.0, 5.0]
        kills = [emax_kill(c, p) for c in concentrations]
        @test issorted(kills)
    end
end
