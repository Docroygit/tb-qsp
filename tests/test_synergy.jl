"""Unit tests for drug synergy models."""

using Test

include(joinpath(@__DIR__, "..", "src", "synergy", "bliss_independence.jl"))
include(joinpath(@__DIR__, "..", "src", "synergy", "chou_talalay.jl"))

using .BlissSynergy, .ChouTalalay

@testset "Bliss Independence" begin
    @test bliss_expected(0.5, 0.5) ≈ 0.75
    @test bliss_expected(0.0, 0.5) ≈ 0.5
    @test bliss_expected(1.0, 1.0) ≈ 1.0

    @test synergy_index(0.9, 0.5, 0.5) > 0.0   # synergy
    @test synergy_index(0.75, 0.5, 0.5) ≈ 0.0 atol=0.01  # additive
    @test synergy_index(0.6, 0.5, 0.5) < 0.0   # antagonism
end

@testset "Chou-Talalay CI" begin
    @test ci_interpretation(0.5) == "synergy"
    @test ci_interpretation(1.0) == "nearly additive"
    @test ci_interpretation(2.0) == "antagonism"

    # Dx = Dm·(fa/(1−fa))^(1/m)
    @test dose_for_effect(0.1, 1.0, 0.5) ≈ 0.1          # fa = 0.5 → Dx = Dm
    @test dose_for_effect(1.0, 2.0, 0.8) ≈ 2.0          # (0.8/0.2)^(1/2)
    @test_throws ErrorException dose_for_effect(0.1, 1.0, 1.0)

    # At fa = 0.5, CI reduces to Σ Cᵢ/Dmᵢ
    @test combination_index([0.05, 0.3], [0.1, 1.0], [1.5, 2.0], 0.5) ≈ 0.8

    # CI depends on effect level: fa = 0.8 → 0.05/(0.1·4^(2/3)) + 0.3/2
    ci = combination_index([0.05, 0.3], [0.1, 1.0], [1.5, 2.0], 0.8)
    @test ci ≈ 0.05 / (0.1 * 4^(1/1.5)) + 0.15
    @test ci_interpretation(ci) == "synergy"

    # A single drug at its own Dx is exactly additive
    @test combination_index([dose_for_effect(0.3, 1.2, 0.9)], [0.3], [1.2], 0.9) ≈ 1.0

    # effect_max normalization: 40 of 50 ≡ fa 0.8
    @test combination_index([0.05, 0.3], [0.1, 1.0], [1.5, 2.0], 40.0, 50.0) ≈ ci
end
