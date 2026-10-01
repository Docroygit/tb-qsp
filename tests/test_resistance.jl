"""Unit tests for MPC/MSW analysis."""

using Test

include(joinpath(@__DIR__, "..", "src", "resistance", "mpc_msw_analysis.jl"))
using .MPC_MSW

@testset "MPC/MSW Analysis" begin
    @testset "All above MPC" begin
        msw = MSWParams(0.1, 1.0)
        t = collect(0.0:0.1:24.0)
        C = fill(5.0, length(t))  # all above MPC
        result = compute_f_msw(C, t, msw)
        @test result.f_above_mpc ≈ 1.0 atol=0.01
        @test result.f_msw ≈ 0.0 atol=0.01
    end

    @testset "All below MIC" begin
        msw = MSWParams(0.1, 1.0)
        t = collect(0.0:0.1:24.0)
        C = fill(0.01, length(t))
        result = compute_f_msw(C, t, msw)
        @test result.f_below_mic ≈ 1.0 atol=0.01
    end

    @testset "Mixed profile" begin
        msw = MSWParams(0.1, 1.0)
        t = collect(0.0:1.0:24.0)
        C = [2.0, 1.5, 1.0, 0.8, 0.5, 0.3, 0.15, 0.1, 0.08, 0.05,
             0.03, 0.02, 2.0, 1.5, 1.0, 0.8, 0.5, 0.3, 0.15, 0.1,
             0.08, 0.05, 0.03, 0.02, 0.01]
        result = compute_f_msw(C, t, msw)
        @test 0.0 < result.f_msw < 1.0
        @test result.f_msw + result.f_above_mpc + result.f_below_mic ≈ 1.0 atol=0.05
    end
end
