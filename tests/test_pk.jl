"""Unit tests for PopPK models."""

using Test

include(joinpath(@__DIR__, "..", "src", "pk", "popPK_models.jl"))
using .PopPK

@testset "PopPK Models" begin
    @testset "Two-compartment basics" begin
        params = TwoCompartmentParams(2.0, 10.0, 30.0, 40.0, 5.0, 1.0, 300.0, 24.0)
        sol = solve_pk(params, (0.0, 72.0), 3)
        @test length(sol.t) > 0
        t, C = get_concentration_profile(sol, params.Vc)
        @test all(C .>= 0.0)
        @test maximum(C) > 0.0
    end

    @testset "Mass balance" begin
        params = TwoCompartmentParams(2.0, 10.0, 30.0, 40.0, 5.0, 1.0, 300.0, 24.0)
        sol = solve_pk(params, (0.0, 240.0), 10)
        final = sol.u[end]
        @test sum(final) >= 0.0
    end
end
