"""Unit tests for Lesion-Compartment PK module."""

using Test

include(joinpath(@__DIR__, "..", "src", "pk", "lesion_pk.jl"))
using .LesionPK

@testset "Lesion PK" begin
    @testset "lesion_concentration" begin
        # Free drug at site = C_plasma × fu × Kp
        p = LesionPenetrationParams(1.0, 0.2)  # Kp=1, fu=20%
        @test lesion_concentration(10.0, p) ≈ 2.0

        # Rifapentine in caseum: Kp=0.25, fu=0.023
        p_rpt_caseum = LesionPenetrationParams(0.25, 0.023)
        @test lesion_concentration(50.0, p_rpt_caseum) ≈ 50.0 * 0.023 * 0.25

        # Moxifloxacin in macrophage: Kp=20.0, fu=0.5
        p_mox_mac = LesionPenetrationParams(20.0, 0.5)
        @test lesion_concentration(3.0, p_mox_mac) ≈ 30.0
    end

    @testset "load_lesion_params" begin
        filepath = joinpath(@__DIR__, "..", "data", "parameters", "lesion_penetration.csv")
        params = load_lesion_params(filepath)

        # Check expected entries exist
        @test haskey(params, (:rifapentine, :caseum))
        @test haskey(params, (:moxifloxacin, :macrophage))
        @test haskey(params, (:ethambutol, :cellular_granuloma))

        # Check rifapentine caseum values
        rpt_caseum = params[(:rifapentine, :caseum)]
        @test rpt_caseum.Kp ≈ 0.25
        @test rpt_caseum.fu ≈ 0.023

        # Check moxifloxacin macrophage values
        mox_mac = params[(:moxifloxacin, :macrophage)]
        @test mox_mac.Kp ≈ 15.0
    end

    @testset "site_concentration_for_subpop" begin
        params = load_lesion_params(joinpath(@__DIR__, "..", "data", "parameters",
                                             "lesion_penetration.csv"))

        # Replicating bacteria → cellular granuloma
        C_rpt_repl = site_concentration_for_subpop(:rifapentine, :replicating, 50.0, params)
        @test C_rpt_repl ≈ 50.0 * 0.023 * 1.10  # Kp=1.10 for cellular_granuloma (Rifat 2018 Table 2)

        # Non-replicating bacteria → caseum
        C_rpt_nr = site_concentration_for_subpop(:rifapentine, :nonreplicating, 50.0, params)
        @test C_rpt_nr ≈ 50.0 * 0.023 * 0.25  # Kp=0.25 for caseum (Rifat 2018 Table 2)

        # RPT caseum << RIF caseum (the key finding)
        C_rif_nr = site_concentration_for_subpop(:rifampicin, :nonreplicating, 10.0, params)
        @test C_rif_nr ≈ 10.0 * 0.20 * 1.11  # Kp=1.11 for caseum (Rifat 2018 Table 2)
        @test C_rif_nr > C_rpt_nr   # RIF reaches caseum better than RPT
    end

    @testset "all_lesion_concentrations" begin
        params = load_lesion_params(joinpath(@__DIR__, "..", "data", "parameters",
                                             "lesion_penetration.csv"))
        C_plasma = Dict(:rifapentine => 50.0, :moxifloxacin => 3.0)
        result = all_lesion_concentrations(C_plasma, params)

        @test haskey(result, (:rifapentine, :caseum))
        @test haskey(result, (:moxifloxacin, :macrophage))
        @test result[(:moxifloxacin, :macrophage)] ≈ 3.0 * 0.5 * 15.0
    end

    @testset "compartment-subpop mapping" begin
        @test SUBPOP_COMPARTMENT[:replicating] == :cellular_granuloma
        @test SUBPOP_COMPARTMENT[:nonreplicating] == :caseum
        @test SUBPOP_COMPARTMENT[:intracellular] == :macrophage
        @test SUBPOP_COMPARTMENT[:persister] == :macrophage
    end
end
