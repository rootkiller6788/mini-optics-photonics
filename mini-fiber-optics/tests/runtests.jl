using Test
include(joinpath(@__DIR__, "..", "src", "FiberOptics.jl"))
using .FiberOptics

@testset "FiberOptics Core (L1-L2)" begin
    # L1: NA
    @test NA_fiber(1.448, 1.444) ≈ 0.1075 atol=1e-4
    @test NA_fiber(1.444, 1.448) == 0.0  # no guidance

    # L1: V-parameter (SMF-28 @ 1550nm)
    V = V_parameter(4.1e-6, 1550e-9, NA_fiber(1.448, 1.444))
    @test V ≈ 1.787 atol=0.05

    # L1: Single-mode
    @test single_mode_cond(1.5) == true
    @test single_mode_cond(2.5) == false

    # L1: Cutoff wavelength
    λc = cutoff_wavelength(4.1e-6, NA_fiber(1.448, 1.444))
    @test λc * 1e9 ≈ 1150.0 atol=50.0

    # L1: Number of modes
    @test num_modes_step(2.0) ≈ 2.0 atol=1.0
    @test num_modes_step(5.0) ≈ 12.5 atol=2.0
end

@testset "FiberOptics Dispersion (L3-L5)" begin
    # L1: Attenuation coefficient (3 dB loss over 1 km)
    @test attenuation_coeff(1.0, 0.5, 1.0) ≈ 3.01 atol=0.1
end

@testset "FiberOptics Nonlinear (L6)" begin
    # L6: Soliton order N=1 when L_D = L_NL
    LD = 1000.0
    LNL = 1000.0
    @test soliton_order(NaN, LD, LNL) ≈ 1.0 atol=0.01
end

@testset "FiberOptics Propagation (L1, L5)" begin
    # L1: Dispersion length
    @test dispersion_length(1e-12, -20e-27) > 0.0

    # L1: Nonlinear length
    @test nonlinear_length(1.1e-3, 0.01) > 0.0

    # L1: Chromatic dispersion broadening
    @test chromatic_disp_broadening(17.0, 100.0, 0.1) ≈ 170.0 atol=10.0
end

println("All Julia FiberOptics tests passed.")
