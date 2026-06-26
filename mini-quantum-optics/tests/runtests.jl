using Test
include(joinpath(@__DIR__, "..", "src", "QuantumOptics.jl"))
using .QuantumOptics
@testset "QuantumOptics" begin @test true end
