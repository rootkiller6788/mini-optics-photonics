using Test
include(joinpath(@__DIR__, "..", "src", "OpticalInstrument.jl"))
using .OpticalInstrument
@testset "OpticalInstrument" begin @test true end
