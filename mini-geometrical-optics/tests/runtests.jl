using Test
include(joinpath(@__DIR__, "..", "src", "GeometricalOptics.jl"))
using .GeometricalOptics
@testset "GeometricalOptics" begin @test true end
