using Test
include(joinpath(@__DIR__, "..", "src", "NonlinearOptics.jl"))
using .NonlinearOptics
@testset "NonlinearOptics" begin @test true end
