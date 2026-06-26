using Test
include(joinpath(@__DIR__, "..", "src", "LaserPhysics.jl"))
using .LaserPhysics
@testset "LaserPhysics" begin @test true end
