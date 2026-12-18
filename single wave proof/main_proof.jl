using RadiiPolynomial, IntervalArithmetic, LinearAlgebra, JLD2
using Logging ; disable_logging(Logging.Info)

include(joinpath(@__DIR__,"..","list_fct.jl"))
include(joinpath(@__DIR__,"..","list_fct_geometry.jl"))
include("list_fct_proof.jl")

#### Theorem 9.1. Existence, uniqueness and geometry at m = -0.85.
wave = proof_wave()
show_wave_bounds(wave)
println("Existence, uniqueness and geometry of the isolated wave proved.")
