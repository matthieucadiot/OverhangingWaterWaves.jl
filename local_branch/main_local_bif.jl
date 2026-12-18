using RadiiPolynomial, IntervalArithmetic, LinearAlgebra, JLD2
using Logging
global_logger(ConsoleLogger(stderr,Logging.Warn))

include(joinpath(@__DIR__,"..","list_fct.jl"))
include(joinpath(@__DIR__,"..","list_fct_local.jl"))
include(joinpath(@__DIR__,"..","list_fct_geometry.jl"))
include("list_fct_branch.jl")

setprecision(256)
γ = -I"5" ; g = I"1" ; h = I"2"

#### The bifurcation point for n = 1 and the parameter m = m̄ - ϵ².
τ = tanh(h)
m̄ = γ*h^2/interval(2) - γ*h*τ/interval(2) + h*sqrt(g*τ + (γ*τ)^2/interval(4))
ϵ0 = sqrt(m̄ + I"0.1")

#### Uniform bounds on the desingularized problem at ϵ = 0 and along the branch.
branch,geometry = proof_local_bifurcation()
@assert issubset_interval(branch.provenance.physical_bifurcation_mass,m̄)
@assert issubset_interval(branch.provenance.physical_epsilon_max,ϵ0)

show_local_bounds(branch)
@show m̄ ϵ0
println("The local branch is a graph for 0 ≤ ϵ ≤ ϵ0.")
