using RadiiPolynomial, IntervalArithmetic, LinearAlgebra, JLD2
using Logging ; disable_logging(Logging.Info)

include(joinpath(@__DIR__,"..","list_fct.jl"))
include(joinpath(@__DIR__,"..","list_fct_local.jl"))
include(joinpath(@__DIR__,"..","list_fct_geometry.jl"))
include("list_fct_branch.jl")
include(joinpath(@__DIR__,"..","single wave proof","list_fct_proof.jl"))

#### Theorems 9.2 and 9.3. Continue from flat water to m = -1.
local_branch,local_geometry = proof_local_bifurcation()
branch = [proof_segment(i) for i = 1:9]

#### Check both radii in Table 2, the eight ordinary joins and m = -0.1.
table = check_branch_table(branch)
@assert table.success
d_local = local_junction(local_branch,branch[1])

#### Theorem 9.4. The graph property and injectivity each change once.
setprecision(160)
graph_transition = proof_transition(branch[6],:graph)
touching_transition = proof_transition(branch[8],:touching)
@assert graph_transition.success && touching_transition.success

#### Identify the isolated wave of Theorem 9.1 at m = -0.85.
wave = proof_wave()
d_wave = wave_junction(wave,branch[8])

#### Print the bounds after all the existence and geometry tests.
show_wave_bounds(wave)
show_local_bounds(local_branch)
show_branch_bounds(branch,table)
@show d_local d_wave
m₁ = interval(graph_transition.mlo,graph_transition.mhi)
mT = interval(touching_transition.mlo,touching_transition.mhi)
println("\nFirst vertical tangent at m ∈ ",m₁)
println("First tangential contact at m ∈ ",mT)
println("Lower bound for ∂ₘξₓ in the graph transition window = ",
    minimum(b.test.inside_lower for b in graph_transition.boxes))
println("Lower bound for ∂ₘξ in the contact window = ",
    minimum(b.test.inside_lower for b in touching_transition.boxes))
