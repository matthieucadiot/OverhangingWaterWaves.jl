using RadiiPolynomial, IntervalArithmetic, LinearAlgebra, JLD2
using Logging ; disable_logging(Logging.Info)

include(joinpath(@__DIR__,"..","list_fct.jl"))
include(joinpath(@__DIR__,"..","list_fct_local.jl"))
include(joinpath(@__DIR__,"..","list_fct_geometry.jl"))
include(joinpath(@__DIR__,"..","local_branch","list_fct_branch.jl"))
include("list_fct_surface.jl")

#### Theorem 9.5. Compact parameters γ = -1, g = ν and μ = m/|γ|.
#### σ = hλ - h²/2 - μ,  ν = λ(λ-tanh(h))/tanh(h).
#### An optional panel index restricts the calculation to a single chart.
if isempty(ARGS)
    proof_baseline()
else
    chart = only(ARGS)
    P = chart == "local" ? proof_baseline_local() : proof_baseline_panel(parse(Int,chart))
    println("\nBounds on chart ",chart)
    for field in (:Y,:Z1,:Z2,:normA)
        B = maximum(sup(getproperty(r.bounds,field)) for r in P.existence.boxes)
        println("    ",field," ≤ ",B)
    end
    @show P.existence.r P.existence.rp
end
