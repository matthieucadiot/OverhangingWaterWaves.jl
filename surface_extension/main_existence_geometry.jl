using RadiiPolynomial, IntervalArithmetic, LinearAlgebra, JLD2
using Logging ; disable_logging(Logging.Info)

include(joinpath(@__DIR__,"..","list_fct.jl"))
include(joinpath(@__DIR__,"..","list_fct_local.jl"))
include(joinpath(@__DIR__,"..","list_fct_geometry.jl"))
include(joinpath(@__DIR__,"..","local_branch","list_fct_branch.jl"))
include(joinpath(@__DIR__,"..","surface_branch","list_fct_surface.jl"))
include("list_fct_extension.jl")

#### No argument proves all five strips. For a single strip use e.g. S2,
#### for one chart use S2 local or S2 1.
if abspath(PROGRAM_FILE) == @__FILE__
    if isempty(ARGS)
        proof_extension()
    elseif length(ARGS)==1
        proof_strip(ARGS[1])
    elseif length(ARGS)==2
        i = ARGS[2]=="local" ? 0 : parse(Int,ARGS[2])
        proof_chart(ARGS[1],i)
    else
        error("Expected [S1|S2|S3|S4 [local|panel number]].")
    end
end
