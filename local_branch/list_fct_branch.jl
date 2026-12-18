#### Theorem 9.2. The physical local branch at γ = -5.
#### The proof uses W of order 24. V of order 100 is the centre in the paper.
#### The two centres are compared in the weighted ℓ¹ norm before validation.

function local_centre_parameters(candidate,provenance)
    setprecision(candidate.bits) do
        V = provenance.original_V_cheb
        candidate.K0==24 && length(candidate.W_cheb)==26 && candidate.N==(8,0) &&
            provenance.original_K==100 && length(V)==102 && provenance.original_N==8 &&
            all(p->space(p)==Chebyshev(8)⊗Chebyshev(0),V) || error("Unexpected original local polynomial.")
        h = interval(BigFloat,2) ; τ = tanh(h) ; r5 = sqrt(interval(BigFloat,5))
        λ = (τ+sqrt(τ^2+interval(BigFloat,4//25)*τ))/interval(BigFloat,2)
        e = sqrt(h*λ-h^2/interval(BigFloat,2)+interval(BigFloat,1//50))
        all(isguaranteed(a) && issubset_interval(b,a) for (a,b) in ((candidate.h,h),(candidate.τ,τ),
            (candidate.λ0,λ),(candidate.λ1,λ),(candidate.εmax,e))) || error("Incorrect fixed-gamma local parameter map.")
        candidate isa NamedTuple{OriginalLocalFields} || error("Original-local parameter specialization was not preserved.")
        d = interval(BigFloat,0)
        for j = eachindex(V)
            short = j<=length(candidate.W_cheb) ? candidate.W_cheb[j] : zero(V[j])
            scale = j==1 ? interval(BigFloat,5) : j==3 ? inv(r5) : interval(BigFloat,1//5)
            d += interval(BigFloat,j<=2 ? 1 : 2*(j-1))*norm(V[j]-scale*short,1)
        end
        sup(d)<inf(interval(BigFloat,375128//big(10)^17)) || error("The original local printed compression defect failed.")
        return merge(provenance,(;original_centre_difference=d,physical_epsilon_max=r5*e,
            physical_bifurcation_mass = interval(BigFloat,5)*(h*λ-h^2/interval(BigFloat,2))))
    end
end

function proof_local_branch(candidate,provenance,boxes;verbose=false)
    setprecision(candidate.bits)
    check_approximation(candidate,:W_cheb)
    check_state_polynomials(provenance.original_V_cheb,provenance.original_K,(provenance.original_N,0))
    provenance = local_centre_parameters(candidate,provenance)
    residual = local_residual(candidate)
    lower = I"1.062e-6";upper=I"1.15e-6";records=NamedTuple[]
    for (i,(s,t)) in enumerate(boxes)
        b = original_local_physical_box(candidate,provenance,s,t;residual,verbose)
        b.success || error("The loaded original local curve failed on proof box $i.")
        @assert b.winding.success && b.winding.winding == 0 && sup(upper) ≤ inf(b.r0)
        p(r)=b.Y-(interval(1)-b.Z1)*r+b.Z2*r^2/interval(2)
        q(r)=b.Z1+b.Z2*r
        all(sup(p(r))<0 && sup(q(r))<1 for r in (lower,upper)) || error("Original local printed radii failed on cell $i.")
        push!(records,(;box=((inf(s),sup(s)),(inf(t),sup(t))),depth=0,bounds=b))
    end
    local_partition_complete(records) || error("Original local proof boxes do not cover the whole curve.")
    endpoint(b,r)=(b.Y-(interval(1)-b.Z1)*r+b.Z2*r^2/interval(2),b.Z1+b.Z2*r)
    pminus = maximum(sup(endpoint(b.bounds,lower)[1]) for b in records)
    qminus = maximum(sup(endpoint(b.bounds,lower)[2]) for b in records)
    pplus = maximum(sup(endpoint(b.bounds,upper)[1]) for b in records)
    qplus = maximum(sup(endpoint(b.bounds,upper)[2]) for b in records)
    pminus<inf(I"-9.1936e-8") && qminus<inf(I".918826") &&
        pplus<inf(I"-1.5842e-7") && qplus<inf(I".986893") || error("Original local printed margins failed.")
    primary = original_local_signed_primary_norm(provenance,lower)
    inf(primary)>sup(interval(BigFloat,420223//100000)) || error("The signed original local primary mode failed.")
    state_error = provenance.physical_epsilon_max*(interval(BigFloat,lower)+provenance.original_centre_difference)
    sup(state_error)<4e-7 || error("The original local geometry tube is too small.")
    return (;candidate,provenance,residual,records,physical_radius=lower,physical_uniqueness=upper,
        signed_primary_norm_lower = primary,state_error,pminus,qminus,pplus,qplus)
end


#### Prove the branch from the flat state down to m = -1/10.
function proof_local_bifurcation(file=joinpath(@__DIR__,"..","main_branch","U_local.jld2"))
    setprecision(256)
    W_cheb,V_cheb,parameters,boxes = load(file,"W_cheb","V_cheb","parameters","proof_boxes")
    W = (;W_cheb,parameters...)
    provenance = (;original_V_cheb=V_cheb,original_K=100,original_N=8)

    branch = proof_local_branch(W,provenance,boxes)

    #### Positive height, Bernoulli gap, regularity and graph property.
    U = local_physical_candidate(W)
    U = merge(U,(;ν0=interval(BigFloat,1//25),ν1=interval(BigFloat,1//25)))
    geometry = complete_geometry_cover(U,I"4e-7";kind=:graph,initial_subdivisions=(8,1),verbose=false)
    @assert geometry.success && branch_geometry_cover_verified(geometry)
    return branch,geometry
end


#### These maxima can be attained on different boxes. The two radii
#### have been checked separately on every box of the partition.
function show_local_bounds(branch)
    println("\nLOCAL BIFURCATION PROOF at γ = -5")
    Y = maximum(sup(b.bounds.Y) for b in branch.records)
    Z1 = maximum(sup(b.bounds.Z1) for b in branch.records)
    Z2 = maximum(sup(b.bounds.Z2) for b in branch.records)
    normA = maximum(sup(b.bounds.normA) for b in branch.records)
    r⁻ = branch.physical_radius ; r⁺ = branch.physical_uniqueness
    @show Y Z1 Z2 normA r⁻ r⁺ branch.signed_primary_norm_lower
    @show branch.pminus branch.qminus branch.pplus branch.qplus
end
