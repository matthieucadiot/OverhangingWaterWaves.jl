#### Surface of branches for ν ∈ [1/25,1/6].
#### Each strip consists of one local chart with σ = ε² and ordinary panels
#### in σ. The second parameter is λ, where ν = λ(λ-τ)/τ and τ = tanh(h).

const SURFACE_STRIPS = (
    S1 = (ν0 = 1//25, ν1 = 1//10, σ0 = 1//50,
          edges = [1//50, 1//25, 3//50, 2//25, 1//10, 3//25, 27//200, 3//20, 17//100, 19//100],
          overhang = 3//20),
    S2 = (ν0 = 1//10, ν1 = 13//100, σ0 = 1//50,
          edges = [1//50, 1//25, 3//50, 2//25, 1//10, 3//25, 27//200, 61//400, 17//100],
          overhang = 27//200),
    S3 = (ν0 = 13//100, ν1 = 3//20, σ0 = 1//50,
          edges = [1//50, 1//25, 3//50, 2//25, 1//10, 117//1000, 67//500, 3//20],
          overhang = 117//1000),
    S4 = (ν0 = 3//20, ν1 = 1//6, σ0 = 1//50,
          edges = [1//50, 1//25, 3//50, 2//25, 1//10, 23//200, 13//100],
          overhang = 1//10),
)

function strip_definition(name)
    haskey(SURFACE_STRIPS,Symbol(name)) || error("Choose S1, S2, S3 or S4.")
    strip = SURFACE_STRIPS[Symbol(name)]
    @assert issorted(strip.edges) && allunique(strip.edges) && first(strip.edges)==strip.σ0
    @assert strip.overhang in strip.edges[2:end-1] && 0 < strip.ν0 < strip.ν1
    return merge(strip,(;name, npanels=length(strip.edges)-1,
        overhang_panel = findfirst(==(strip.overhang),strip.edges)-1))
end

function extension_candidate(name,i)
    strip = strip_definition(name)
    0 <= i <= strip.npanels || error("Choose local or a panel between 1 and $(strip.npanels).")
    tag = i==0 ? "local" : lpad(i,2,'0')
    file = joinpath(@__DIR__,"data",name,"U_"*tag*".jld2")
    #### JLD2 reads the BigFloat endpoints at the current precision.
    setprecision(160)
    parameters,V = load(file,"parameters",i==0 ? "W_cheb" : "U_cheb")
    @assert parameters.bits == 160
    #### In the compact JLD2 files each coefficient is (2^128 hi + lo) 2^e.
    #### The integer has at most 160 significant bits, so the conversion is exact.
    if V isa NamedTuple
        S = Chebyshev(parameters.N[1]) ⊗ Chebyshev(parameters.N[2])
        @assert size(V.hi)==size(V.lo)==size(V.e)==(dimension(S),parameters.K0+2)
        @assert all(x -> -2^32 <= x < 2^32,V.hi)
        a = ldexp.(BigFloat.((BigInt.(V.hi) .<< 128) .+ V.lo),V.e)
        V = [Sequence(S,interval.(BigFloat,v)) for v in eachcol(a)]
    end
    if i==0
        W = (;W_cheb=V,parameters...)
        check_approximation(W,:W_cheb)
        @assert W.h_exact==2 && W.σ0_exact==strip.σ0
        @assert W.νmin_exact==strip.ν0 && W.νmax_exact==strip.ν1
        @assert W.parameterization==:desingularized_pitchfork
        h = interval(BigFloat,2) ; τ = tanh(h)
        λ(ν) = (τ+sqrt(τ^2+interval(BigFloat,4ν)*τ))/interval(BigFloat,2)
        σ0 = interval(BigFloat,strip.σ0)
        for (a,b) in ((W.h,h),(W.τ,τ),(W.λ0,λ(strip.ν0)),(W.λ1,λ(strip.ν1)),
                      (W.εmax,sqrt(σ0)),(W.σ0,σ0))
            @assert isguaranteed(a) && isguaranteed(b) && issubset_interval(b,a)
        end
        return W
    end
    U = (;U_cheb=V,parameters...)
    check_approximation(U)
    full_surface_check_parameters(U)
    @assert U.h_exact==2 && U.ν0_exact==strip.ν0 && U.ν1_exact==strip.ν1
    @assert U.σ0_exact==strip.edges[i] && U.σ1_exact==strip.edges[i+1]
    return U
end

#### In the ordinary equation the finite input block of A∞DF contains the
#### Bernoulli scalar q and the profile. Z₁₁ must bound both kinds of columns.
function extension_box_bounds(candidate,residual,local_chart,box;r0=I"1e-4")
    s = interval(box[1]...) ; t = interval(box[2]...)
    if local_chart
        return proof_local_box(candidate,s,t;residual,r0,verbose=false)
    end
    B = full_proof_patch(candidate,s,t;residual,r0,verbose=false)
    B.success || return B
    column = full_surface_q_column_bound(candidate,s,t)
    Z11 = max(B.Z11,column.bound)
    Z1 = max(B.Z10+Z11,(interval(1)+B.Z12)*B.Z∞)
    @assert isguaranteed(Z11) && isguaranteed(Z1)
    radii = surface_radii(B.Y,Z1,B.Z2,r0)
    return merge(B,(;Z11,Z1,Z11_profile=B.Z11,Z11_scalar=column.bound),radii)
end

function extension_check_record(record,local_chart)
    b = record.bounds
    b.success || error("Failed on $(record.box) — $(b.reason)")
    check_surface_record(record)
    pieces = local_chart ? (b.Z11q,) : (b.Z11_scalar,b.Z11_profile)
    norms = (b.Y,b.Z1,b.Z2,b.normA,b.Z10,b.Z11,b.Z12,b.Z∞,pieces...,b.winding.homotopy_defect)
    all(x -> isguaranteed(x) && isfinite(sup(x)) && sup(x)>=0,norms) ||
        error("A norm lacks a finite nonnegative upper bound.")
    all(x -> sup(x)<=sup(b.Z11),pieces) || error("Underestimated scalar/profile column.")
    sup(max(b.Z10+b.Z11,(interval(1)+b.Z12)*b.Z∞))<=sup(b.Z1) ||
        error("Incomplete linear defect bound.")
    return record
end

function extension_glue_chart(candidate,records,local_chart)
    existence = local_chart ? local_glue_boxes(candidate,records) : surface_glue_records(records)
    existence.success || error("The chart does not have a common existence and uniqueness radius.")
    return existence
end

function extension_summary(records)
    top(name) = maximum(sup(getproperty(r.bounds,name)) for r in records)
    return (;rectangles=length(records),Y=top(:Y),Z1=top(:Z1),Z2=top(:Z2),normA=top(:normA),
        rm = maximum(sup(r.bounds.rm) for r in records),rp=minimum(inf(r.bounds.rp) for r in records))
end

#### Use a single full residual for all the rectangles of the chart.
function extension_existence(candidate,boxes,local_chart)
    @assert complete_geometry_partition(boxes,((-1.0,1.0),(-1.0,1.0)))
    if local_chart
        residual = local_residual(candidate)
        Ne,Nλ = candidate.N
        S = Chebyshev(4Ne+6) ⊗ Chebyshev(max(4Nλ,3Nλ+2,Nλ+2))
        @assert residual.K==4candidate.K0 && length(residual.G_cheb)==4candidate.K0+2
        @assert all(space(p)==S && all(isguaranteed,coefficients(p)) for p in residual.G_cheb)
    else
        residual = full_surface_residual(candidate)
        surface_check_residual(candidate,residual)
    end
    records = NamedTuple[]
    for (j,box) in enumerate(boxes)
        bounds = extension_box_bounds(candidate,residual,local_chart,box)
        push!(records,extension_check_record((;box,bounds),local_chart))
        if j%50==0
            println("  $j/$(length(boxes)) rectangles proved")
            flush(stdout)
        end
    end
    return extension_glue_chart(candidate,records,local_chart),extension_summary(records)
end

#### Geometry of the whole chart and the two distinguished panel edges.
function check_geometry_cover(G,kind,domain,radius)
    G.success && G.covered && G.kind === kind && G.domain == domain &&
        isempty(G.pending) && isempty(G.unresolved) && !isempty(G.boxes) ||
        error("Incomplete or mismatched $kind geometry on $domain.")
    isguaranteed(G.radius) && isguaranteed(radius) && isequal_interval(G.radius,radius) ||
        error("Unexpected $kind geometry radius on $domain.")
    complete_geometry_partition([b.box for b in G.boxes],domain) ||
        error("The geometry records do not partition $domain.")
    for record in G.boxes
        b = record.bounds
        margins = (b.η_lower,b.bernoulli_lower,b.jacobian_lower)
        all(x -> isfinite(x) && x>0,margins) && b.positive && b.nonstagnating && b.strip_regular ||
            error("Missing strict regularity margin for $kind.")
        if kind in (:physical,:physical_overhang,:crest_safe)
            record.axis_bounds_checked && b.crest_safe || error("Missing crest-axis check.")
            kind === :crest_safe || b.trough_safe || error("Missing trough-axis check.")
        end
        if kind === :graph
            record.graph.success && isfinite(record.graph.lower) && record.graph.lower>0 ||
                error("Missing strict local graph margin.")
        elseif kind === :physical_overhang
            b.overhanging && isfinite(b.ξx_witness_upper) && b.ξx_witness_upper<0 &&
                sup(-interval(π))<b.ξx_witness<0 || error("Missing interior overhang witness.")
        elseif kind === :crossing
            b.self_intersecting && isfinite(b.ξ_witness_upper) && b.ξ_witness_upper<inf(-interval(π)) &&
                sup(-interval(π))<b.ξ_witness<0 || error("Missing interior trough-line crossing witness.")
        end
    end
    return G
end

function extension_local_profile(W,strip)
    U = merge(local_physical_candidate(W),
        (;ν0=interval(BigFloat,strip.ν0),ν1=interval(BigFloat,strip.ν1)))
    check_approximation(U)
    return U
end

function extension_geometry(candidate,existence,strip,i)
    radius = I"1e-6"
    full = ((-1.0,1.0),(-1.0,1.0)) ; edge = ((1.0,1.0),(-1.0,1.0))
    if i==0
        profile = extension_local_profile(candidate,strip)
        r = profile.error_factor*existence.r
        kind = :graph
    else
        profile = candidate
        r = existence.r
        kind = i <= strip.overhang_panel ? :physical : :crest_safe
    end
    @assert isguaranteed(r) && sup(r) <= inf(radius)
    #### Ordinary panels start at depth 7, with 24 further bisections available per slab.
    G = complete_geometry_cover(profile,radius;kind,initial_subdivisions=(i==0 ? 8 : 128,1),
        max_depth = i==0 ? 24 : 31,verbose=false)
    check_geometry_cover(G,kind,full,radius)
    height_lower = minimum(b.bounds.η_lower for b in G.boxes)
    bernoulli_lower = minimum(b.bounds.bernoulli_lower for b in G.boxes)
    jacobian_lower = minimum(b.bounds.jacobian_lower for b in G.boxes)
    println("  $kind    η ≥ $height_lower    Bernoulli ≥ $bernoulli_lower    Jacobian ≥ $jacobian_lower")
    overhang_upper = crossing_coordinate_upper = nothing
    if i==strip.overhang_panel
        H = complete_geometry_cover(profile,radius;kind=:physical_overhang,domain=edge,verbose=false)
        check_geometry_cover(H,:physical_overhang,edge,radius)
        overhang_upper = maximum(b.bounds.ξx_witness_upper for b in H.boxes)
        @assert overhang_upper < 0
        println("  σ = $(strip.overhang)    ξx ≤ ",overhang_upper," at an interior point")
    elseif i==strip.npanels
        C = complete_geometry_cover(profile,radius;kind=:crossing,domain=edge,verbose=false)
        check_geometry_cover(C,:crossing,edge,radius)
        crossing_coordinate_upper = maximum(sup(interval(b.bounds.ξ_witness_upper)+interval(π)) for b in C.boxes)
        @assert crossing_coordinate_upper < 0
        println("  σ = $(last(strip.edges))    ξ + π ≤ ",crossing_coordinate_upper," at an interior point")
    end
    return (;height_lower,bernoulli_lower,jacobian_lower,overhang_upper,crossing_coordinate_upper)
end

extension_boxes() = load(joinpath(@__DIR__,"data","proof_boxes.jld2"),"boxes")

function proof_chart(name,i,boxes=extension_boxes())
    strip = strip_definition(name)
    candidate = extension_candidate(name,i)
    tag = i==0 ? "local" : "panel $i"
    σ0,σ1 = i==0 ? (0,strip.σ0) : (strip.edges[i],strip.edges[i+1])
    println("\n$name $tag    ν ∈ [$(strip.ν0), $(strip.ν1)]    σ ∈ [$σ0, $σ1]")
    println("  K₀ = $(candidate.K0)    N = $(candidate.N)    $(length(boxes[(name,i)])) rectangles")
    flush(stdout)
    existence,bounds = extension_existence(candidate,boxes[(name,i)],i==0)
    GC.gc()
    println("  Y ≤ $(bounds.Y)    Z₁ ≤ $(bounds.Z1)    Z₂ ≤ $(bounds.Z2)    ‖A‖ ≤ $(bounds.normA)")
    println("  r = ",sup(existence.r),"    uniqueness radius = ",existence.rp)
    i==0 && println("  α ≥ ",existence.αlower)
    flush(stdout)
    geometry = extension_geometry(candidate,existence,strip,i)
    return (;candidate,existence,bounds,geometry)
end

#### At ε = 0 both local charts solve the SAME desingularized equation
#### G(W;0,λ) = 0 at λ = λ(ν*): the lower strip at t = +1, the upper strip at
#### t = -1. If the lower centre, with its existence radius, lies in the
#### uniqueness ball of the upper chart (or conversely), the two zeros agree
#### at ε = 0. DG is invertible along both curves ε ↦ W(ε), so they agree as
#### long as both are defined; so do the ordinary continuations in σ.
function extension_strip_junction(lower,upper,existence_lower,existence_upper)
    @assert existence_lower.success && existence_upper.success
    lower.νmax_exact == upper.νmin_exact || error("The two strips do not share a value of ν.")
    lower.h_exact == upper.h_exact || error("The two strips use different depths.")
    distance = setprecision(max(lower.bits,upper.bits)) do
        total = interval(BigFloat,0)
        for k = 1:max(lower.K0,upper.K0)+2
            a = k<=lower.K0+2 ? lower.W_cheb[k](interval(BigFloat,-1),interval(BigFloat,1)) : interval(BigFloat,0)
            b = k<=upper.K0+2 ? upper.W_cheb[k](interval(BigFloat,-1),interval(BigFloat,-1)) : interval(BigFloat,0)
            total += interval(BigFloat,k<=2 ? 1 : 2*(k-1))*abs(a-b)
        end
        interval(Float64,total)
    end
    @assert isguaranteed(distance)
    forward = sup(distance+interval(existence_lower.r)) < inf(interval(existence_upper.rp))
    backward = sup(distance+interval(existence_upper.r)) < inf(interval(existence_lower.rp))
    return (;success=forward||backward,distance,forward,backward,ν=lower.νmax_exact)
end

#### Glue the panels at common mass, including the end of the local chart.
function extension_strip_bounds(strip,local_sheet,panels)
    @assert length(panels)==strip.npanels
    profile = extension_local_profile(local_sheet.candidate,strip)
    local_radius = profile.error_factor*local_sheet.existence.r
    distance = full_surface_edge_distance(profile,panels[1].candidate;sleft=1,sright=-1)
    total = distance+interval(Float64,local_radius)
    @assert isguaranteed(total) && sup(total) < panels[1].existence.rp

    joins = [full_surface_glue_edges(panels[i].candidate,panels[i+1].candidate,
        panels[i].existence,panels[i+1].existence) for i = 1:strip.npanels-1]
    @assert all(j.success for j in joins)

    geometries = [local_sheet.geometry ; [p.geometry for p in panels]]
    return (;Y_upper=maximum(p.bounds.Y for p in panels),
        Z1_upper = maximum(p.bounds.Z1 for p in panels),
        Z2_upper = maximum(p.bounds.Z2 for p in panels),
        normA_upper = maximum(p.bounds.normA for p in panels),
        radius_upper = maximum(sup(p.existence.r) for p in panels),
        uniqueness_lower = minimum(p.existence.rp for p in panels),
        height_lower = minimum(g.height_lower for g in geometries),
        bernoulli_lower = minimum(g.bernoulli_lower for g in geometries),
        jacobian_lower = minimum(g.jacobian_lower for g in geometries),
        fundamental_lower = local_sheet.existence.αlower,
        local_physical_radius_upper = sup(local_radius),
        join_distance_upper = maximum(sup(j.distance) for j in joins),
        junction_distance_upper = sup(distance),junction_total_upper=sup(total),
        overhang_upper = panels[strip.overhang_panel].geometry.overhang_upper,
        crossing_coordinate_upper = panels[end].geometry.crossing_coordinate_upper,
        rectangles = local_sheet.bounds.rectangles+sum(p.bounds.rectangles for p in panels))
end

function proof_strip(name,boxes=extension_boxes())
    strip = strip_definition(name)
    local_sheet = proof_chart(name,0,boxes)
    panels = [proof_chart(name,i,boxes) for i = 1:strip.npanels]
    bounds = extension_strip_bounds(strip,local_sheet,panels)
    println("\nBOUNDS on strip $name")
    for (key,value) in pairs(bounds)
        println("    ",key," = ",value)
    end
    println("Existence, geometry and all junctions proved on $(strip.ν0) ≤ ν ≤ $(strip.ν1).")
    return (;candidate=local_sheet.candidate,existence=local_sheet.existence,bounds)
end

function proof_extension()
    boxes = extension_boxes()
    previous = proof_baseline()
    bounds = NamedTuple[previous.bounds]
    for name in ("S1","S2","S3","S4")
        current = proof_strip(name,boxes)
        junction = extension_strip_junction(previous.candidate,current.candidate,
            previous.existence,current.existence)
        @assert junction.success
        println("Junction at ν = $(junction.ν) proved, distance ≤ ",sup(junction.distance))
        push!(bounds,current.bounds)
        previous = current
    end
    println("\nBOUNDS over all five strips, 0 ≤ ν ≤ 1/6")
    for key in (:Y_upper,:Z1_upper,:Z2_upper,:local_physical_radius_upper,:junction_total_upper,
                :overhang_upper,:crossing_coordinate_upper)
        println("    ",key," = ",maximum(b[key] for b in bounds))
    end
    for key in (:height_lower,:bernoulli_lower,:jacobian_lower,:fundamental_lower)
        println("    ",key," = ",minimum(b[key] for b in bounds))
    end
    println("Existence, geometry and all junctions proved on 0 ≤ ν ≤ 1/6.")
    return bounds
end
