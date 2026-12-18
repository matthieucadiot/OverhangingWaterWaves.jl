#### Tensor Chebyshev proof and comparisons with the surface theorem.

function proof_surface(candidate,boxes;local_chart=false,verbose=false)
    setprecision(candidate.bits)
    check_approximation(candidate,local_chart ? :W_cheb : :U_cheb)
    residual = local_chart ? local_residual(candidate) : full_surface_residual(candidate)
    if local_chart
        expected = Chebyshev(4*candidate.N[1]+6) ⊗
            Chebyshev(max(4*candidate.N[2],3*candidate.N[2]+2,candidate.N[2]+2))
        @assert residual.K == 4*candidate.K0 && length(residual.G_cheb) == 4*candidate.K0+2
        @assert all(space(p)==expected && all(isguaranteed,coefficients(p)) for p in residual.G_cheb)
    else
        surface_check_residual(candidate,residual)
    end
    targets = surface_radii_targets(candidate,!local_chart)
    records = NamedTuple[]
    for (i,(s,t)) in enumerate(boxes)
        verbose && println("  proof rectangle ",i,"/",length(boxes))
        B = local_chart ? proof_local_box(candidate,s,t;residual,r0=I"1e-4",verbose) :
            full_proof_patch(candidate,s,t;residual,r0=I"1e-4",verbose)
        printed_radii = check_surface_radii(B,targets)
        record = check_surface_record((;box=((inf(s),sup(s)),(inf(t),sup(t))),depth=0,bounds=B,printed_radii))
        if local_chart
            @assert isguaranteed(B.Z11q) && sup(B.Z11q)<=sup(B.Z11)
        else
            Qcolumn = full_surface_q_column_bound(candidate,s,t)
            @assert sup(Qcolumn.bound)<=sup(B.Z11)
        end
        push!(records,record)
    end
    existence = local_chart ? local_glue_boxes(candidate,records) :
        merge(surface_glue_records(records;radius=I"1e-7"),(;boxes=records))
    @assert existence.success
    comparisons = [record.printed_radii for record in records]
    printed_radii = (;targets,
        pminus_max = maximum(sup(c.lower.p) for c in comparisons),
        qminus_max = maximum(sup(c.lower.q) for c in comparisons),
        pplus_max = maximum(sup(c.upper.p) for c in comparisons),
        qplus_max = maximum(sup(c.upper.q) for c in comparisons))
    existence = merge(existence,(;r=targets.rminus,printed_radii))
    if local_chart
        α = surface_polynomial_range(candidate.W_cheb[3],interval(-1,1),interval(-1,1))
        αlower = inf(α-interval(BigFloat,existence.r)/interval(BigFloat,4))
        @assert αlower>0
        existence = merge(existence,(;αlower))
    end
    return existence
end


function check_surface_record(record)
    surface_check_patch(record)
    bounds = record.bounds
    bounds.guaranteed && bounds.winding.success && bounds.winding.winding == 0 &&
        bounds.winding.method == :affine_homotopy &&
        isguaranteed(bounds.winding.homotopy_defect) && sup(bounds.winding.homotopy_defect) < 1 ||
        error("A proof rectangle lacks its verified tail index.")
    return record
end

#### These are the radii and rounded margins printed in the paper. They are
#### targets for new interval inequalities, not imported proof bounds.
function surface_radii_targets(candidate, ordinary)
    if ordinary
        index = Int(50*candidate.σ0_exact)
        1 <= index <= 9 || error("Unknown ordinary panel for the printed radii.")
        lower = (I"8.8974e-9",I"1.1302e-9",I"2.9291e-10",I"7.3891e-10",I"5.5639e-9",
            I"4.2504e-9",I"1.4286e-9",I"3.4133e-9",I"1.1549e-8")
        upper = (I"1.1013e-6",I"2.831e-6",I"1.6236e-6",I"4.4555e-7",I"1.2763e-7",
            I"1.9929e-7",I"6.885e-7",I"3.7213e-7",I"1.3472e-7")
        return (;rminus=I"1e-7",rplus=I"1.2e-7",table_rminus=lower[index],table_rplus=upper[index],
            pminus_upper = I"-2.4805e-9",qminus_upper=I".99041")
    end
    return (;rminus=I"3.5948e-8",rplus=I"1.7e-7",table_rminus=nothing,table_rplus=nothing,
        pminus_upper = I"-1.0876e-9",qminus_upper=I".85972")
end

function surface_radius_test(bounds,r)
    surface_patch_radius_valid(bounds,r) || error("A printed radius is not validated on this rectangle.")
    p = interval(sup(bounds.Y)) - (interval(1)-interval(sup(bounds.Z1)))*r +
        interval(sup(bounds.Z2))*r^2/interval(2)
    q = interval(sup(bounds.Z1)) + interval(sup(bounds.Z2))*r
    return (;radius=r,p,q)
end

function check_surface_radii(bounds,targets)
    lower = surface_radius_test(bounds,targets.rminus)
    upper = surface_radius_test(bounds,targets.rplus)
    sup(lower.p) <= inf(targets.pminus_upper) && sup(lower.q) <= inf(targets.qminus_upper) ||
        error("The printed common-radius p/q margin was not reproduced.")
    table_lower = targets.table_rminus === nothing ? nothing :
        surface_radius_test(bounds,targets.table_rminus)
    table_upper = targets.table_rplus === nothing ? nothing :
        surface_radius_test(bounds,targets.table_rplus)
    return (;lower,upper,table_lower,table_upper)
end


function check_local_parameters(candidate)
    candidate.h_exact == 2 && candidate.σ0_exact == 1//50 && candidate.νmax_exact == 1//25 ||
        error("Incorrect exact local parameter domain.")
    candidate.parameterization == :desingularized_pitchfork || error("Incorrect local coordinates.")
    h = interval(BigFloat,2)
    τ = tanh(h)
    λ1 = (τ+sqrt(τ^2+interval(BigFloat,4//25)*τ))/interval(BigFloat,2)
    for (actual,expected) in ((candidate.h,h),(candidate.τ,τ),(candidate.λ0,τ),
            (candidate.λ1,λ1),(candidate.εmax,sqrt(interval(BigFloat,1//50))),
            (candidate.σ0,interval(BigFloat,1//50)))
        isguaranteed(actual) && isguaranteed(expected) &&
            issubset_interval(expected,actual) ||
            error("Local parameter enclosure mismatch.")
    end
    return true
end

function check_surface_geometry(panels,edges,local_sheet,junction)
    geometries = Any[panel.geometry for panel in panels]
    push!(geometries,local_sheet.geometry)
    Y_upper = maximum(sup(record.bounds.Y) for panel in panels for record in panel.existence.boxes)
    Z1_upper = maximum(sup(record.bounds.Z1) for panel in panels for record in panel.existence.boxes)
    Z2_upper = maximum(sup(record.bounds.Z2) for panel in panels for record in panel.existence.boxes)
    height_lower = minimum(record.bounds.η_lower for geometry in geometries for record in geometry.boxes)
    bernoulli_lower = minimum(record.bounds.bernoulli_lower for geometry in geometries for record in geometry.boxes)
    jacobian_lower = minimum(record.bounds.jacobian_lower for geometry in geometries for record in geometry.boxes)
    overhang = only(filter(edge -> edge.kind == :physical_overhang,edges)).result
    crossing = only(filter(edge -> edge.kind == :crossing,edges)).result
    overhang_upper = maximum(record.bounds.ξx_witness_upper for record in overhang.boxes)
    crossing_coordinate_upper = maximum(sup(interval(record.bounds.ξ_witness_upper)+interval(π))
        for record in crossing.boxes)
    fundamental_lower = local_sheet.existence.αlower
    local_physical_radius_upper = sup(local_sheet.physical_radius)
    junction_distance_upper = sup(junction.distance)
    junction_total_upper = sup(junction.total)
    for (value,target) in ((height_lower,I".74779"),(bernoulli_lower,I".74201"),
            (jacobian_lower,I".0018844"),(fundamental_lower,I"2.3050"))
        isfinite(value) && value > sup(target) || error("A printed geometric lower bound was not reproduced.")
    end
    for (value,target) in ((overhang_upper,I"-.081598"),(crossing_coordinate_upper,I"-.1037"))
        isfinite(value) && value < inf(target) || error("A printed geometric witness bound was not reproduced.")
    end
    for (value,target) in ((local_physical_radius_upper,I"5.084e-9"),
            (junction_distance_upper,I"2.723e-12"),(junction_total_upper,I"5.087e-9"),
            (Y_upper,I"1.6132e-9"),(Z1_upper,I".95569"),(Z2_upper,I"1.176e6"))
        isfinite(value) && value <= inf(target) || error("A printed chart-error bound was not reproduced.")
    end
    return (;Y_upper,Z1_upper,Z2_upper,height_lower,bernoulli_lower,jacobian_lower,overhang_upper,crossing_coordinate_upper,
        fundamental_lower,local_physical_radius_upper,junction_distance_upper,junction_total_upper)
end

#### Proof of Theorem 9.5 on 0 ≤ ν ≤ 1/25, including the limit ν = 0.
function proof_baseline_local()
    setprecision(160)
    #### The local chart removes the bifurcation singularity at ε = 0.
    local_file = joinpath(@__DIR__,"U_local.jld2")
    W_cheb = load(local_file,"W_cheb") ; W_parameters = load(local_file,"parameters")
    W = (;W_cheb,W_parameters...) ; local_boxes = load(local_file,"proof_boxes")
    @assert W.K0 == 24 && W.N == (20,12) && length(local_boxes) == 19
    check_local_parameters(W)
    local_existence = proof_surface(W,local_boxes;local_chart=true)
    local_profile = local_physical_candidate(W)
    local_radius = local_profile.error_factor*local_existence.r
    @assert sup(local_radius)<=inf(I"1e-6")
    local_geometry = complete_geometry_cover(local_profile,I"1e-6";kind=:graph,
        initial_subdivisions = (8,1),verbose=false)
    @assert local_geometry.success
    local_sheet = (;candidate=W,existence=local_existence,physical_candidate=local_profile,
        physical_radius = local_radius,geometry=local_geometry)
    @show local_existence.r local_existence.rp local_radius
    return local_sheet
end

#### On an ordinary panel use σ as the continuation parameter.
function proof_baseline_panel(i)
    N = (12,12) ; K0 = (32,32,40,48,48,60,60,72,72)
    ν0 = 0//1 ; ν1 = 1//25
    setprecision(160)
    σ0 = i//50 ; σ1 = (i+1)//50
    file = joinpath(@__DIR__,"data","U_"*lpad(string(i),2,'0')*".jld2")
    U_cheb = load(file,"U_cheb") ; parameters = load(file,"parameters")
    U = (;U_cheb,parameters...) ; boxes = load(file,"proof_boxes")
    @assert U.N == N && U.K0 == K0[i]
    @assert U.σ0_exact == σ0 && U.σ1_exact == σ1 && U.h_exact == 2
    @assert U.ν0_exact == ν0 && U.ν1_exact == ν1
    @assert length(boxes) == (24,16,16,16,19,26,32,32,32)[i]
    full_surface_check_parameters(U)
    println("\nEXISTENCE PROOF on σ ∈ [",σ0,", ",σ1,"]")
    existence = proof_surface(U,boxes)
    @assert sup(existence.r)<=inf(I"1e-6")
    @show existence.rm existence.rp
    kind = i<=7 ? :physical : :crest_safe
    G = complete_geometry_cover(U,I"1e-6";kind,verbose=false)
    @assert G.success
    return (;index=i,candidate=U,existence,geometry=G)
end

function baseline_junctions(local_sheet,panels)
    local_profile = local_sheet.physical_candidate
    local_radius = local_sheet.physical_radius
    #### Uniqueness identifies neighbouring panels at the same parameter.
    joins = [full_surface_glue_edges(panels[i].candidate,panels[i+1].candidate,
        panels[i].existence,panels[i+1].existence) for i = 1:8]
    @assert all(join.success for join in joins)
    for i = 1:8
        left = surface_radii_targets(panels[i].candidate,true)
        right = surface_radii_targets(panels[i+1].candidate,true)
        @assert sup(joins[i].distance+left.table_rminus)<inf(right.table_rplus)
        @assert sup(joins[i].distance)<=inf(I"1.135e-11")
    end
    distance = full_surface_edge_distance(local_profile,panels[1].candidate;sleft=1,sright=-1)
    total = distance+interval(Float64,local_radius)
    @assert sup(total)<panels[1].existence.rp
    junction = (;distance,total)
    return junction
end

function baseline_edges(panels)
    #### A physical overhanging wave at σ = 4/25 and a crossing at σ = 1/5.
    edges = NamedTuple[]
    for (i,kind) in ((7,:physical_overhang),(9,:crossing))
        G = complete_geometry_cover(panels[i].candidate,I"1e-6";kind,
            domain = ((1.0,1.0),(-1.0,1.0)),initial_subdivisions=(1,1),verbose=false)
        @assert G.success
        push!(edges,(;index=i,kind,result=G))
    end
    return edges
end

#### Identify the γ = -5 edge with the fixed-vorticity branch.
function fixed_junction(panel,fixed_local)
    setprecision(256)
    W_fixed = fixed_local.candidate
    first_panel = panel.candidate
    fixed_profile = original_local_public_state(W_fixed,fixed_local.provenance)
    σ = W_fixed.h*W_fixed.λ0-W_fixed.h^2/interval(BigFloat,2)+interval(BigFloat,1//50)
    s = (interval(BigFloat,2)*σ-first_panel.σ0-first_panel.σ1)/(first_panel.σ1-first_panel.σ0)
    @assert -1<inf(s)<=sup(s)<1
    edge_distance = interval(BigFloat,0)
    for k = 1:max(fixed_profile.K0,first_panel.K0)+2
        a = k<=fixed_profile.K0+2 ? fixed_profile.U_cheb[k](interval(BigFloat,1),interval(BigFloat,0)) : interval(BigFloat,0)
        b = k<=first_panel.K0+2 ? first_panel.U_cheb[k](s,interval(BigFloat,1)) : interval(BigFloat,0)
        edge_distance += interval(BigFloat,k<=2 ? 1 : 2*(k-1))*abs(a-b)
    end
    edge_error = interval(Float64,fixed_local.provenance.physical_epsilon_max*
        interval(BigFloat,fixed_local.physical_radius))
    @assert sup(edge_distance+interval(BigFloat,edge_error)) < panel.existence.rp
    return (;edge_distance,edge_error)
end

function proof_baseline()
    println("\nSURFACE OF GLOBAL BRANCHES on 0 ≤ ν ≤ 1/25, 0 ≤ σ ≤ 1/5")
    local_sheet = proof_baseline_local()
    panels = [proof_baseline_panel(i) for i = 1:9]
    junction = baseline_junctions(local_sheet,panels)
    edges = baseline_edges(panels)
    bounds = check_surface_geometry(panels,edges,local_sheet,junction)

    #### Recompute the fixed-vorticity local branch from its coefficients.
    setprecision(256)
    fixed_file = joinpath(@__DIR__,"..","main_branch","U_local.jld2")
    V_cheb = load(fixed_file,"V_cheb") ; W_fixed_cheb = load(fixed_file,"W_cheb")
    fixed_parameters = load(fixed_file,"parameters")
    W_fixed = (;W_cheb=W_fixed_cheb,fixed_parameters...)
    fixed_provenance = (;original_V_cheb=V_cheb,original_K=100,original_N=8)
    fixed_local = proof_local_branch(W_fixed,fixed_provenance,load(fixed_file,"proof_boxes"))
    fixed = fixed_junction(panels[1],fixed_local)
    setprecision(160)
    println("\nBOUNDS on the first strip")
    for (name,value) in pairs(merge(bounds,fixed))
        println("    ",name," = ",value)
    end
    println("Existence, geometry and all junctions proved on 0 ≤ ν ≤ 1/25.")
    return (;candidate=local_sheet.candidate,existence=local_sheet.existence,bounds)
end
