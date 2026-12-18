#### Existence, geometry and endpoint comparisons for the branch at γ = -5.


include(joinpath(@__DIR__,"..","local_branch","list_fct_branch.jl"))


function check_branch_parameters(candidate)
    i = Int(-10*candidate.m0_exact)
    1<=i<=9 && candidate.m1_exact==-(i+1)//10 && candidate.N==(12,0) || error("Incorrect original ordinary interval.")
    candidate.h_exact==2 && candidate.ν0_exact==candidate.ν1_exact==1//25 || error("Incorrect original ordinary physical constants.")
    isguaranteed(candidate.h) && inf(candidate.h)<=2<=sup(candidate.h) || error("Incorrect original ordinary height.")
    S = Chebyshev(1)⊗Chebyshev(0)
    expectedμ = Sequence(S,[interval(BigFloat,(candidate.m0_exact+candidate.m1_exact)/10),
        interval(BigFloat,(candidate.m1_exact-candidate.m0_exact)/20)])
    expectedν = Sequence(Chebyshev(0)⊗Chebyshev(0),[interval(BigFloat,1//25)])
    for (a,b) in ((candidate.mu_cheb,expectedμ),(candidate.nu_cheb,expectedν))
        space(a)==space(b) && all(isguaranteed(x)&&issubset_interval(y,x) for (x,y) in zip(coefficients(a),coefficients(b))) || error("Incorrect original ordinary equation map.")
    end
    true
end

function proof_branch(candidate,boxes;verbose=false)
    setprecision(candidate.bits)
    check_approximation(candidate)
    check_branch_parameters(candidate)
    residual = full_surface_residual(candidate)
    surface_check_residual(candidate,residual)
    records = NamedTuple[]
    for (i,(s,t)) in enumerate(boxes)
        b = full_proof_patch(candidate,s,t;residual,verbose)
        b.success || error("The branch proof failed on rectangle $i.")
        push!(records,(;box=((inf(s),sup(s)),(inf(t),sup(t))),depth=0,bounds=b))
    end
    existence = surface_glue_records(records)
    existence.success || error("The branch proof rectangles do not cover and glue.")
    scalar_columns = audit_scalar_columns(candidate,records)
    return (;candidate,residual,records,existence,scalar_columns)
end


#### Prove existence and classify each subinterval using the same radius.
function proof_segment(i)
    setprecision(160)
    file = joinpath(@__DIR__,"data","U_"*lpad(string(i),2,'0')*".jld2")
    U_cheb,parameters,boxes = load(file,"U_cheb","parameters","proof_boxes")
    U = (;U_cheb,parameters...)
    @assert U.K0 == 80 && U.N == (12,0)
    @assert U.m0_exact == -i//10 && U.m1_exact == -(i+1)//10
    B = proof_branch(U,boxes)
    for task in branch_geometry_tasks(i)
        G = complete_geometry_cover(U,interval(B.existence.r);kind=task.kind,
            domain = (task.s,(-1.0,1.0)),initial_subdivisions=(8,1),dx=.01,
            max_depth = 22,max_attempts=4096,verbose=false)
        @assert G.success && branch_geometry_cover_verified(G)
    end
    return B
end


function proof_transition(proof,kind;dx=.003,max_attempts=64,max_depth=10)
    candidate = proof.candidate ; residual = proof.residual ; r = interval(proof.existence.r)
    i = kind==:graph ? 6 : kind==:touching ? 8 : error("Choose :graph or :touching.")
    candidate.m0_exact==-i//10 || error("Wrong ordinary candidate for this transition.")
    mlo,mhi = kind==:graph ? (-698//1000,-6707//10000) : (-8884//10000,-8781//10000)
    window = kind==:graph ? (-1.95,-1.1) : (-1.3,-.55)
    domain = (inf(interval(Float64,branch_s(i,mhi))),sup(interval(Float64,branch_s(i,mlo))))
    pending = [(domain,0)] ; boxes = NamedTuple[] ; unresolved = NamedTuple[] ; attempts = 0
    while !isempty(pending)&&attempts<max_attempts
        (a,z),depth=pop!(pending) ; sI = interval(a,z) ; attempts += 1
        b = branch_derivative_box(candidate,residual,sI,r)
        test = b.success ? branch_spatial_tests(candidate,b.derivative_candidate,sI,r,b.error,window,kind;dx) : nothing
        if b.success && test!==nothing && test.success
            push!(boxes,(;s=(a,z),bounds=merge(b,(;derivative_candidate=nothing)),test))
        elseif depth>=max_depth
            push!(unresolved,(;s=(a,z),bounds=b,test))
        else
            c = (a+z)/2
            push!(pending,((c,z),depth+1)) ; push!(pending,((a,c),depth+1))
        end
    end
    cursor = domain[1]
    for b in sort(boxes;by=x->x.s[1])
        b.s[1]==cursor || error("Transition cover has a gap.")
        cursor = b.s[2]
    end
    success = isempty(pending)&&isempty(unresolved)&&cursor==domain[2]
    success || error("Native ordinary unique-transition proof remains incomplete.")
    printed_lower = kind==:graph ? I".329" : I".521"
    minimum(b.test.inside_lower for b in boxes)>sup(printed_lower) || error("The printed physical mixed-derivative lower bound failed.")
    result = (;success,kind,domain,mlo,mhi,window,r,boxes,complete=true)
    return result
end

function check_branch_table(proofs)
    length(proofs)==9 || error("Nine fresh ordinary proofs are required.")
    targets = (
        (I"8.69436e-11",I"8.29599e-1",I"9.22547e4",I"1.43775e2",I"1.61463e-8",I"1.66236e-6"),
        (I"4.51118e-13",I"2.67353e-1",I"1.39097e5",I"1.47838e2",I"1.94824e-11",I"4.74044e-6"),
        (I"1.91569e-14",I"1.44342e-1",I"2.03283e5",I"1.56546e2",I"7.08388e-13",I"3.78827e-6"),
        (I"4.27812e-15",I"1.14345e-1",I"2.88881e5",I"1.66918e2",I"1.52839e-13",I"2.75923e-6"),
        (I"4.73800e-15",I"1.42159e-1",I"4.00830e5",I"1.78349e2",I"1.74757e-13",I"1.92614e-6"),
        (I"1.16869e-14",I"1.82425e-1",I"5.44923e5",I"1.90555e2",I"4.52290e-13",I"1.35031e-6"),
        (I"2.08883e-14",I"2.28985e-1",I"7.27807e5",I"2.03382e2",I"8.57208e-13",I"9.53430e-7"),
        (I"4.92438e-14",I"2.82120e-1",I"9.57098e5",I"2.16739e2",I"2.17043e-12",I"6.75053e-7"),
        (I"4.18649e-13",I"3.42087e-1",I"1.24157e6",I"2.30586e2",I"2.01339e-11",I"4.76913e-7"))
    rows = NamedTuple[]
    for (i,(proof,target)) in enumerate(zip(proofs,targets))
        Y,Z1,Z2,normA,rphysical,R = target
        @assert proof.scalar_columns.success && length(proof.scalar_columns.checks)==length(proof.records)
        @assert all(c -> c.dominated && isguaranteed(c.q) && isguaranteed(c.Z11),proof.scalar_columns.checks)
        for record in proof.records
            b = record.bounds
            @assert b.winding.success && b.winding.winding == 0 && sup(R) ≤ inf(b.r0)
            all(sup(getproperty(b,name))<=inf(bound) for (name,bound) in
                ((:Y,Y),(:Z1,Z1),(:Z2,Z2),(:normA,normA))) || error("Fresh ordinary bounds exceed printed table row $i.")
        end
        r = rphysical/interval(25)
        p(ρ)=Y-(interval(1)-Z1)*ρ+Z2*ρ^2/interval(2)
        q(ρ)=Z1+Z2*ρ
        all(sup(p(ρ))<0 && sup(q(ρ))<1 for ρ in (r,R)) || error("Printed table row $i endpoint inequality failed.")
        push!(rows,(;index=i,Y,Z1,Z2,normA,normalized_radius=r,physical_radius=rphysical,physical_uniqueness=R,
            pminus = p(r),qminus=q(r),pplus=p(R),qplus=q(R)))
    end
    joins = NamedTuple[]
    for i = 1:8
        d = full_surface_edge_distance(proofs[i].candidate,proofs[i+1].candidate)
        total = d+rows[i].normalized_radius
        sup(total)<inf(rows[i+1].physical_uniqueness) && sup(total)<inf(I"6.463e-10") || error("Printed ordinary junction $i failed.")
        push!(joins,(;index=i,distance=d,total))
    end
    return (;success=true,rows,joins)
end


#### The branch from the bifurcation point reaches the first ordinary cell.
function local_junction(local_branch,first_panel)
    setprecision(256)
    V = original_local_public_state(local_branch.candidate,local_branch.provenance)
    d = full_surface_edge_distance(V,first_panel.candidate;sleft=1,sright=-1)
    r = interval(BigFloat,local_branch.physical_radius)
    e = interval(Float64,local_branch.provenance.physical_epsilon_max*r)
    @assert sup(d+e) < first_panel.existence.rp
    return d+e
end


#### At m = -0.85, the eighth cell is evaluated at its midpoint.
#### Use the same rescaling of Q on both sides and retain all Fourier modes.
function wave_junction(wave,panel)
    setprecision(384)
    @assert panel.candidate.m0_exact == -8//10 && panel.candidate.m1_exact == -9//10
    U = wave.candidate.U_cheb ; V = panel.candidate.U_cheb
    z = interval(BigFloat,0)
    distance = z
    for k = 1:max(length(U),length(V))
        a = k <= length(U) ? U[k](z,z) : z
        b = k <= length(V) ? V[k](z,z) : z
        distance += interval(BigFloat,k<=2 ? 1 : 2*(k-1))*abs(a-b)
    end
    total = distance + interval(BigFloat,wave.r⁻)
    @assert sup(total) < panel.existence.rp
    return total
end


function show_branch_bounds(branch,table)
    println("\nGLOBAL BRANCH at γ = -5")
    println("Upper bounds in the rescaled equation and radii in physical variables")
    for (B,row) in zip(branch,table.rows)
        U = B.candidate
        println("\nm ∈ [",U.m1_exact,", ",U.m0_exact,"]")
        for field in (:Y,:Z1,:Z2,:normA)
            value = maximum(sup(getproperty(b.bounds,field)) for b in B.records)
            println("    ",field," ≤ ",value)
        end
        println("    r⁻ = ",row.physical_radius,"    r⁺ = ",row.physical_uniqueness)
    end
    println("\nLargest ordinary junction distance including the existence radius ≤ ",
        maximum(sup(j.total) for j in table.joins))
end
