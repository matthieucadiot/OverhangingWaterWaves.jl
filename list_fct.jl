using RadiiPolynomial, IntervalArithmetic, LinearAlgebra, JLD2
import Arblib
using Logging

global_logger(ConsoleLogger(stderr, Logging.Warn))
BLAS.set_num_threads(1)

#### Fourier equations and strip differentiation.
function cos2exp(a)
    N = size(a)[1]-1
    return Sequence(Fourier(N,interval(1)), vec([reverse(a[1:N]); a[0:N]]))
end


function sin2exp(a)
    K = order(space(a))
    ii = complex(interval(0),interval(1))
    return Sequence(Fourier(K,interval(1)),[ii*reverse(a[1:K]);zero(ii);-ii*a[1:K]])
end


function Dy_op_inv(Sc,d::Interval{Float64})
    K0 = order(Sc)
    dn = interval.(1:K0)
    dn = [d ; interval(1) ./ dn]
    return  LinearOperator(Sc, Sc, Diagonal( dn ))
end


function Dy_op_1D(Sc,d::Interval{Float64})
    K = order(Sc)
    dn = interval.(1:K)
    dn = [interval(1)/d ; dn.*coth.(d*dn)]

    return LinearOperator(Sc, Sc, Diagonal( dn ))
end


function Dy_fct_1D(U,d::Interval{Float64})
    Sc = space(U)
    K = order(Sc)
    dn = interval.(1:K)
    dn = [interval(1)/d ; dn.*coth.(d*dn)]
    return dn.*U
end


#### extended precision version, used only for the residual in the Y bound
function Dy_fct_1D(U,d::Interval{BigFloat})
    Sc = space(U)
    K = order(Sc)
    dn = interval.(big.(1:K))
    dn = [interval(1)/d ; dn.*coth.(d*dn)]
    return dn.*U
end


function F_grid(m,h,γ,g,U,S,npts_)
    Tel = eltype(coefficients(U[1]))   #### Interval{Float64} or, for the extended-precision residual, Interval{BigFloat}
    T = CartesianProduct{Tuple{ParameterSpace, CosFourier{Interval{Float64}}}}
    F_grid = Vector{Sequence{T,Vector{Tel}}}(undef, npts_)
    a = [component(U[n],2) for n = 1:npts_]
    d = h
    Q = [component(U[n],1)[1] for n = 1:npts_]
    e0 = Sequence(space(a[1]), zeros(Tel, size(a[1])[1]))
    e0[0] = one(Tel)
    for n = 1:npts_
        F_grid0 = Sequence(S, zeros(Tel, order(S[2])+2))
        component(F_grid0,1)[1] .= a[n][0] - h
        component(F_grid0,2) .= project( (m[n]*Dy_fct_1D(e0,d) + interval(0.5)*γ*Dy_fct_1D(a[n]^2,d) - γ*a[n]*(Dy_fct_1D(a[n],d)))^2 - (Q[n] - interval(2)*g*a[n])*((Derivative(1)*a[n])^2 + Dy_fct_1D(a[n],d)^2), S[2])
        F_grid[n] = F_grid0
    end
    return F_grid
end


function DF_grid(m,h,γ,g,U,S,npts_)
    T = CartesianProduct{Tuple{ParameterSpace, CosFourier{Interval{Float64}}}}
    DF_grid = Vector{LinearOperator{T,T,Matrix{Interval{Float64}}}}(undef, npts_)
    a = [component(U[n],2) for n = 1:npts_]
     d = h
    Q = [component(U[n],1)[1] for n = 1:npts_]
    for n = 1:npts_
        Ma = project(Multiplication(a[n]), S, S)
        Dy = Dy_op_1D(S,d)
        C = γ*(Dy*Ma - Ma*Dy - project(Multiplication(Dy_fct_1D(a[n],d)), S, S))

        K = order(S)
        Dx = project(Derivative(1), S, SinFourier(K,interval(1)))

        e0 = Sequence(space(a[n]), interval.(zeros(size(a[n])[1])))
        e0[0] = interval(1)

        v1 = interval(2)*(m[n]*Dy*e0 + interval(0.5)γ*Dy_fct_1D(a[n]^2,d) - γ*a[n]*Dy_fct_1D(a[n],d))
        v2 = interval(2)*g*((Derivative(1)*a[n])^2 + (Dy_fct_1D(a[n],d))^2)
        v3 = -interval(2)*(Q[n] - interval(2)*g*(a[n]))*(Derivative(1)*a[n])
        v4 = -interval(2)*(Q[n] - interval(2)*g*(a[n]))*(Dy_fct_1D(a[n],d))

        DF0 = LinearOperator(ParameterSpace()×S, ParameterSpace()×S, interval.(zeros(K+2, K+2)))
        e0 = interval.(zeros(1,K+1)) ; e0[1] = interval(1.0)
        component(DF0,1,2).= e0
        component(DF0,2,1) .= - project((Dx*a[n])^2 + (Dy_fct_1D(a[n],d))^2, S)
        component(DF0,2,2) .= project(Multiplication(v1), S, S)*C + project(Multiplication(v2), S, S) + project(Multiplication(v3), SinFourier(K,1), S)*Dx + project(Multiplication(v4), S, S)*Dy
        DF_grid[n] = DF0
    end
    return DF_grid
end


#### Complete tensor polynomial arithmetic and the paper's H1 norm.

#### Rigorous tensor convolution, with the complete product support retained.
#### In particular, no pointwise residual is interpolated at the candidate
#### degree, and there is no unestimated Chebyshev or Fourier aliasing error.
function surface_mul(a,b)
    a = surface_trim(a) ; b = surface_trim(b)
    S = codomain(*,space(a),space(b))
    L = map(n -> nextpow(2,2*n+1), order(S))
    return real.(rifft!(fft(a,L).*fft(b,L),S))
end


#### Use the library zero predicate for each type of coefficient.
zero_coefficient(x::Union{Interval,Complex{<:Interval}}) = isthinzero(x)
zero_coefficient(x::Number) = iszero(x)
zero_coefficient(x::Union{Sequence,LinearOperator}) = all(zero_coefficient,coefficients(x))


#### Remove only exactly zero terminal coefficients. This is particularly
#### useful for constant test surfaces and for the affine parameter maps.
function surface_trim(a)
    S = space(a)
    N = order(S)
    length(N) in (2,3) || return a
    dims = dimensions(S)
    A = reshape(coefficients(a),dims)
    degrees = collect(N)
    for axis = 1:2
        while degrees[axis]>0 && all(zero_coefficient,selectdim(A,axis,degrees[axis]+1))
            degrees[axis] -= 1
        end
    end
    (degrees[1]==N[1] && degrees[2]==N[2]) && return a
    Snew = length(N)==2 ? Chebyshev(degrees[1])⊗Chebyshev(degrees[2]) :
        Chebyshev(degrees[1])⊗Chebyshev(degrees[2])⊗S[3]
    inds = length(N)==2 ? (1:degrees[1]+1,1:degrees[2]+1) :
        (1:degrees[1]+1,1:degrees[2]+1,1:dims[3])
    return Sequence(Snew,vec(copy(A[inds...])))
end


function surface_parameter_polynomials(candidate)
    hasproperty(candidate,:mu_cheb) && hasproperty(candidate,:nu_cheb) ||
        throw(ArgumentError("supply both mu_cheb and nu_cheb"))
    tensor(p) = space(p) isa Chebyshev ?
        Sequence(Chebyshev(0)⊗space(p),interval.(BigFloat,coefficients(p))) :
        interval.(BigFloat,p)
    return surface_trim(tensor(candidate.mu_cheb)),surface_trim(tensor(candidate.nu_cheb))
end


#### Supremum enclosure of one scalar polynomial on a box.  The coefficient
#### norm also gives a bound on [-1,1]² and prevents interval recurrence growth
#### from making a large box unusable.
function surface_polynomial_range(p,sI,tI)
    val = p(sI,tI)
    bound = sup(norm(p,1))
    y = intersect_interval(val,interval(-bound,bound))
    isempty_interval(y) && error("The Chebyshev evaluation and its norm bound are disjoint.")
    return y
end


function surface_enclosure(U_cheb,sI,tI)
    return interval.(Float64,[surface_polynomial_range(p,sI,tI) for p in U_cheb])
end


function surface_residual_norm(residual,sI,tI)
    surface_check_residual_scope(residual,sI,tI)
    β = abs(surface_polynomial_range(residual.mean,sI,tI))
    for k = 0:residual.K
        β += interval(k==0 ? 1 : 2)*abs(surface_polynomial_range(residual.f[k+1],sI,tI))
    end
    return interval(Float64,β)
end


function surface_check_residual_scope(residual,sI,tI)
    if hasproperty(residual,:point_only) && residual.point_only
        hasproperty(residual,:parameter_domain) || throw(ArgumentError("A point residual must declare its parameter domain."))
        domain = residual.parameter_domain
        isequal_interval(sI,interval(domain[1]...)) && isequal_interval(tI,interval(domain[2]...)) ||
            throw(ArgumentError("A point-only residual cannot certify this parameter box."))
    end
    return nothing
end


#### Weighted ℓ¹ operator norm, with optional removal of finite rows/columns.
#### These are exactly the Fourier weights used by norm_op_grid.
function surface_norm_op(A; firstrow=1,firstcol=1)
    C = coefficients(A)
    wr = fill(interval(2),size(C,1)) ; wc = fill(interval(0.5),size(C,2))
    wr[1] = interval(1) ; wc[1] = interval(1)
    if codomain(A) isa CartesianProduct
        wr[2] = interval(1)
    end
    if domain(A) isa CartesianProduct
        wc[2] = interval(1)
    end
    return opnorm(wr[firstrow:end].*C[firstrow:end,firstcol:end].*wc[firstcol:end]',1)
end


#### CosFourier's ℓ¹ norm already counts nonzero modes twice.  Thus the
#### H₁ weight |a₀|+2∑(k+1)|a_k| is obtained by multiplying by k+1 here.
#### Keep these local: the historical branch D0 routines contain an extra 2.
function surface_D0_op(S; inverse=false)
    cartesian = S isa CartesianProduct
    K = order(cartesian ? S[2] : S)
    d = interval.(1:K+1)
    cartesian && (d=[interval(1);d])
    inverse && (d=inv.(d))
    return LinearOperator(S,S,Diagonal(d))
end


surface_D0_inv_op(S) = surface_D0_op(S;inverse=true)


surface_D0_fct(a) = surface_D0_op(space(a))*a


#### Certified winding of the finite Laurent symbol.  Each curved cell and
#### its polygon chord lie in the same open coordinate half-plane, providing
#### a homotopy avoiding zero. Polygon vertices are exact dyadic numbers;
#### their positive-real-axis crossings are counted with interval arithmetic.
function surface_winding_zero(w; n=128,maxn=8192)
    while n ≤ maxn
        x = [-interval(π)+interval(2)*interval(π)*interval(j)/interval(n) for j = 0:n]
        vals = [w(x[j]) for j = 1:n]
        vertices = [complex(mid(real(z)),mid(imag(z))) for z in vals]
        push!(vertices,vertices[1])
        resolved = true
        for j = 1:n
            z = w(interval(inf(x[j]),sup(x[j+1])))
            z0 = vertices[j] ; z1 = vertices[j+1]
            separated = (inf(real(z))>0 && real(z0)>0 && real(z1)>0) ||
                        (sup(real(z))<0 && real(z0)<0 && real(z1)<0) ||
                        (inf(imag(z))>0 && imag(z0)>0 && imag(z1)>0) ||
                        (sup(imag(z))<0 && imag(z0)<0 && imag(z1)<0)
            if !separated
                resolved = false
                break
            end
        end
        if resolved
            winding = 0
            for j = 1:n
                z0,z1 = vertices[j],vertices[j+1]
                y0,y1 = imag(z0),imag(z1)
                direction = y0≤0<y1 ? 1 : y1≤0<y0 ? -1 : 0
                if direction != 0
                    crossing = (interval(real(z0))*interval(y1)-interval(real(z1))*interval(y0))/(interval(y1)-interval(y0))
                    if inf(crossing)>0
                        winding += direction
                    elseif !(sup(crossing)<0)
                        resolved = false
                        break
                    end
                end
            end
            resolved && return (success=winding==0,winding=winding,n=n)
        end
        n *= 2
    end
    return (success=false,winding=nothing,n=maxn)
end


#### Newton–Kantorovich test on one parameter rectangle.
#### Compute an existence interval in extended precision. The choices of
#### the two interior points must also reproduce the published binary radii.
function surface_radii(Y,Z1,Z2,r0)
    all(isguaranteed,(Y,Z1,Z2,r0)) || return (success=false,reason="non-guaranteed bounds")
    all(isbounded,(Y,Z1,Z2,r0)) && inf(r0)>0 || return (success=false,reason="invalid bounds")
    y,z1,z2 = interval.(sup.((Y,Z1,Z2)))
    0 ≤ sup(z1) < 1 && sup(y) ≥ 0 && sup(z2) ≥ 0 || return (success=false,reason="invalid bounds")
    R,success = interval_of_existence(interval(BigFloat,y),interval(BigFloat,z1),
        interval(BigFloat,z2),BigFloat(inf(r0)))
    success || return (success=false,reason="no interval of existence")

    #### Select the two trial radii of the archived proof. The small root
    #### is evaluated without subtracting nearly equal numbers.
    δ = interval(1)-z1
    Δ = δ^2-interval(2)*z2*y
    inf(Δ)>0 || return (success=false,reason="nonpositive discriminant")
    root = interval(2)*y/(δ+sqrt(Δ))
    ceiling = isthinzero(z2) ? inf(r0) : min(inf(r0),inf(δ/z2))
    r⁻ = max(1.125*nextfloat(sup(root)),eps(Float64)*ceiling)
    r⁺ = prevfloat(ceiling)
    0 < r⁻ < r⁺ && issubset_interval(interval(r⁻,r⁺),R) ||
        return (success=false,reason="no pair of strict radii")

    #### Arb resolves the very small gap between q(r⁺) and one.
    a,b,c = Arblib.Arb.(sup.((Y,Z1,Z2));prec=192)
    for r in (r⁻,r⁺)
        ρ = Arblib.Arb(r;prec=192)
        a - (1-b)*ρ + c*ρ^2/2 < 0 && b+c*ρ < 1 ||
            return (success=false,reason="strict radii inequalities failed")
    end
    r = interval(r⁻)
    p = y-δ*r+z2*r^2/interval(2)
    contraction = z1+z2*r
    sup(p)<0 && sup(contraction)<1 || return (success=false,reason="invalid existence radius")
    return (success=true,rm=r,rp=interval(r⁺),p=p,contraction=contraction)
end


#### Full residual on a dealiased parameter grid, retaining Fourier order4K.
#### Evaluate the original Fourier equations on a tensor Chebyshev grid.
#### U_vals, μ_vals and ν_vals come from rigorous FFTs of Chebyshev polynomials.
#### Thus each TRUE value is unchanged by either reflection θ ↦ 2π-θ.
#### One interval evaluation encloses all its reflected copies, even when
#### independently computed FFT enclosures at those nodes have different widths.
function surface_residual_values(U_vals, μ_vals, ν_vals, h, K0)
    L = size(μ_vals)
    size(ν_vals)==L || throw(DimensionMismatch("The parameter grids must agree."))
    all(v -> size(v)==L,U_vals) || throw(DimensionMismatch("The wave and parameter grids must agree."))
    npts = (L[1]÷2+1,L[2]÷2+1)
    S = ParameterSpace()×CosFourier(K0,interval(1))
    S4 = ParameterSpace()×CosFourier(4*K0,interval(1))
    values = Array{Interval{BigFloat}}(undef,L[1],L[2],4*K0+1)

    #### Direct convolution in the cosine Fourier basis.
    #### Restore the previous setting after the computation of the residual.
    previous_convolution = RadiiPolynomial.CONV_ALGORITHM[]
    try
        RadiiPolynomial.set_conv_algorithm(:sum)
        for j = 1:npts[2]
            for i = 1:npts[1]
                U = Sequence(S,[v[i,j] for v in U_vals])
                f = F_grid([μ_vals[i,j]],h,-interval(BigFloat,1),ν_vals[i,j],[U],S4,1)[1]
                values[i,j,:] .= coefficients(component(f,2))
            end
        end
    finally
        RadiiPolynomial.set_conv_algorithm(previous_convolution)
    end

    for j = 1:L[2], i = 1:L[1]
        ii = i<=npts[1] ? i : L[1]-i+2
        jj = j<=npts[2] ? j : L[2]-j+2
        if ii!=i || jj!=j
            values[i,j,:] .= values[ii,jj,:]
        end
    end
    return values
end


#### The full quartic residual, with the native Chebyshev FFT size. When the
#### final degree is a power of two, RadiiPolynomial includes the Nyquist mode
#### and divides its coefficient by two in rifft!. This avoids a factor four
#### in the two-dimensional grid. No Fourier or parameter tail is discarded.
function full_surface_residual(candidate)
    K0 = candidate.K0 ; N = candidate.N
    h = interval(BigFloat,candidate.h)
    μ,ν = surface_parameter_polynomials(candidate)
    M = order(space(μ)) ; G = order(space(ν))
    Df = ntuple(i -> max(2*max(M[i],2*N[i]),max(N[i],G[i]+N[i])+2*N[i]),2)
    Sf = Chebyshev(Df[1])⊗Chebyshev(Df[2])
    L = fft_size(Sf)
    U_vals = [real.(fft(interval.(BigFloat,p),L)) for p in candidate.U_cheb]
    μ_vals = real.(fft(μ,L)) ; ν_vals = real.(fft(ν,L))
    values = surface_residual_values(U_vals,μ_vals,ν_vals,h,K0)
    f = [real.(rifft!(complex.(copy(values[:,:,k+1])),Sf)) for k = 0:4*K0]
    return (;mean=interval.(BigFloat,candidate.U_cheb[2])-h,f,K=4*K0,μ,ν)
end


function surface_check_residual(candidate,residual)
    hasproperty(residual,:point_only) && residual.point_only &&
        error("A point-only residual cannot be used for the full parameter domain.")
    residual.K==4*candidate.K0 || error("Residual has incorrect Fourier support.")
    length(residual.f)==residual.K+1 || error("Residual is incomplete.")
    for p in [residual.mean; residual.f; residual.μ; residual.ν]
        all(isguaranteed,coefficients(p)) || error("A residual coefficient is not guaranteed.")
        all(x -> isfinite(inf(x)) && isfinite(sup(x)),coefficients(p)) ||
            error("A residual coefficient is not finite.")
    end
    return residual
end


function surface_check_patch(record)
    b = record.bounds
    b.success || error("A parameter box does not contain a successful proof.")
    all(isguaranteed,(b.Y,b.Z1,b.Z2,b.normA,b.rm,b.rp)) || error("An accepted proof contains non-guaranteed bounds.")
    isequal_interval(b.s,interval(record.box[1]...)) &&
        isequal_interval(b.t,interval(record.box[2]...)) || error("A parameter box differs from the proven domain.")
    sup(b.rm)<inf(b.rp) || error("An accepted proof has no validated radius interval.")
    return record
end


#### Reconstruct the dyadic subdivision tree. This checks exact coverage and
#### absence of overlapping interiors in O(number of boxes × tree depth).
function surface_partition_complete(boxes,domain=((-1.0,1.0),(-1.0,1.0)))
    isempty(boxes) && return false
    length(boxes)==1 && return boxes[1]==domain
    for axis = 1:2
        a,b = domain[axis] ; mid = (a+b)/2
        left = typeof(domain)[] ; right = typeof(domain)[]
        valid = true
        for box in boxes
            if box[axis][2]<=mid
                push!(left,box)
            elseif box[axis][1]>=mid
                push!(right,box)
            else
                valid = false ; break
            end
        end
        valid || continue
        dleft = axis==1 ? ((a,mid),domain[2]) : (domain[1],(a,mid))
        dright = axis==1 ? ((mid,b),domain[2]) : (domain[1],(mid,b))
        return surface_partition_complete(left,dleft) && surface_partition_complete(right,dright)
    end
    return false
end


function surface_patch_radius_valid(b,r)
    all(isguaranteed,(b.Y,b.Z1,b.Z2,r)) || return false
    sup(b.rm)<inf(r) && sup(r)<inf(b.rp) || return false
    p = interval(sup(b.Y))-(interval(1)-interval(sup(b.Z1)))*r+interval(sup(b.Z2))*r^2/interval(2)
    q = interval(sup(b.Z1))+interval(sup(b.Z2))*r
    return sup(p)<0 && sup(q)<1
end


function surface_glue_records(records;radius=nothing,domain=((-1.0,1.0),(-1.0,1.0)))
    covered = surface_partition_complete([record.box for record in records],domain)
    covered || return (;success=false,covered=false,glued=false,reason="parameter coverage is incomplete")
    foreach(surface_check_patch,records)
    rm = maximum(sup(record.bounds.rm) for record in records)
    rp = minimum(inf(record.bounds.rp) for record in records)
    nextfloat(rm)<rp || return (;success=false,covered=true,glued=false,reason="no common uniqueness radius",rm,rp)
    r = radius===nothing ? interval(min(max(nextfloat(rm),1.125rm),prevfloat(rp))) : radius
    all(surface_patch_radius_valid(record.bounds,r) for record in records) ||
        return (;success=false,covered=true,glued=false,reason="common radius is not validated on every box",rm,rp,r)
    return (;success=true,covered=true,glued=true,rm,rp,r)
end


#### Appendix A.2. These coefficients are scalars, Fourier sequences or
#### operators. Their products below are polynomial identities. All scalar
#### intervals, including the remainder coefficients, use IntervalArithmetic.
#### Quadratic models in the two shared parameter increments.
#### All remainders below are interval enclosures; no Taylor term is discarded.
#### Keeping Δs and Δt symbolic until after preconditioning preserves the
#### correlations between the Fourier coefficients along the candidate surface.

mutable struct FullTaylorBox
    s::Interval{Float64}
    t::Interval{Float64}
    cs::Interval{Float64}
    ct::Interval{Float64}
    Δs::Interval{Float64}
    Δt::Interval{Float64}
end


function FullTaylorBox(sI,tI)
    s = interval(Float64,sI) ; t = interval(Float64,tI)
    cs = interval(mid(s)) ; ct = interval(mid(t))
    return FullTaylorBox(s,t,cs,ct,s-cs,t-ct)
end


struct FullTaylorJet{C,S,T,SS,ST,TT,R}
    c::C
    ds::S
    dt::T
    qss::SS
    qst::ST
    qtt::TT
    rem::R
    box::FullTaylorBox
end


#### Compatibility constructor for an exact affine choice or an enclosure
#### with only a first-order expansion. Quadratic coefficients below use
#### ordinary monomials, so qss=∂ss/2 and qst=∂st.
FullTaylorJet(c,ds,dt,rem,box)=FullTaylorJet(c,ds,dt,zero(c),zero(c),zero(c),rem,box)


function full_jet_constant(x,box)
    c = x isa Real ? interval(Float64,x) : x
    return FullTaylorJet(c,zero(c),zero(c),zero(c),box)
end


function full_jet_map(f,x::FullTaylorJet)
    return FullTaylorJet(f(x.c),f(x.ds),f(x.dt),f(x.qss),f(x.qst),f(x.qtt),f(x.rem),x.box)
end


function full_jet_check(x::FullTaylorJet,y::FullTaylorJet)
    x.box===y.box || throw(ArgumentError("Taylor jets must use the same parameter box."))
end


function Base.:+(x::FullTaylorJet,y::FullTaylorJet)
    full_jet_check(x,y)
    return FullTaylorJet(x.c+y.c,x.ds+y.ds,x.dt+y.dt,
        x.qss+y.qss,x.qst+y.qst,x.qtt+y.qtt,x.rem+y.rem,x.box)
end


Base.:-(x::FullTaylorJet) = full_jet_map(-,x)


Base.:-(x::FullTaylorJet,y::FullTaylorJet) = x+(-y)


Base.:+(x::FullTaylorJet,y) = x+full_jet_constant(y,x.box)


Base.:+(x,y::FullTaylorJet) = full_jet_constant(x,y.box)+y


Base.:-(x::FullTaylorJet,y) = x+(-full_jet_constant(y,x.box))


Base.:-(x,y::FullTaylorJet) = full_jet_constant(x,y.box)+(-y)


function Base.:*(x::FullTaylorJet,y::FullTaylorJet)
    full_jet_check(x,y)
    box = x.box
    #### Retain the complete quadratic polynomial through every Schur
    #### product. Only terms of degree three and higher enter the remainder.
    c = x.c*y.c
    mul(a,b) = zero_coefficient(a) || zero_coefficient(b) ? zero(c) : a*b
    ds = mul(x.ds,y.c)+mul(x.c,y.ds)
    dt = mul(x.dt,y.c)+mul(x.c,y.dt)
    qss = mul(x.qss,y.c)+mul(x.ds,y.ds)+mul(x.c,y.qss)
    qst = mul(x.qst,y.c)+mul(x.ds,y.dt)+mul(x.dt,y.ds)+mul(x.c,y.qst)
    qtt = mul(x.qtt,y.c)+mul(x.dt,y.dt)+mul(x.c,y.qtt)
    s = box.Δs ; t = box.Δt
    high = (mul(x.ds,y.qss)+mul(x.qss,y.ds))*s^3
    high += (mul(x.ds,y.qst)+mul(x.dt,y.qss)+mul(x.qss,y.dt)+mul(x.qst,y.ds))*(s^2*t)
    high += (mul(x.ds,y.qtt)+mul(x.dt,y.qst)+mul(x.qst,y.dt)+mul(x.qtt,y.ds))*(s*t^2)
    high += (mul(x.dt,y.qtt)+mul(x.qtt,y.dt))*t^3
    high += mul(x.qss,y.qss)*s^4
    high += (mul(x.qss,y.qst)+mul(x.qst,y.qss))*(s^3*t)
    high += (mul(x.qss,y.qtt)+mul(x.qst,y.qst)+mul(x.qtt,y.qss))*(s^2*t^2)
    high += (mul(x.qst,y.qtt)+mul(x.qtt,y.qst))*(s*t^3)
    high += mul(x.qtt,y.qtt)*t^4
    px = x.ds*s+x.dt*t+x.qss*s^2+x.qst*(s*t)+x.qtt*t^2
    py = y.ds*s+y.dt*t+y.qss*s^2+y.qst*(s*t)+y.qtt*t^2
    rem = mul(x.c,y.rem)+mul(x.rem,y.c)+high
    rem += mul(px,y.rem)+mul(x.rem,py)+mul(x.rem,y.rem)
    return FullTaylorJet(c,ds,dt,qss,qst,qtt,rem,box)
end


Base.:*(x::FullTaylorJet,y) = full_jet_map(z -> z*y,x)


Base.:*(x,y::FullTaylorJet) = full_jet_map(z -> x*z,y)


Base.:*(x::FullTaylorJet,y::Real) = full_jet_map(z -> z*interval(Float64,y),x)


Base.:*(x::Real,y::FullTaylorJet) = full_jet_map(z -> interval(Float64,x)*z,y)


Base.:/(x::FullTaylorJet,y::Real) = full_jet_map(z -> z/interval(Float64,y),x)


function Base.:^(x::FullTaylorJet,n::Integer)
    n==1 && return x
    n==2 && return x*x
    throw(ArgumentError("Only first and second powers are used by the Fourier Taylor formulas."))
end


function full_jet_range(x::FullTaylorJet)
    s = x.box.Δs ; t = x.box.Δt
    return x.c+x.ds*s+x.dt*t+x.qss*s^2+x.qst*(s*t)+x.qtt*t^2+x.rem
end


#### Taylor's theorem along the segment joining the centre to a point of
#### the convex parameter rectangle, including every mixed cubic remainder.
function full_polynomial_jet(p,box::FullTaylorBox)
    ps = Derivative(1,0)*p ; pt = Derivative(0,1)*p
    pss = Derivative(1,0)*ps ; pst = Derivative(0,1)*ps
    ptt = Derivative(0,1)*pt
    psss = Derivative(1,0)*pss ; psst = Derivative(0,1)*pss
    pstt = Derivative(1,0)*ptt ; pttt = Derivative(0,1)*ptt
    value(q) = interval(Float64,q(box.cs,box.ct))
    range(q) = interval(Float64,surface_polynomial_range(q,box.s,box.t))
    rem = range(psss)*box.Δs^3/interval(6)+range(psst)*box.Δs^2*box.Δt/interval(2)
    rem += range(pstt)*box.Δs*box.Δt^2/interval(2)+range(pttt)*box.Δt^3/interval(6)
    return FullTaylorJet(value(p),value(ps),value(pt),value(pss)/interval(2),
        value(pst),value(ptt)/interval(2),rem,box)
end


function full_sequence_jet(S,jets)
    box = jets[1].box
    all(j -> j.box===box,jets) || throw(ArgumentError("The coefficient jets must share one box."))
    assemble(name) = Sequence(S,[getproperty(j,name) for j = jets])
    return FullTaylorJet(assemble(:c),assemble(:ds),assemble(:dt),assemble(:qss),
        assemble(:qst),assemble(:qtt),assemble(:rem),box)
end


#### Exactly the original finite Fourier Jacobian formulas, applied to jets.
#### Sa3 retains the auxiliary cosine modes through order5K0.
function full_DF_taylor(candidate,sI,tI,Sa3)
    box = FullTaylorBox(sI,tI)
    jets = [full_polynomial_jet(p,box) for p = candidate.U_cheb]
    a = full_sequence_jet(CosFourier(candidate.K0,interval(1)),jets[2:end])
    Q = jets[1]
    μpoly,νpoly = surface_parameter_polynomials(candidate)
    μ = full_polynomial_jet(μpoly,box)
    ν = full_polynomial_jet(νpoly,box)
    h = interval(Float64,candidate.h) ; γ = -interval(1)
    ax = full_jet_map(x -> Derivative(1)*x,a)
    ay = full_jet_map(x -> Dy_fct_1D(x,h),a)
    B = μ/h + γ/interval(2)*full_jet_map(x -> Dy_fct_1D(x,h),a*a)-γ*a*ay
    T = ax*ax+ay*ay
    v1 = interval(2)*B
    v2 = interval(2)*ν*T
    qa = Q-interval(2)*ν*a
    v3 = -interval(2)*qa*ax
    v4 = -interval(2)*qa*ay

    K = order(Sa3)
    Ss = SinFourier(K,interval(1))
    Dy = Dy_op_1D(Sa3,h)
    Dx = project(Derivative(1),Sa3,Ss)
    function commutator(x)
        Ma = project(Multiplication(x),Sa3,Sa3)
        return γ*(Dy*Ma-Ma*Dy-project(Multiplication(Dy_fct_1D(x,h)),Sa3,Sa3))
    end
    C = full_jet_map(commutator,a)
    Mcos(x) = project(Multiplication(x),Sa3,Sa3)
    Modd(x) = project(Multiplication(x),Ss,Sa3)
    Da = full_jet_map(Mcos,v1)*C+full_jet_map(Mcos,v2)
    Da += full_jet_map(Modd,v3)*Dx+full_jet_map(Mcos,v4)*Dy
    DQ = full_jet_map(x -> -project(x,Sa3),T)

    S = ParameterSpace()×Sa3
    function augment(da,dq; mean=false)
        out = LinearOperator(S,S,fill(interval(0),K+2,K+2))
        component(out,2,2) .= coefficients(da)
        component(out,2,1) .= coefficients(dq)
        if mean
            e0 = fill(interval(0),1,K+1) ; e0[1] = interval(1)
            component(out,1,2) .= e0
        end
        return out
    end
    DFjet = FullTaylorJet(augment(Da.c,DQ.c;mean=true),augment(Da.ds,DQ.ds),
        augment(Da.dt,DQ.dt),augment(Da.qss,DQ.qss),augment(Da.qst,DQ.qst),
        augment(Da.qtt,DQ.qtt),augment(Da.rem,DQ.rem),box)
    return (;DFjet,a,Q,v1,v2,v3,v4)
end


#### Finite Schur inverse, analytic infinite tail and Newton bounds.
#### Affine finite-block inverse for the full two-parameter surface.
#### A_K(s,t) and w(s,t) are exact affine numerical choices.
#### Their complete defects are bounded with the quadratic interval models.

function full_surface_affine_inverse(DF::FullTaylorJet,A∞::FullTaylorJet,S1)
    #### Floating-point inverses and derivatives merely select a preconditioner.
    #### Every entry is afterwards treated as an exact interval point and the
    #### complete affine Schur defect is bounded with guaranteed arithmetic.
    Dc = mid.(DF.c) ; Ds = mid.(DF.ds) ; Dt = mid.(DF.dt)
    Ac = mid.(A∞.c) ; As∞ = mid.(A∞.ds) ; At∞ = mid.(A∞.dt)
    left = Dc*Ac ; right = Ac*Dc
    Mc = project(Dc-Dc*right,S1,S1)
    Ms = project(Ds-Ds*right-Dc*As∞*Dc-left*Ds,S1,S1)
    Mt = project(Dt-Dt*right-Dc*At∞*Dc-left*Dt,S1,S1)
    A0 = inv(Mc)
    As = -A0*Ms*A0 ; At = -A0*Mt*A0
    all(isfinite,coefficients(A0)) && all(isfinite,coefficients(As)) &&
        all(isfinite,coefficients(At)) || throw(DomainError("Non-finite affine inverse coefficients."))
    A0 = interval.(A0) ; As = interval.(As) ; At = interval.(At)
    return FullTaylorJet(A0,As,At,zero(A0),DF.box)
end


#### Select an affine inverse of the tail symbol. These derivatives are only
#### numerical choices; every subsequent defect uses their interval points.
#### The uniform defect with the FIXED centre symbol proves non-vanishing
#### throughout the rectangle. Along straight paths to its centre, w stays
#### nonzero, so its winding is the independently validated winding of w0.
function full_surface_affine_weight(symbol::FullTaylorJet,K0)
    S = Fourier(K0,interval(1))
    b0 = interval.(real.(mid.(symbol.c)))
    w0 = interval.(real.(mid.(project(inv(mid.(b0)),S))))
    centre = surface_winding_zero(w0)
    centre.success || return (;success=false,reason="The centre tail weight has no zero-winding certificate.",winding=centre)
    ws = interval.(real.(mid.(project(-w0*symbol.ds*w0,S))))
    wt = interval.(real.(mid.(project(-w0*symbol.dt*w0,S))))
    w = FullTaylorJet(w0,ws,wt,zero(w0),symbol.box)
    defect = norm(full_jet_range(b0*w-interval(1)),1)
    success = isguaranteed(defect) && isfinite(sup(defect)) && sup(defect)<1
    winding = merge(centre,(;success,method=:affine_homotopy,homotopy_defect=defect))
    return (;success,wjet=w,winding,
        reason = success ? "Uniform nonzero homotopy to the zero-winding centre." : "The affine tail-weight homotopy defect is not below one.")
end


#### The finite block ends at 2K₀ on ordinary panels and 2K₀+2 on the local branch.
function full_surface_tail_operator(w,h,K0,Kin,Kout,Kcut=2*K0;augmented=false)
    Si = CosFourier(Kin,interval(1)) ; So = CosFourier(Kout,interval(1))
    Sin = SinFourier(Kout,interval(1))
    domain_ = augmented ? ParameterSpace()×Si : Si
    codomain_ = augmented ? ParameterSpace()×So : So
    if zero_coefficient(w)
        return LinearOperator(domain_,codomain_,fill(interval(0),dimension(codomain_),dimension(domain_)))
    end
    wc = Sequence(CosFourier(K0,interval(1)),real.((w+reverse(w))[0:K0])/interval(2))
    ws = Sequence(SinFourier(K0,interval(1)),real.((w-reverse(w))[1:K0])/interval(2))
    Dx_inv = LinearOperator(Sin,So,fill(interval(0),Kout+1,Kout))
    for k = 1:Kout
        Dx_inv[k,k] = -interval(1)/interval(k)
    end
    A = Dy_op_inv(So,h)*project(Multiplication(wc),Si,So)-Dx_inv*project(Multiplication(ws),Si,Sin)
    A[0:Kcut,:] .= interval(0)
    augmented || return A
    out = LinearOperator(domain_,codomain_,fill(interval(0),dimension(codomain_),dimension(domain_)))
    component(out,2,2) .= coefficients(A)
    return out
end


#### Weight and precondition before enclosing the parameter increments.
#### A_K is an EXACT affine function: its Taylor remainder is identically zero.
#### Products still include all quadratic and higher terms through the jet
#### remainder arithmetic; the inverse derivative is never trusted as exact.
function full_surface_schur_affine_taylor(DF::FullTaylorJet,A_K::FullTaylorJet,A∞,S1)
    full_jet_check(DF,A_K)
    P = surface_D0_op(S1)*A_K
    PD = P*DF
    PDlow = full_jet_map(D -> project(D,S1,S1),PD)
    Dlow = full_jet_map(D -> project(D,S1,codomain(D)),DF)
    AKM = PDlow-(PD*A∞)*Dlow
    weighted = AKM*surface_D0_inv_op(S1)
    Id = LinearOperator(S1,S1,interval.(Matrix{Float64}(I,dimension(S1),dimension(S1))))
    return full_jet_constant(Id,DF.box)-weighted
end


#### A quartic residual of an order-K0 Fourier candidate has support ≤4K0.
#### Multiplication by the order-K0 tail symbol creates support ≤5K0, all
#### retained in S3. The finite correction only needs output modes ≤2K0;
#### DF has coefficient support ≤3K0, so input modes ≤5K0 suffice for these
#### rows. Thus the expression below is the COMPLETE preconditioned residual,
#### rather than a finite projection with an omitted output tail.
function full_surface_preconditioned_residual(residual,sI,tI,A_K,DF,A∞,S1,S3,K0)
    residual.K<=4*K0 || throw(ArgumentError("Residual support exceeds the full 5K0 preconditioner space."))
    length(residual.f)==residual.K+1 || throw(ArgumentError("Residual Fourier coefficients are incomplete."))
    surface_check_residual_scope(residual,sI,tI)
    c = fill(interval(0),dimension(S3))
    c[1] = interval(Float64,surface_polynomial_range(residual.mean,sI,tI))
    for k = 0:residual.K
        c[k+2] = interval(Float64,surface_polynomial_range(residual.f[k+1],sI,tI))
    end
    R = Sequence(S3,c)
    tail = A∞*R
    correction = A_K*project(R-DF*tail,S1)
    image = project(correction,S3)+tail
    #### The CartesianProduct coefficient norm does NOT inherit CosFourier's
    #### nonzero-mode multiplicity. Use the paper's H₁ sum explicitly.
    image = coefficients(surface_D0_op(S3)*image)
    Y = abs(image[1])+abs(image[2])
    for k = 3:length(image)
        Y += interval(2)*abs(image[k])
    end
    return Y
end


function full_proof_patch(candidate,sI,tI;residual,r0=interval(1e-4),verbose=false)
    sI = interval(Float64,sI) ; tI = interval(Float64,tI)
    surface_check_residual_scope(residual,sI,tI)
    (inf(sI)≥-1 && sup(sI)≤1 && inf(tI)≥-1 && sup(tI)≤1) || throw(ArgumentError("parameter boxes must lie in [-1,1]²"))
    K0 = candidate.K0 ; K0 ≥ 1 || throw(ArgumentError("K0 must be positive"))
    K1 = 2*K0 ; K2 = 4*K0 ; K3 = 5*K0 ; K4 = 6*K0
    h = interval(Float64,candidate.h) ; inf(h)>0 || throw(ArgumentError("h must be positive"))
    γ = -interval(1)
    m = interval(Float64,surface_polynomial_range(residual.μ,sI,tI))
    g = interval(Float64,surface_polynomial_range(residual.ν,sI,tI))
    #### The affine evaluation can overestimate across the exact ν=0 edge.
    domain_ν = interval(Float64,candidate.ν0,candidate.ν1)
    g = intersect_interval(g,max(interval(0),domain_ν))
    isempty_interval(g) && error("The gravity parameter lies outside its cell.")
    inf(g)≥0 || throw(ArgumentError("ν must be nonnegative"))
    Sa = CosFourier(K0,interval(1))
    Sa1 = CosFourier(K1,interval(1)) ; Sa2 = CosFourier(K2,interval(1))
    Sa3 = CosFourier(K3,interval(1)) ; Sa4 = CosFourier(K4,interval(1))
    S = ParameterSpace()×Sa ; S1 = ParameterSpace()×Sa1
    S2 = ParameterSpace()×Sa2 ; S3 = ParameterSpace()×Sa3
    U = Sequence(S,surface_enclosure(candidate.U_cheb,sI,tI))
    a = component(U,2) ; Q = component(U,1)[1]
    e0 = Sequence(Sa,fill(interval(0),K0+1)) ; e0[0] = interval(1)
    Dxa = Derivative(1)*a ; Dya = Dy_fct_1D(a,h)
    B = m/h + γ*Dy_fct_1D(a^2,h)/interval(2) - γ*a*Dya
    v1 = interval(2)*B ; v2 = interval(2)*g*(Dxa^2+Dya^2)
    v3 = -interval(2)*(Q-interval(2)*g*a)*Dxa ; v4 = -interval(2)*(Q-interval(2)*g*a)*Dya

    #### Numerical interpolation choices are validated by complete interval
    #### defects. The parameter-dependent weight is an affine polynomial.
    imaginary_unit = complex(interval(0),interval(1))
    fields = full_DF_taylor(candidate,sI,tI,Sa3)
    DFjet = fields.DFjet
    symbol = full_jet_map(cos2exp,fields.v4)+
        full_jet_map(x -> imaginary_unit*sin2exp(x),fields.v3)
    weight = full_surface_affine_weight(symbol,K0)
    weight.success || return (success=false,reason=weight.reason,winding=weight.winding,s=sI,t=tI)
    wjet = weight.wjet ; winding = weight.winding
    w = full_jet_range(wjet)
    A∞jet = full_jet_map(x -> full_surface_tail_operator(x,h,K0,K3,K3;augmented=true),wjet)
    A∞ = full_jet_range(A∞jet)
    DF0 = DF_grid([m],h,γ,g,[U],Sa3,1)[1]
    A_Kjet = full_surface_affine_inverse(DFjet,A∞jet,S1)
    #### This interval range is used only for the remaining norm estimates.
    #### Z10 below keeps the SAME shared parameter increments in A_K and DF.
    A_K = full_jet_range(A_Kjet)
    AKDF = A_K*DF0
    Z10 = surface_norm_op(full_jet_range(full_surface_schur_affine_taylor(DFjet,A_Kjet,A∞jet,S1)))
    #### Include all rows created by M_w, also beyond the stored A∞ rows.
    Dy_Mwjet = full_jet_map(x -> full_surface_tail_operator(x,h,K0,K3,K4),wjet)
    Dy_Mw = full_jet_range(Dy_Mwjet)
    CDF = surface_D0_op(Sa4)*Dy_Mw*project(component(DF0,2,2),Sa1,Sa3)*surface_D0_inv_op(Sa1)
    Z11 = surface_norm_op(CDF;firstrow=K1+2)
    Dflow = full_jet_map(D -> project(component(D,2,2),Sa1,Sa3),DFjet)
    CDFjet = surface_D0_op(Sa4)*Dy_Mwjet*Dflow*surface_D0_inv_op(Sa1)
    Z11 = min(Z11,surface_norm_op(full_jet_range(CDFjet);firstrow=K1+2))
    Z12 = surface_norm_op(surface_D0_op(S1)*AKDF*surface_D0_inv_op(S3);firstcol=K1+3)
    AKDFjet = A_Kjet*DFjet
    Z12jet = surface_D0_op(S1)*AKDFjet*surface_D0_inv_op(S3)
    Z12 = min(Z12,surface_norm_op(full_jet_range(Z12jet);firstcol=K1+3))
    tail_ratio = interval(K1+2)/interval(K1+1)
    #### Keep the COMPLETE complex inverse defect; its imaginary part cannot
    #### be discarded even when the Fourier coefficients happen to be real.
    inverse_defect = norm(w*(cos2exp(v4)+imaginary_unit*sin2exp(v3))-interval(1),1)
    D = LinearOperator(Fourier(K0,interval(1)),Fourier(K0,interval(1)),Diagonal([k==0 ? -inv(h) : interval(k)-abs(interval(k))*coth(h*abs(interval(k))) for k = -K0:K0]))
    aX = norm(surface_D0_fct(a),1)
    #### Triangle bounds also avoid assuming a sign of γ in the commutator.
    main1 = norm(w*cos2exp(v1)*(D*cos2exp(a)),1)
    main2 = norm(w*cos2exp(v2),1)
    begin
        #### The SAME shared increments are retained in the tail fields.
        #### Combining them before taking coefficient ranges preserves, in
        #### particular, the cancellation between Q(t) and 2ν(t)a(t).
        defect = wjet*symbol-interval(1)
        inverse_defect = min(inverse_defect,norm(full_jet_range(defect),1))
        v1_exp = full_jet_map(cos2exp,fields.v1)
        Da_exp = full_jet_map(x -> D*cos2exp(x),fields.a)
        product = wjet*v1_exp*Da_exp
        main1 = min(main1,norm(full_jet_range(product),1))
        product2 = wjet*full_jet_map(cos2exp,fields.v2)
        main2 = min(main2,norm(full_jet_range(product2),1))
    end
    δ = (inverse_defect+interval(2)*norm(w*cos2exp(v4),1)*exp(-interval(2*K0)*h)/(interval(1)-exp(-interval(2*K0)*h)))*tail_ratio
    Z∞ = (abs(γ)*main1+main2)*tail_ratio/interval(K1+1)
    Z∞ += interval(4)*norm(w*cos2exp(v1),1)*exp(-interval(2*K0)*h)/(interval(1)-exp(-interval(2*K0)*h))*interval(K0)*tail_ratio*aX + δ
    Z1 = max(Z10+Z11,(interval(1)+Z12)*Z∞)

    A = project(A_K,S1,S1)-project(AKDF*A∞,S1,S3)+project(A∞,S1,S2)
    norm_A = max(surface_norm_op(surface_D0_op(S2)*A),(interval(1)+Z12)*tail_ratio*norm(w,1))
    Y_operator = norm_A*surface_residual_norm(residual,sI,tI)
    Y_preconditioned = full_surface_preconditioned_residual(residual,sI,tI,A_K,DF0,A∞,S1,S3,K0)
    Y = min(Y_operator,Y_preconditioned)

    #### Direct Banach-algebra estimate for D²F on B_r0(U).  Since
    #### ||Dx b||≤||b||X, ||Dy b||≤c||b||X and X is a Banach algebra,
    #### ||B'(a)b||≤3|γ|c||a||X||b||X and ||B''(a)[b,c]||≤3|γ|c.
    #### This also covers ν=0, without division by gravity.
    c = max(inv(h),coth(h)) ; G = interval(sup(g)) ; C = interval(1)+interval(2)*G
    ar = aX+r0
    Br = norm(B,1)+interval(3)*abs(γ)*c*aX*r0+interval(1.5)*abs(γ)*c*r0^2
    Cr = norm(Q*e0-interval(2)*g*a,1)+C*r0
    ZD2 = interval(18)*γ^2*c^2*ar^2 + interval(6)*abs(γ)*c*Br + interval(2)*(interval(1)+c^2)*Cr + interval(4)*C*(interval(1)+c^2)*ar
    Z2 = norm_A*ZD2
    guaranteed = all(isguaranteed,(Y,Z1,Z2,norm_A))
    radii = guaranteed ? surface_radii(Y,Z1,Z2,r0) :
        (success=false,reason="a bound has non-guaranteed interval arithmetic")
    verbose && println("  Y = $Y ; Z₁ = $Z1 ; Z₂ = $Z2 ; success = $(radii.success)")
    #### After identifying H₁ with ℓ¹ by D0, the tail of A is a Toeplitz
    #### operator with symbol w, up to compact terms. Its index is zero by
    #### the winding certificate. Finite Schur modifications preserve the
    #### index. The inequality ||I-ADF||<1 makes A surjective, hence injective;
    #### a fixed point of U-AF(U) is therefore a zero of F.
    return merge((;Y,Z1,Z2,normA=norm_A,guaranteed,Z10,Z11,Z12,Z∞,winding,s=sI,t=tI,r0),radii)
end


#### Complement to the profile-column Z11 estimate. The finite
#### input block also contains the Bernoulli scalar q. Its derivative is -T,
#### T=(Dx a)^2+(Dy a)^2. The profile bound Z11 remains a valid full-column
#### bound only after the comparison below has been checked on EVERY box.
function full_surface_q_column_bound(candidate,sI,tI)
    box = FullTaylorBox(sI,tI)
    jets = [full_polynomial_jet(p,box) for p in candidate.U_cheb]
    Sa = CosFourier(candidate.K0,interval(1))
    a = full_sequence_jet(Sa,jets[2:end]) ; Q = jets[1]
    μpoly,νpoly = surface_parameter_polynomials(candidate)
    ν = full_polynomial_jet(νpoly,box)
    h = interval(Float64,candidate.h)
    ax = full_jet_map(x -> Derivative(1)*x,a)
    ay = full_jet_map(x -> Dy_fct_1D(x,h),a)
    qa = Q-interval(2)*ν*a
    v3 = -interval(2)*qa*ax ; v4 = -interval(2)*qa*ay
    ii = complex(interval(0),interval(1))
    symbol = full_jet_map(cos2exp,v4)+full_jet_map(x -> ii*sin2exp(x),v3)
    weight = full_surface_affine_weight(symbol,candidate.K0)
    weight.success || error("The reconstructed tail-weight choice failed its homotopy test.")
    w = full_jet_range(weight.wjet)

    abar = Sequence(Sa,surface_enclosure(candidate.U_cheb[2:end],box.s,box.t))
    T = (Derivative(1)*abar)^2+Dy_fct_1D(abar,h)^2
    tail = copy(T)
    for k = 0:candidate.K0
        tail[k]=interval(0)
    end
    #### w has support K and T has support 2K. Thus output frequencies
    #### |n|>2K can only use the part of T with |n|>K. Each inverse derivative
    #### has weighted norm at most (2K+2)/(2K+1) on these output modes, and
    #### ||wc||₁+||ws||₁≤2||w||₁. Both signed tails are thereby included.
    ratio = interval(2*candidate.K0+2)/interval(2*candidate.K0+1)
    bound = interval(2)*ratio*norm(w,1)*norm(tail,1)
    isguaranteed(bound) && isfinite(sup(bound)) || error("Non-guaranteed scalar-column bound.")
    return (;bound,tail_norm=norm(tail,1),weight_norm=norm(w,1),
        winding = weight.winding,s=box.s,t=box.t)
end


function audit_scalar_columns(candidate,records)
    checks = NamedTuple[]
    for record in records
        q = full_surface_q_column_bound(candidate,interval(record.box[1]...),interval(record.box[2]...))
        dominated = sup(q.bound)<=sup(record.bounds.Z11)
        dominated || error("The omitted scalar column is not dominated by the stored profile bound at $(record.box).")
        push!(checks,(;box=record.box,q=q.bound,Z11=record.bounds.Z11,dominated))
    end
    return (;success=true,checks)
end


#### Exact parameter maps and uniqueness at neighbouring chart edges.

function full_parameter_maps(σ0,σ1;h=2,ν0=0//1,ν1=1//25)
    hI = interval(BigFloat,h)
    τ = tanh(hI)
    ν0I = interval(BigFloat,ν0) ; ν1I = interval(BigFloat,ν1)
    λ0 = (τ+sqrt(τ^2+interval(4)*ν0I*τ))/interval(2)
    λ1 = (τ+sqrt(τ^2+interval(4)*ν1I*τ))/interval(2)
    ν0==0 && (λ0=τ)
    σ0I = interval(BigFloat,σ0) ; σ1I = interval(BigFloat,σ1)
    λ = Sequence(Chebyshev(0)⊗Chebyshev(1),
        [(λ0+λ1)/interval(2),(λ1-λ0)/interval(4)])
    σ = Sequence(Chebyshev(1)⊗Chebyshev(0),
        [(σ0I+σ1I)/interval(2),(σ1I-σ0I)/interval(4)])
    μ = hI*λ-hI^2/interval(2)-σ
    ν = (λ*(λ-τ))/τ
    return (;mu_cheb=μ,nu_cheb=ν,lambda_cheb=λ,sigma_cheb=σ,
             h = hI,τ,λ0,λ1,ν0=ν0I,ν1=ν1I,σ0=σ0I,σ1=σ1I,
             σ0_exact = Rational{BigInt}(σ0),σ1_exact=Rational{BigInt}(σ1),
             ν0_exact = Rational{BigInt}(ν0),ν1_exact=Rational{BigInt}(ν1),
             h_exact = Rational{BigInt}(h))
end


#### The Chebyshev convention is p(s,t)=Σ c_i c_j p_ij T_i(s)T_j(t),
#### c_0=1 and c_i=2 for i>0, exactly as in the one-parameter code.
function full_surface_edge_polynomial(p,s)
    s in (-1,1) || throw(ArgumentError("Use an endpoint s=±1."))
    Ns,Nt = order(space(p))
    A = reshape(coefficients(p),Ns+1,Nt+1)
    c = [A[1,j+1]+sum(exact(2*s^i)*A[i+1,j+1] for i=1:Ns;init=zero(A[1,j+1])) for j=0:Nt]
    return Sequence(Chebyshev(Nt),c)
end


#### Difference of physical centres on a shared edge. The sum is taken in
#### coefficient space BEFORE interval evaluation in the remaining parameter.
function full_surface_edge_distance(left,right;sleft=1,sright=-1)
    total = interval(BigFloat,0)
    for k = 1:max(left.K0,right.K0)+2
        p = k<=left.K0+2 ? full_surface_edge_polynomial(left.U_cheb[k],sleft) :
            Sequence(Chebyshev(0),[interval(BigFloat,0)])
        q = k<=right.K0+2 ? full_surface_edge_polynomial(right.U_cheb[k],sright) :
            Sequence(Chebyshev(0),[interval(BigFloat,0)])
        w = k<=2 ? 1 : 2*(k-1)
        total += interval(w)*norm(p-q,1)
    end
    isguaranteed(total) || error("Unverified edge distance.")
    return interval(Float64,total)
end


#### The exact rational endpoints specify the parameter problem; interval
#### agreement between two state centres alone cannot identify their zeros.
#### Recomputing the prescribed maps also guards against altered metadata.
function full_surface_check_parameters(candidate)
    for name in (:σ0_exact,:σ1_exact,:ν0_exact,:ν1_exact,:h_exact)
        hasproperty(candidate,name) || error("Missing exact parameter metadata: $name")
    end
    candidate.coordinate==:sigma_lambda || error("This is not an ordinary σ,λ chart.")
    return setprecision(candidate.bits) do
        maps = full_parameter_maps(candidate.σ0_exact,candidate.σ1_exact;
            h = candidate.h_exact,ν0=candidate.ν0_exact,ν1=candidate.ν1_exact)
        for name in (:mu_cheb,:nu_cheb)
            actual = getproperty(candidate,name)
            expected = getproperty(maps,name)
            space(actual)==space(expected) || error("Parameter polynomial space differs from its prescribed map.")
            for (x,y) in zip(coefficients(actual),coefficients(expected))
                isguaranteed(x) && issubset_interval(y,x) ||
                    error("Parameter coefficients do not enclose the prescribed exact map.")
            end
        end
        for name in (:h,:ν0,:ν1)
            x = getproperty(candidate,name) ; y = getproperty(maps,name)
            issubset_interval(y,x) || error("Incorrect parameter range: $name")
        end
        return maps
    end
end


#### An enclosure from one chart must lie in the other chart's uniqueness
#### ball. Merely intersecting the two existence balls would not suffice.
function full_surface_glue_edges(left,right,existence_left,existence_right)
    existence_left.success && existence_right.success || error("Both charts must be certified.")
    full_surface_check_parameters(left) ; full_surface_check_parameters(right)
    left.σ1_exact==right.σ0_exact || error("The mass panels do not share an edge.")
    left.h_exact==right.h_exact && left.ν0_exact==right.ν0_exact && left.ν1_exact==right.ν1_exact ||
        error("The charts use different vorticity coordinates or depths.")
    distance = setprecision(max(left.bits,right.bits)) do
        full_surface_edge_distance(left,right)
    end
    rm_left = interval(existence_left.rm)
    rm_right = interval(existence_right.rm)
    rp_left = interval(existence_left.rp)
    rp_right = interval(existence_right.rp)
    forward = sup(distance+rm_left)<inf(rp_right)
    backward = sup(distance+rm_right)<inf(rp_left)
    return (;success=forward||backward,distance,rm_left,rm_right,rp_left,rp_right,forward,backward,
        same_equation = true)
end


#### The degree metadata determines the complete nonlinear residual support.
#### Check the actual native polynomial spaces before using that metadata.
function check_state_polynomials(polynomials,K0,N)
    K0 isa Integer && K0>=1 || error("Invalid Fourier order.")
    N isa Tuple && length(N)==2 && all(n -> n isa Integer && n>=0,N) ||
        error("Expected two nonnegative Chebyshev degrees.")
    polynomials isa AbstractVector && length(polynomials)==K0+2 ||
        error("The scalar/profile approximation has the wrong number of coefficients.")
    S = Chebyshev(N[1])⊗Chebyshev(N[2])
    all(p -> p isa Sequence && space(p)==S &&
        all(x -> x isa Interval && isguaranteed(x) &&
            isfinite(inf(x)) && isfinite(sup(x)),coefficients(p)),polynomials) ||
        error("Approximate solutions require the prescribed tensor space and finite guaranteed interval coefficients.")
    return true
end

function check_approximation(candidate,field::Symbol=:U_cheb)
    field in (:U_cheb,:W_cheb) || error("Unknown approximation field.")
    check_state_polynomials(getproperty(candidate,field),candidate.K0,candidate.N)
    candidate.h isa Interval && isguaranteed(candidate.h) &&
        isfinite(inf(candidate.h)) && isfinite(sup(candidate.h)) && inf(candidate.h)>0 ||
        error("A positive finite guaranteed conformal depth is required.")
    if field==:U_cheb
        for name in (:mu_cheb,:nu_cheb)
            p = getproperty(candidate,name)
            p isa Sequence || error("Parameter maps must be native polynomial sequences.")
            N = order(space(p))
            N isa Tuple && length(N)==2 && all(n -> n isa Integer && n>=0,N) &&
                space(p)==Chebyshev(N[1])⊗Chebyshev(N[2]) &&
                all(x -> x isa Interval && isguaranteed(x) &&
                    isfinite(inf(x)) && isfinite(sup(x)),coefficients(p)) ||
                error("Invalid tensor parameter polynomial.")
        end
    end
    return true
end
