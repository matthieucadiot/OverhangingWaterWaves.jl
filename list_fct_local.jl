#### Local bifurcation equations and proof.
#### The shared Fourier multipliers and Taylor algebra are loaded first.
#### W=(q,z+v), where z has only Fourier mode one, and a=h+εz+ε²v.
#### The first Fourier equation is evaluated by its polynomial quotient,
#### including at ε=0.


function lp_add(a,b)
    z = zero(a[1]+b[1])
    return [(j<=length(a) ? a[j] : z)+(j<=length(b) ? b[j] : z) for j=1:max(length(a),length(b))]
end
lp_scale(c,a)=[c*x for x in a]
lp_map(f,a)=[f(x) for x in a]
lp_shift(a,n)=[fill(zero(a[1]),n);a]

function lp_mul(a,b)
    out = fill(zero(a[1]*b[1]),length(a)+length(b)-1)
    for j = eachindex(a),k=eachindex(b)
        (zero_coefficient(a[j]) || zero_coefficient(b[k])) && continue
        out[j+k-1]=out[j+k-1]+a[j]*b[k]
    end
    return out
end
function lp_eval(a,e)
    out = a[end]
    for j = length(a)-1:-1:1 ; out = out*e+a[j] ; end
    return out
end

function local_split(W)
    a = Sequence(space(W)[2],copy(coefficients(component(W,2))))
    z = zero(a) ; z[1]=a[1]
    v = copy(a) ; v[1]=zero(a[1])
    return component(W,1)[1],z,v
end
function local_e0(v,q)
    e0 = zero(v) ; e0[0]=one(q)
    return e0
end
local_mode(a,k)=a[k]
local_mean(W)=component(W,2)[0]
function local_add_constant(a,h)
    b = copy(a) ; b[0]+=h
    return b
end
function local_augment_G(dynamic,kernel,mean)
    dynamic = copy(dynamic) ; dynamic[1]=kernel
    return Sequence(ParameterSpace()×space(dynamic),[mean;coefficients(dynamic)])
end
local_augment_physical(a,Q)=Sequence(ParameterSpace()×space(a),[Q;coefficients(a)])

function local_N(a,b,h)
    half = one(h)/exact(2)
    return lp_add(lp_scale(-half,lp_map(x->Dy_fct_1D(x,h),lp_mul(a,b))),
        lp_scale(half,lp_add(lp_mul(a,lp_map(x->Dy_fct_1D(x,h),b)),lp_mul(b,lp_map(x->Dy_fct_1D(x,h),a)))))
end
function local_S(a,b,h)
    return lp_add(lp_mul(lp_map(x->Derivative(1)*x,a),lp_map(x->Derivative(1)*x,b)),
        lp_mul(lp_map(x->Dy_fct_1D(x,h),a),lp_map(x->Dy_fct_1D(x,h),b)))
end

#### H=F/ε², before the additional division of its first Fourier mode by ε.
#### With b=εu, u=z+εv, Bflat=λ−ε²/h and N(b,b)=ε²N(u,u),
#### the formula is a polynomial of degree at most six in ε.
#### L0(z)=0 is imposed by the EXACT dispersion relation ν=λ(λ−τ)/τ,
#### τ=tanh(h); H(0) has no first Fourier mode by parity.
function local_H_coeffs(W,λ,h)
    q,z,v = local_split(W)
    two = exact(2)*one(h) ; four = exact(4)*one(h)
    τ = tanh(h) ; ν = λ*(λ-τ)/τ
    Dy(x)=Dy_fct_1D(x,h)
    e0 = local_e0(v,q)
    u = [z,v]
    n = local_N(u,u,h) ; s = local_S(u,u,h)
    B = [λ,zero(λ),-inv(h)]
    H = [two*λ^2*(inv(τ)*v-Dy(v))-q*e0,
       -two/h*z+four*λ/h*Dy(z),-two/h*v+four*λ/h*Dy(v),
       -two/h^2*Dy(z),-two/h^2*Dy(v)]
    H = lp_add(H,lp_mul(u,u))
    H = lp_add(H,lp_scale(two,lp_mul(B,n)))
    H = lp_add(H,lp_scale(-one(h),lp_mul(lp_mul(B,B),s)))
    H = lp_add(H,lp_scale(four*ν,lp_mul(u,lp_map(Dy,u))))
    H = lp_add(H,lp_shift(lp_add(lp_scale(two,lp_mul(u,n)),lp_scale(two*ν,lp_mul(u,s))),1))
    H = lp_add(H,lp_shift(lp_mul(n,n),2))
    H = lp_add(H,lp_shift(lp_scale(-two*q,lp_map(Dy,u)),1))
    H = lp_add(H,lp_shift(lp_scale(-q,s),2))
    return H
end

function local_assemble_G(H,mean,e)
    dynamic = lp_eval(H,e)
    #### The constant first-mode coefficient vanishes identically; never divide
    #### an interval containing ε=0. This evaluates its polynomial quotient.
    kernel = zero(local_mode(dynamic,1))
    for j = length(H):-1:2 ; kernel = kernel*e+local_mode(H[j],1) ; end
    return local_augment_G(dynamic,kernel,mean)
end

local_G(W,e,λ,h)=local_assemble_G(local_H_coeffs(W,λ,h),local_mean(W),e)
function local_physical_components(W,e,λ,h)
    q,z,v = local_split(W)
    τ = tanh(h) ; ν = λ*(λ-τ)/τ
    a = local_add_constant(e*z+e^2*v,h)
    Q = exact(2)*ν*h + (λ-e^2/h)^2 + e^2*q
    m = h*λ - h^2/exact(2) - e^2
    return (;Q,a,ν,m)
end
function local_physical(W,e,λ,h)
    fields = local_physical_components(W,e,λ,h)
    return local_augment_physical(fields.a,fields.Q)
end


#### Parameter polynomials on the Chebyshev square.
function local_parameters(candidate)
    S = Chebyshev(1)⊗Chebyshev(1)
    T = eltype(coefficients(candidate.W_cheb[1]))
    e = Sequence(S,zeros(T,4)) ; λ = zero(e)
    e[(0,0)]=candidate.εmax/interval(2)
    e[(1,0)]=candidate.εmax/interval(4)
    λ[(0,0)]=(candidate.λ0+candidate.λ1)/interval(2)
    λ[(0,1)]=(candidate.λ1-candidate.λ0)/interval(4)
    return e,λ
end


#### Pointwise evaluation used only on the dealiased residual grid. Division
#### is harmless at strictly positive grid nodes; the exact zero node always
#### uses the polynomial extension. Interval BOX derivatives never use this.
function local_G_node(W,e,λ,h,S4)
    isthinzero(e) && return project(local_G(W,e,λ,h),S4)
    inf(e)>0 || throw(ArgumentError("A nonzero residual-grid ε node must be strictly positive."))
    τ = tanh(h) ; ν = λ*(λ-τ)/τ
    U = local_physical(W,e,λ,h)
    m = h*λ-h^2/interval(2)-e^2
    raw = F_grid([m],h,-one(h),ν,[U],S4,1)[1]
    out = raw/e^2
    component(out,2)[1]/=e
    return out
end

function local_enclosure(candidate,sI,tI)
    S = ParameterSpace()×CosFourier(candidate.K0,interval(1))
    return Sequence(S,interval.(Float64,[surface_polynomial_range(p,sI,tI) for p in candidate.W_cheb]))
end

function local_physical_candidate(candidate)
    return setprecision(candidate.bits) do
        e,λ = local_parameters(candidate)
        mul = surface_mul
        ν = mul(λ,λ-candidate.τ)/candidate.τ
        σ = mul(e,e)
        μ = candidate.h*λ-candidate.h^2/interval(BigFloat,2)-σ
        flatQ = interval(BigFloat,2)*candidate.h*ν+mul(λ-σ/candidate.h,λ-σ/candidate.h)
        N = (max(candidate.N[1]+2,4),max(candidate.N[2],2))
        S = Chebyshev(N[1])⊗Chebyshev(N[2])
        q = project(flatQ+mul(σ,candidate.W_cheb[1]),S)
        a = [project(mul(k==1 ? e : σ,candidate.W_cheb[k+2]),S) for k=0:candidate.K0]
        a[1]=a[1]+candidate.h
        U_cheb = [q;a]
        physical = (;U_cheb,K0=candidate.K0,N,h=candidate.h,bits=candidate.bits,
            mu_cheb = μ,nu_cheb=ν,ν0=interval(BigFloat,0),ν1=interval(BigFloat,1//25),
            λ0 = candidate.λ0,λ1=candidate.λ1,σ0=interval(BigFloat,0),σ1=candidate.σ0,
            εmax = candidate.εmax,local_chart=true,
            error_factor = max(candidate.εmax,candidate.εmax^2))
        return hasproperty(candidate,:σ0_exact) ? merge(physical,(;
            σ0_exact = BigInt(0)//BigInt(1),σ1_exact=candidate.σ0_exact,
            h_exact = candidate.h_exact,νmax_exact=candidate.νmax_exact)) : physical
    end
end


#### Evaluate the FULL desingularized Fourier residual on a tensor grid.
#### G is polynomial: degree≤4Ne+6 in ε and≤max(4Nλ,3Nλ+2) in λ.
#### There is no division by ε, including at the exact zero endpoint.
function local_residual(candidate)
    return setprecision(candidate.bits) do
        e,λ = local_parameters(candidate)
        Ne,Nλ = candidate.N
        D = (4Ne+6,max(4Nλ,3Nλ+2,Nλ+2))
        L = nextpow.(2,2 .* D .+ 1) ; np = L .÷ 2 .+ 1
        vals = [real.(fft(p,L)) for p in candidate.W_cheb]
        ev = real.(fft(e,L)) ; λv = real.(fft(λ,L))
        S = ParameterSpace()×CosFourier(candidate.K0,interval(1))
        S4 = ParameterSpace()×CosFourier(4candidate.K0,interval(1))
        values = Array{Interval{BigFloat}}(undef,np[1],np[2],4candidate.K0+2)
        for j = 1:np[2]
            for i = 1:np[1]
                W = Sequence(S,[p[i,j] for p in vals])
                εnode = i==np[1] ? interval(BigFloat,0) : ev[i,j]
                coefficientsG = coefficients(local_G_node(W,εnode,λv[i,j],candidate.h,S4))
                values[i,j,:].=coefficientsG
            end
        end
        imirror = [collect(1:np[1]);collect(np[1]-1:-1:2)]
        jmirror = [collect(1:np[2]);collect(np[2]-1:-1:2)]
        Sf = Chebyshev(D[1])⊗Chebyshev(D[2])
        G_cheb = [real.(rifft!(complex.(copy(values[imirror,jmirror,k])),Sf)) for k=1:4candidate.K0+2]
        return (;G_cheb,K=4candidate.K0,e,λ)
    end
end

function local_residual_norm(residual,sI,tI)
    norm0 = interval(BigFloat,0)
    for j = eachindex(residual.G_cheb)
        weight = j<=2 ? interval(BigFloat,1) : interval(BigFloat,2)
        norm0 += weight*abs(surface_polynomial_range(residual.G_cheb[j],sI,tI))
    end
    return interval(Float64,norm0)
end

const OriginalLocalFields=(:W_cheb,:K0,:N,:σ0,:εmax,:λ0,:λ1,:τ,:h,:bits,:h_exact,:νmax_exact,:original_local_curve)

#### For γ=-5, λ is one parameter-independent constant enclosure.
#### This avoids subtracting two interval copies of the same constant.
function local_parameters(candidate::NamedTuple{OriginalLocalFields})
    T = eltype(coefficients(first(candidate.W_cheb)))
    e = Sequence(Chebyshev(1)⊗Chebyshev(0),
        [candidate.εmax/interval(BigFloat,2),candidate.εmax/interval(BigFloat,4)])
    λ = Sequence(Chebyshev(0)⊗Chebyshev(0),[candidate.λ0])
    return e,λ
end


#### Shared parameter increments in the local Jacobian.
const LOCAL_TAYLOR_FIELDS = (:c,:ds,:dt,:qss,:qst,:qtt,:rem)

Base.zero(x::FullTaylorJet) = full_jet_constant(zero(x.c),x.box)

function local_split(W::FullTaylorJet)
    return (full_jet_map(x -> local_split(x)[1],W),
            full_jet_map(x -> local_split(x)[2],W),
            full_jet_map(x -> local_split(x)[3],W))
end

function local_e0(v::FullTaylorJet,q)
    e0 = zero(v.c)
    e0[0] = one(eltype(coefficients(e0)))
    return full_jet_constant(e0,v.box)
end

local_mode(a::FullTaylorJet,k) = full_jet_map(x -> local_mode(x,k),a)
local_add_constant(a::FullTaylorJet,h) = a+h

#### The multiplier acts on each term of the Taylor polynomial.
Dy_fct_1D(a::FullTaylorJet,h::Interval{Float64}) = full_jet_map(x -> Dy_fct_1D(x,h),a)

#### Pointwise packing is jointly LINEAR in dynamic, kernel and mean.
#### In particular, neither the mean constraint nor the replaced first mode
#### is inadvertently inserted into every Taylor coefficient.
function local_augment_G(dynamic::FullTaylorJet,kernel::FullTaylorJet,mean)
    full_jet_check(dynamic,kernel)
    meanjet = full_jet_constant(mean,dynamic.box)
    assemble(name) = local_augment_G(getproperty(dynamic,name),getproperty(kernel,name),
                                     getproperty(meanjet,name))
    return FullTaylorJet((assemble(name) for name = LOCAL_TAYLOR_FIELDS)...,dynamic.box)
end

function local_parameter_jets(candidate,sI,tI)
    box = FullTaylorBox(sI,tI)
    coefficientsW = [full_polynomial_jet(p,box) for p = candidate.W_cheb]
    S = ParameterSpace()×CosFourier(candidate.K0,interval(1))
    W = full_sequence_jet(S,coefficientsW)
    e_poly,λ_poly = local_parameters(candidate)
    e = full_polynomial_jet(e_poly,box)
    λ = full_polynomial_jet(λ_poly,box)
    return (;W,e,λ,h=interval(Float64,candidate.h),box)
end

#### The following coefficients are common to all columns of the Jacobian.
function local_taylor_direction_cache(W,λ,h)
    q,z,v = local_split(W)
    two = interval(2) ; four = interval(4)
    τ = tanh(h) ; ν = λ*(λ-τ)/τ
    Dy(x) = Dy_fct_1D(x,h)
    u = [z,v]
    n = local_N(u,u,h) ; s = local_S(u,u,h)
    B = [λ,zero(λ),-inv(h)]
    return (;q,z,v,two,four,τ,ν,λ,h,u,n,s,B,B2=lp_mul(B,B),
        Dyu = lp_map(Dy,u),e0=local_e0(v,q),leading=two*λ^2,
        linear = -two/h,linear_Dy=four*λ/h,quadratic=-two/h^2)
end

#### Directional derivative of the polynomial H.
function local_H_taylor_direction(cache,V)
    q,two,four,τ,ν,h,u,n,s = cache.q,cache.two,cache.four,cache.τ,cache.ν,
                             cache.h,cache.u,cache.n,cache.s
    dq,dz,dv = local_split(V)
    Dy(x) = Dy_fct_1D(x,h)
    du = [dz,dv]
    dn = lp_scale(two,local_N(u,du,h))
    ds = lp_scale(two,local_S(u,du,h))
    H = [cache.leading*(inv(τ)*dv-Dy(dv))-dq*cache.e0,
         cache.linear*dz+cache.linear_Dy*Dy(dz),
         cache.linear*dv+cache.linear_Dy*Dy(dv),
         cache.quadratic*Dy(dz),cache.quadratic*Dy(dv)]
    H = lp_add(H,lp_scale(two,lp_mul(u,du)))
    H = lp_add(H,lp_scale(two,lp_mul(cache.B,dn)))
    H = lp_add(H,lp_scale(-one(h),lp_mul(cache.B2,ds)))
    H = lp_add(H,lp_scale(four*ν,lp_add(lp_mul(du,cache.Dyu),lp_mul(u,lp_map(Dy,du)))))
    d_un = lp_add(lp_mul(du,n),lp_mul(u,dn))
    d_us = lp_add(lp_mul(du,s),lp_mul(u,ds))
    H = lp_add(H,lp_shift(lp_add(lp_scale(two,d_un),lp_scale(two*ν,d_us)),1))
    H = lp_add(H,lp_shift(lp_scale(two,lp_mul(n,dn)),2))
    H = lp_add(H,lp_shift(lp_add(lp_scale(-two*dq,cache.Dyu),
                                 lp_scale(-two*q,lp_map(Dy,du))),1))
    H = lp_add(H,lp_shift(lp_add(lp_scale(-dq,s),lp_scale(-q,ds)),2))
    return H
end

function local_DG_taylor_direction(cache,V,e)
    return local_assemble_G(local_H_taylor_direction(cache,V),local_mean(V),e)
end

#### Jacobian of G with respect to W, including ε=0.
function local_DG_taylor(candidate,sI,tI,J)
    inputs = local_parameter_jets(candidate,sI,tI)
    W,e,λ,h,box = inputs.W,inputs.e,inputs.λ,inputs.h,inputs.box
    S = ParameterSpace()×CosFourier(J,interval(1))
    operators = [LinearOperator(S,S,fill(interval(0),J+2,J+2))
                 for name = LOCAL_TAYLOR_FIELDS]
    cache = local_taylor_direction_cache(W,λ,h)
    for j = 1:J+2
        V = Sequence(S,fill(interval(0),J+2))
        coefficients(V)[j] = interval(1)
        direction = local_DG_taylor_direction(cache,V,e)
        for (name,operator) = zip(LOCAL_TAYLOR_FIELDS,operators)
            coefficients(operator)[:,j] .= coefficients(project(getproperty(direction,name),S))
        end
    end
    DGjet = FullTaylorJet(operators...,box)
    physical = local_physical_components(W,e,λ,h)
    a,Q,ν,m = physical.a,physical.Q,physical.ν,physical.m
    ax = Derivative(1)*a ; ay = Dy_fct_1D(a,h)
    B = m/h-Dy_fct_1D(a*a,h)/interval(2)+a*ay
    T = ax*ax+ay*ay
    v1 = interval(2)*B ; v2 = interval(2)*ν*T
    qa = Q-interval(2)*ν*a
    v3 = -interval(2)*qa*ax ; v4 = -interval(2)*qa*ay
    return (;DGjet,W,e,λ,a,v1,v2,v3,v4)
end

zero_coefficient(x::FullTaylorJet)=all(name->zero_coefficient(getproperty(x,name)),LOCAL_TAYLOR_FIELDS)


#### Majorize each input by its norm plus t. In the resulting polynomial
#### in t the coefficient of t², multiplied by 2!, bounds the Hessian.
#### The outer vector still indexes the powers of ε in Appendix B.1.
function local_second_bound(W,e,λ,h,r0)
    R = abs(component(W,1)[1])+norm(surface_D0_fct(component(W,2)),1)+r0
    variable = Sequence(Taylor(1),[R,interval(1)])
    q = variable ; z = variable ; v = variable
    E = interval(sup(abs(e))) ; L = abs(λ)
    τ = tanh(h) ; ν = abs(λ*(λ-τ)/τ) ; c = max(inv(h),coth(h))
    u = [z,v]
    n = lp_scale(interval(1.5)*c,lp_mul(u,u))
    s = lp_scale(interval(1)+c^2,lp_mul(u,u))
    B = [L,interval(0),inv(h)]
    H = [interval(2)*L^2*(inv(τ)+c)*v+q,
       (interval(2)/h+interval(4)*L*c/h)*z,
       (interval(2)/h+interval(4)*L*c/h)*v,
       interval(2)*c/h^2*z,interval(2)*c/h^2*v]
    H = lp_add(H,lp_mul(u,u))
    H = lp_add(H,lp_scale(interval(2),lp_mul(B,n)))
    H = lp_add(H,lp_mul(lp_mul(B,B),s))
    H = lp_add(H,lp_scale(interval(4)*ν*c,lp_mul(u,u)))
    H = lp_add(H,lp_shift(lp_add(lp_scale(interval(2),lp_mul(u,n)),lp_scale(interval(2)*ν,lp_mul(u,s))),1))
    H = lp_add(H,lp_shift(lp_mul(n,n),2))
    H = lp_add(H,lp_shift(lp_scale(interval(2)*c,lp_mul([q],u)),1))
    H = lp_add(H,lp_shift(lp_mul([q],s),2))
    bound = interval(0) ; power = interval(1) ; previous = interval(0)
    for j = 0:length(H)-1
        bound += power*(interval(2)*H[j+1][2])
        j>=1 && (bound+=previous*(interval(2)*H[j+1][2]))
        previous = power ; power *= E
    end
    return bound
end

#### Use the same Schur estimates as for the ordinary panels, with the
#### finite derivative and the residual of G, including ε = 0.
function proof_local_box(candidate,sI,tI;residual,r0=I"1e-4",verbose=false)
    all(p->all(isguaranteed,coefficients(p)),candidate.W_cheb) &&
        all(name->isguaranteed(getproperty(candidate,name)),(:h,:τ,:εmax,:λ0,:λ1)) &&
        all(p->all(isguaranteed,coefficients(p)),residual.G_cheb) &&
        all(p->all(isguaranteed,coefficients(p)),(residual.e,residual.λ)) ||
        throw(ArgumentError("Local candidates, parameters and residuals require guaranteed interval coefficients."))
    ((sI isa Interval && !isguaranteed(sI)) || (tI isa Interval && !isguaranteed(tI))) &&
        throw(ArgumentError("Local parameter boxes require guaranteed endpoints."))
    sI = interval(Float64,sI) ; tI = interval(Float64,tI)
    inf(sI)>=-1 && sup(sI)<=1 && inf(tI)>=-1 && sup(tI)<=1 ||
        throw(ArgumentError("Local parameter boxes must lie in [-1,1]²."))
    W = local_enclosure(candidate,sI,tI)
    e = interval(Float64,surface_polynomial_range(residual.e,sI,tI))
    λ = interval(Float64,surface_polynomial_range(residual.λ,sI,tI))
    h = interval(Float64,candidate.h) ; γ = -interval(1)
    ν = λ*(λ-tanh(h))/tanh(h)
    K0 = candidate.K0 ; K1 = 2K0+2 ; K2 = K1+2K0 ; K3 = K1+3K0 ; K4 = K1+4K0
    Sa1 = CosFourier(K1,interval(1))
    Sa2 = CosFourier(K2,interval(1)) ; Sa3 = CosFourier(K3,interval(1)) ; Sa4 = CosFourier(K4,interval(1))
    S1 = ParameterSpace()×Sa1 ; S2 = ParameterSpace()×Sa2 ; S3 = ParameterSpace()×Sa3
    U = local_physical(W,e,λ,h)
    a = component(U,2) ; Q = component(U,1)[1]
    m = h*λ-h^2/interval(2)-e^2
    Dxa = Derivative(1)*a ; Dya = Dy_fct_1D(a,h)
    B = m/h+γ*Dy_fct_1D(a^2,h)/interval(2)-γ*a*Dya
    v1 = interval(2)*B ; v2 = interval(2)*ν*(Dxa^2+Dya^2)
    v3 = -interval(2)*(Q-interval(2)*ν*a)*Dxa
    v4 = -interval(2)*(Q-interval(2)*ν*a)*Dya
    ii = complex(interval(0),interval(1))
    fields = local_DG_taylor(candidate,sI,tI,K3)
    DGjet = fields.DGjet
    symbol = full_jet_map(cos2exp,fields.v4)+full_jet_map(x->ii*sin2exp(x),fields.v3)
    weight = full_surface_affine_weight(symbol,K0)
    weight.success || return (;success=false,reason=weight.reason,s=sI,t=tI,winding=weight.winding)
    wjet = weight.wjet ; winding = weight.winding ; w = full_jet_range(wjet)
    A∞jet = full_jet_map(x->full_surface_tail_operator(x,h,K0,K3,K3,K1;augmented=true),wjet)
    A∞ = full_jet_range(A∞jet)
    DG0 = full_jet_range(DGjet)
    AKjet = full_surface_affine_inverse(DGjet,A∞jet,S1) ; AK = full_jet_range(AKjet)
    AKDjet = AKjet*DGjet ; AKD = full_jet_range(AKDjet)
    Z10 = surface_norm_op(full_jet_range(full_surface_schur_affine_taylor(DGjet,AKjet,A∞jet,S1)))
    DyMwjet = full_jet_map(x->full_surface_tail_operator(x,h,K0,K3,K4,K1),wjet)
    DGlow = full_jet_map(x->project(component(x,2,2),Sa1,Sa3),DGjet)
    lowtail = surface_D0_op(Sa4)*DyMwjet*DGlow*surface_D0_inv_op(Sa1)
    Z11 = surface_norm_op(full_jet_range(lowtail);firstrow=K1+2)
    DGq = full_jet_map(x->project(component(x,2,1),ParameterSpace(),Sa3),DGjet)
    qtail = surface_D0_op(Sa4)*DyMwjet*DGq
    Z11q = surface_norm_op(full_jet_range(qtail);firstrow=K1+2)
    Z11 = max(Z11,Z11q)
    Z12 = surface_norm_op(full_jet_range(surface_D0_op(S1)*AKDjet*surface_D0_inv_op(S3));firstcol=K1+3)
    ratio = interval(K1+2)/interval(K1+1)
    inverse_defect = norm(w*(cos2exp(v4)+ii*sin2exp(v3))-interval(1),1)
    D = LinearOperator(Fourier(K0,interval(1)),Fourier(K0,interval(1)),Diagonal([
        k==0 ? -inv(h) : interval(k)-abs(interval(k))*coth(h*abs(interval(k))) for k=-K0:K0]))
    aX = norm(surface_D0_fct(a),1)
    main1 = norm(w*cos2exp(v1)*(D*cos2exp(a)),1) ; main2 = norm(w*cos2exp(v2),1)
    inverse_defect = min(inverse_defect,norm(full_jet_range(wjet*symbol-interval(1)),1))
    main1 = min(main1,norm(full_jet_range(wjet*full_jet_map(cos2exp,fields.v1)*
        full_jet_map(x->D*cos2exp(x),fields.a)),1))
    main2 = min(main2,norm(full_jet_range(wjet*full_jet_map(cos2exp,fields.v2)),1))
    δ = (inverse_defect+interval(2)*norm(w*cos2exp(v4),1)*exp(-interval(2K0)*h)/(interval(1)-exp(-interval(2K0)*h)))*ratio
    Z∞ = (main1+main2)*ratio/interval(K1+1)
    Z∞ += interval(4)*norm(w*cos2exp(v1),1)*exp(-interval(2K0)*h)/(interval(1)-exp(-interval(2K0)*h))*interval(K0)*ratio*aX+δ
    Z1 = max(Z10+Z11,(interval(1)+Z12)*Z∞)
    A = project(AK,S1,S1)-project(AKD*A∞,S1,S3)+project(A∞,S1,S2)
    normA = max(surface_norm_op(surface_D0_op(S2)*A),(interval(1)+Z12)*ratio*norm(w,1))
    Y_operator = normA*local_residual_norm(residual,sI,tI)
    #### G has support ≤4K0 and multiplication by w adds at most K0.
    #### Thus S3 (order5K0+2) contains the ENTIRE vector A∞G. The finite
    #### Schur component only reads rows≤K1, so the next DG action is complete.
    Gvalues = Sequence(S3,fill(interval(0),K3+2))
    for j = eachindex(residual.G_cheb)
        coefficients(Gvalues)[j]=interval(Float64,surface_polynomial_range(residual.G_cheb[j],sI,tI))
    end
    tailG = A∞*Gvalues
    AG = project(AK*(Gvalues-DG0*tailG),S3)+tailG
    Y_preconditioned = abs(component(AG,1)[1])+norm(surface_D0_fct(component(AG,2)),1)
    Y = min(Y_operator,Y_preconditioned)
    Z2 = normA*local_second_bound(W,e,λ,h,r0)
    radii = surface_radii(Y,Z1,Z2,r0)
    verbose && println("  local Y=$Y, Z₁=$Z1, Z₂=$Z2, success=$(radii.success)")
    return merge((;Y,Z1,Z2,normA,Y_operator,Y_preconditioned,Z10,Z11,Z11q,Z12,Z∞,winding,s=sI,t=tI,r0,
        guaranteed = all(isguaranteed,(Y,Z1,Z2,normA))),radii)
end

function local_partition_complete(records;domain=((-1.0,1.0),(-1.0,1.0)))
    isempty(records) && return false
    rectangle(b)=map(x->map(Rational{BigInt},x),b)
    target = rectangle(domain) ; boxes = [rectangle(r.box) for r in records]
    all(b->all(k->target[k][1]<=b[k][1]<b[k][2]<=target[k][2],1:2),boxes) || return false
    for i = 1:length(boxes),j=i+1:length(boxes)
        all(k->max(boxes[i][k][1],boxes[j][k][1])<min(boxes[i][k][2],boxes[j][k][2]),1:2) && return false
    end
    area(b)=(b[1][2]-b[1][1])*(b[2][2]-b[2][1])
    return sum(area,boxes)==area(target)
end

function local_glue_boxes(candidate,boxes)
    domain = ((-1.0,1.0),(-1.0,1.0))
    covered = local_partition_complete(boxes;domain)
    rm = isempty(boxes) ? Inf : maximum(sup(b.bounds.rm) for b in boxes)
    rp = isempty(boxes) ? 0.0 : minimum(inf(b.bounds.rp) for b in boxes)
    glued = covered && nextfloat(rm)<rp && all(b->b.bounds.success&&b.bounds.guaranteed&&
        b.bounds.winding.success&&all(isguaranteed,(b.bounds.Y,b.bounds.Z1,b.bounds.Z2,b.bounds.normA)),boxes)
    r = glued ? interval(min(1.125rm,prevfloat(rp))) : nothing
    if glued
        glued = all(sup(interval(sup(b.bounds.Y))-(interval(1)-interval(sup(b.bounds.Z1)))*r+
            interval(sup(b.bounds.Z2))*r^2/interval(2))<0 &&
            sup(interval(sup(b.bounds.Z1))+interval(sup(b.bounds.Z2))*r)<1 for b in boxes)
    end
    α = surface_polynomial_range(candidate.W_cheb[3],interval(domain[1]...),interval(domain[2]...))
    αlower = glued ? inf(α-interval(BigFloat,r)/interval(BigFloat,4)) : -Inf
    return (;success=glued&&αlower>0,covered,glued,r,rm,rp,αlower,boxes,domain)
end


#### The original γ=-5 local branch, in its physical norm.
function physical_local_scale(S;inverse=false)
    K = order(S[2]) ; r5 = sqrt(interval(5))
    values = fill(inverse ? interval(5) : interval(1//5),K+2)
    values[1]=inverse ? interval(1//5) : interval(5)
    values[3]=inverse ? r5 : inv(r5)
    LinearOperator(S,S,Diagonal(values))
end
function physical_local_profile_inverse(S)
    K = order(S) ; values = fill(interval(5),K+1) ; values[2]=sqrt(interval(5))
    LinearOperator(S,S,Diagonal(values))
end
physical_local_norm(U)=abs(component(U,1)[1])+norm(surface_D0_fct(component(U,2)),1)

#### Direct Hessian of the ORIGINAL physical desingularized G. Separate
#### scalar, first-mode and complementary-profile values avoid replacing all
#### three by the large Bernoulli scalar. The directional bounds remain one.
function physical_local_second_bound(V,ε,λ,h,r0)
    q,z,v = local_split(V)
    qb = Sequence(Taylor(1),[abs(q)+r0,interval(1)])
    zb = Sequence(Taylor(1),[norm(surface_D0_fct(z),1)+r0,interval(1)])
    vb = Sequence(Taylor(1),[norm(surface_D0_fct(v),1)+r0,interval(1)])
    E = interval(sup(abs(ε))) ; Λ = abs(λ) ; γ = interval(5) ; g = interval(1)
    c = max(inv(h),coth(h)) ; τ = tanh(h)
    u = [zb,vb] ; n = lp_scale(interval(3//2)*c,lp_mul(u,u))
    s = lp_scale(interval(1)+c^2,lp_mul(u,u))
    flat = [Λ,interval(0),inv(h)]
    H = [interval(2)*Λ^2*(inv(τ)+c)*vb+qb,
       (interval(2)*γ/h+interval(4)*Λ*c/h)*zb,
       (interval(2)*γ/h+interval(4)*Λ*c/h)*vb,
       interval(2)*c/h^2*zb,interval(2)*c/h^2*vb]
    H = lp_add(H,lp_scale(γ^2,lp_mul(u,u)))
    H = lp_add(H,lp_scale(interval(2)*γ,lp_mul(flat,n)))
    H = lp_add(H,lp_mul(lp_mul(flat,flat),s))
    H = lp_add(H,lp_scale(interval(4)*g*c,lp_mul(u,u)))
    H = lp_add(H,lp_shift(lp_add(lp_scale(interval(2)*γ^2,lp_mul(u,n)),
        lp_scale(interval(2)*g,lp_mul(u,s))),1))
    H = lp_add(H,lp_shift(lp_scale(γ^2,lp_mul(n,n)),2))
    H = lp_add(H,lp_shift(lp_scale(interval(2)*c,lp_mul([qb],u)),1))
    H = lp_add(H,lp_shift(lp_mul([qb],s),2))
    bound = interval(0) ; power = interval(1) ; previous = interval(0)
    for j = 0:length(H)-1
        bound += power*(interval(2)*H[j+1][2])
        j>=1&&(bound+=previous*(interval(2)*H[j+1][2]))
        previous = power ; power *= E
    end
    return bound
end

function original_local_physical_box(candidate,provenance,sI,tI;residual,r0=I"1e-4",verbose=true)
    sI = interval(Float64,sI) ; tI = interval(Float64,tI)
    K0 = candidate.K0 ; K1 = 2K0+2 ; K2 = K1+2K0 ; K3 = K1+3K0 ; K4 = K1+4K0
    Sa1 = CosFourier(K1,interval(1)) ; Sa3 = CosFourier(K3,interval(1)) ; Sa4 = CosFourier(K4,interval(1))
    S1 = ParameterSpace()×Sa1 ; S2 = ParameterSpace()×CosFourier(K2,interval(1)) ; S3 = ParameterSpace()×Sa3
    h = interval(Float64,candidate.h)
    fields = local_DG_taylor(candidate,sI,tI,K3)
    DG = fields.DGjet ; box = DG.box ; ii = complex(interval(0),interval(1))
    symbol = full_jet_map(cos2exp,fields.v4)+full_jet_map(x->ii*sin2exp(x),fields.v3)
    weight = full_surface_affine_weight(symbol,K0)
    weight.success || return (;success=false,reason=weight.reason,s=sI,t=tI)
    wjet = weight.wjet ; w = full_jet_range(wjet)
    A∞ = full_jet_map(x->full_surface_tail_operator(x,h,K0,K3,K3,K1;augmented=true),wjet)
    AK = full_surface_affine_inverse(DG,A∞,S1) ; AKD = AK*DG
    L1 = physical_local_scale(S1);T1=physical_local_scale(S1;inverse=true)
    T3 = physical_local_scale(S3;inverse=true)
    defect = full_surface_schur_affine_taylor(DG,AK,A∞,S1)
    Z10 = surface_norm_op(full_jet_range(L1*defect*T1))
    tail = full_jet_map(x->full_surface_tail_operator(x,h,K0,K3,K4,K1),wjet)
    profile = full_jet_map(x->project(component(x,2,2),Sa1,Sa3),DG)
    lowtail = interval(1//5)*surface_D0_op(Sa4)*tail*profile*
        physical_local_profile_inverse(Sa1)*surface_D0_inv_op(Sa1)
    Z11profile = surface_norm_op(full_jet_range(lowtail);firstrow=K1+2)
    qcolumn = full_jet_map(x->project(component(x,2,1),ParameterSpace(),Sa3),DG)
    qtail = interval(1//25)*surface_D0_op(Sa4)*tail*qcolumn
    Z11q = surface_norm_op(full_jet_range(qtail);firstrow=K1+2)
    Z11 = max(Z11profile,Z11q)
    Z12 = surface_norm_op(full_jet_range(surface_D0_op(S1)*L1*AKD*T3*surface_D0_inv_op(S3));firstcol=K1+3)
    ratio = interval(K1+2)/interval(K1+1)
    inverse_defect = norm(full_jet_range(wjet*symbol-interval(1)),1)
    D = LinearOperator(Fourier(K0,interval(1)),Fourier(K0,interval(1)),Diagonal([
        k==0 ? -inv(h) : interval(k)-abs(interval(k))*coth(h*abs(interval(k))) for k=-K0:K0]))
    main1 = norm(full_jet_range(wjet*full_jet_map(cos2exp,fields.v1)*full_jet_map(x->D*cos2exp(x),fields.a)),1)
    main2 = norm(full_jet_range(wjet*full_jet_map(cos2exp,fields.v2)),1)
    v1 = full_jet_range(fields.v1) ; v4 = full_jet_range(fields.v4) ; a = full_jet_range(fields.a)
    expterm = exp(-interval(2K0)*h)/(interval(1)-exp(-interval(2K0)*h))
    δ = (inverse_defect+interval(2)*norm(w*cos2exp(v4),1)*expterm)*ratio
    Z∞ = (main1+main2)*ratio/interval(K1+1)+
        interval(4)*norm(w*cos2exp(v1),1)*expterm*interval(K0)*ratio*norm(surface_D0_fct(a),1)+δ
    Z1 = max(Z10+Z11,(interval(1)+Z12)*Z∞)
    AKrange = full_jet_range(AK) ; AKDrange = full_jet_range(AKD) ; A∞range = full_jet_range(A∞)
    A = project(AKrange,S1,S1)-project(AKDrange*A∞range,S1,S3)+project(A∞range,S1,S2)
    normA = max(surface_norm_op(surface_D0_op(S2)*physical_local_scale(S2)*A*physical_local_scale(S1)),
        (interval(1)+Z12)*ratio*norm(w,1)/interval(25))
    R = [full_polynomial_jet(p,box) for p in residual.G_cheb]
    while length(R)<K3+2 ; push!(R,full_jet_constant(interval(0),box)) ; end
    Rjet = full_sequence_jet(S3,R)
    tailR = A∞*Rjet
    correction = AK*full_jet_map(x->project(x,S1),Rjet-DG*tailR)
    AG = full_jet_map(x->project(x,S3),correction)+tailR
    Yshort = physical_local_norm(full_jet_range(physical_local_scale(S3)*AG))
    V = physical_local_scale(space(fields.W.c))*full_jet_range(fields.W)
    ε = sqrt(interval(5))*full_jet_range(fields.e) ; λ = interval(5)*full_jet_range(fields.λ)
    Z2 = normA*physical_local_second_bound(V,ε,λ,h,r0)
    d = interval(Float64,provenance.original_centre_difference)
    Y = Yshort+(interval(1)+Z1)*d+Z2*d^2/interval(2)
    Z1original = Z1+Z2*d
    public_r0 = r0/interval(2)
    sup(public_r0+d)<inf(r0) || error("Original-centre nonlinear tube is not contained in the verified tube.")
    radii = surface_radii(Y,Z1original,Z2,public_r0)
    guaranteed = all(isguaranteed,(Y,Z1original,Z2,normA,Yshort,Z10,Z11,Z12,Z∞))
    guaranteed || error("Physical local proof lost guaranteed interval arithmetic.")
    verbose && println("  Y = ",Y,", Z₁ = ",Z1original,", Z₂ = ",Z2)
    flush(stdout)
    return merge((;Y,Z1=Z1original,Z2,normA,Yshort,Z10,Z11,Z11q,Z12,Z∞,
        original_centre_difference = d,r0=public_r0,s=sI,t=tI,winding=weight.winding,guaranteed),radii)
end


function original_local_public_state(candidate,provenance)
    return setprecision(candidate.bits) do
        e,λ = local_parameters(candidate) ; σ = surface_mul(e,e)
        ν = surface_mul(λ,λ-candidate.τ)/candidate.τ
        μ = candidate.h*λ-candidate.h^2/interval(BigFloat,2)-σ
        flatQ = interval(BigFloat,2)*candidate.h*ν+surface_mul(λ-σ/candidate.h,λ-σ/candidate.h)
        V = provenance.original_V_cheb ; root5 = sqrt(interval(BigFloat,5))
        S = Chebyshev(10)⊗Chebyshev(0)
        q = project(flatQ+surface_mul(σ,V[1])/interval(BigFloat,5),S)
        a = [project(surface_mul(k==1 ? root5*e : interval(BigFloat,5)*σ,V[k+2]),S)
            for k = 0:provenance.original_K]
        a[1]=a[1]+candidate.h
        (;U_cheb=[q;a],K0=provenance.original_K,N=(10,0),bits=candidate.bits,h=candidate.h,
            mu_cheb = μ,nu_cheb=ν,ν0=interval(BigFloat,1//25),ν1=interval(BigFloat,1//25))
    end
end


#### The first cosine mode has H₁ weight four. Retaining its sign fixes
#### the positive local branch and gives the monotonicity orientation.
function original_local_signed_primary_norm(provenance,r)
    p = provenance.original_V_cheb[3]
    return interval(BigFloat,4)*(p[(0,0)]-norm(p-p[(0,0)],1))-interval(BigFloat,r)
end
