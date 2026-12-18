function check_wave_parameters(candidate)
    S = Chebyshev(0)⊗Chebyshev(0)
    candidate.K0==200 && length(candidate.U_cheb)==202 && candidate.N==(0,0) &&
        all(p->space(p)==S,candidate.U_cheb) && space(candidate.mu_cheb)==S && space(candidate.nu_cheb)==S || error("Expected a complete constant isolated K200 point.")
    expected = ((candidate.h,interval(BigFloat,2)),(candidate.mu_cheb[(0,0)],interval(BigFloat,-17//100)),
        (candidate.nu_cheb[(0,0)],interval(BigFloat,1//25)),
        (candidate.ν0,interval(BigFloat,1//25)),(candidate.ν1,interval(BigFloat,1//25)))
    all(isguaranteed(a)&&issubset_interval(b,a) for (a,b) in expected) || error("Incorrect isolated physical equation.")
    true
end

#### Newton–Kantorovich bounds in the physical norm for the isolated wave.

function isolated_state_scale(S;inverse=false)
    values = fill(interval(1),dimension(S)) ; values[1]=inverse ? interval(1//25) : interval(25)
    LinearOperator(S,S,Diagonal(values))
end
function isolated_residual_scale(S)
    values = fill(interval(1//25),dimension(S)) ; values[1]=interval(1)
    LinearOperator(S,S,Diagonal(values))
end


function bounds_wave(candidate;residual)
    setprecision(candidate.bits)
    check_approximation(candidate)
    check_wave_parameters(candidate)
    surface_check_residual(candidate,residual)
    K = candidate.K0 ; K1 = 2K ; K2 = 4K ; K3 = 5K ; K4 = 6K
    Sa1 = CosFourier(K1,interval(1)) ; Sa3 = CosFourier(K3,interval(1)) ; Sa4 = CosFourier(K4,interval(1))
    S1 = ParameterSpace()×Sa1 ; S2 = ParameterSpace()×CosFourier(K2,interval(1)) ; S3 = ParameterSpace()×Sa3
    h = interval(Float64,candidate.h) ; sI = interval(-1,1) ; tI = interval(-1,1)
    fields = full_DF_taylor(candidate,sI,tI,Sa3) ; DF = fields.DFjet
    ii = complex(interval(0),interval(1))
    symbol = full_jet_map(cos2exp,fields.v4)+full_jet_map(x->ii*sin2exp(x),fields.v3)
    weight = full_surface_affine_weight(symbol,K)
    weight.success || error("Original point tail-weight homotopy failed.")
    wjet = weight.wjet ; w = full_jet_range(wjet)
    A∞jet = full_jet_map(x->full_surface_tail_operator(x,h,K,K3,K3;augmented=true),wjet)
    AKjet = full_surface_affine_inverse(DF,A∞jet,S1) ; AKDjet = AKjet*DF
    L1 = isolated_state_scale(S1);T1=isolated_state_scale(S1;inverse=true);T3=isolated_state_scale(S3;inverse=true)
    Z10 = surface_norm_op(full_jet_range(L1*full_surface_schur_affine_taylor(DF,AKjet,A∞jet,S1)*T1))
    tail = full_jet_map(x->full_surface_tail_operator(x,h,K,K3,K4),wjet)
    profile = full_jet_map(x->project(component(x,2,2),Sa1,Sa3),DF)
    Z11profile = surface_norm_op(full_jet_range(surface_D0_op(Sa4)*tail*profile*surface_D0_inv_op(Sa1));firstrow=K1+2)
    qcolumn = full_jet_map(x->project(component(x,2,1),ParameterSpace(),Sa3),DF)
    Z11q = surface_norm_op(full_jet_range(interval(1//25)*surface_D0_op(Sa4)*tail*qcolumn);firstrow=K1+2)
    Z11 = max(Z11profile,Z11q)
    Z12 = surface_norm_op(full_jet_range(surface_D0_op(S1)*L1*AKDjet*T3*surface_D0_inv_op(S3));firstcol=K1+3)
    ratio = interval(K1+2)/interval(K1+1)
    a = full_jet_range(fields.a) ; Q = full_jet_range(fields.Q)
    v1 = full_jet_range(fields.v1) ; v2 = full_jet_range(fields.v2) ; v3 = full_jet_range(fields.v3) ; v4 = full_jet_range(fields.v4)
    D = LinearOperator(Fourier(K,interval(1)),Fourier(K,interval(1)),Diagonal([
        k==0 ? -inv(h) : interval(k)-abs(interval(k))*coth(h*abs(interval(k))) for k=-K:K]))
    inverse_defect = norm(full_jet_range(wjet*symbol-interval(1)),1)
    main1 = norm(w*cos2exp(v1)*(D*cos2exp(a)),1) ; main2 = norm(w*cos2exp(v2),1)
    e = exp(-interval(2K)*h)/(interval(1)-exp(-interval(2K)*h))
    δ = (inverse_defect+interval(2)*norm(w*cos2exp(v4),1)*e)*ratio
    aX = norm(surface_D0_fct(a),1)
    Z∞ = (main1+main2)*ratio/interval(K1+1)+interval(4)*norm(w*cos2exp(v1),1)*e*interval(K)*ratio*aX+δ
    Z1 = max(Z10+Z11,(interval(1)+Z12)*Z∞)
    AK = full_jet_range(AKjet) ; AKD = full_jet_range(AKDjet) ; A∞ = full_jet_range(A∞jet) ; DF0 = full_jet_range(DF)
    A = project(AK,S1,S1)-project(AKD*A∞,S1,S3)+project(A∞,S1,S2)
    normA = max(surface_norm_op(surface_D0_op(S2)*isolated_state_scale(S2)*A*isolated_residual_scale(S1)),
        (interval(1)+Z12)*ratio*norm(w,1)/interval(25))
    c = fill(interval(0),K3+2)
    c[1]=interval(Float64,surface_polynomial_range(residual.mean,sI,tI))
    for k = 0:residual.K ; c[k+2]=interval(Float64,surface_polynomial_range(residual.f[k+1],sI,tI)) ; end
    R = Sequence(S3,c) ; tailR = A∞*R
    AG = isolated_state_scale(S3)*(project(AK*project(R-DF0*tailR,S1),S3)+tailR)
    Yscalar = abs(component(AG,1)[1]) ; Yprofile = norm(surface_D0_fct(component(AG,2)),1) ; Y = Yscalar+Yprofile
    r0 = I"1e-4";γ=-interval(5);g=interval(1);m=interval(-17//20);Qp=interval(25)*Q
    B = m/h+γ*Dy_fct_1D(a^2,h)/interval(2)-γ*a*Dy_fct_1D(a,h)
    cdy = max(inv(h),coth(h)) ; ar = aX+r0
    Br = norm(B,1)+interval(3)*abs(γ)*cdy*aX*r0+interval(3//2)*abs(γ)*cdy*r0^2
    Cr = norm(Qp-interval(2)*g*a,1)+(interval(1)+interval(2)*g)*r0
    Hessian = interval(18)*γ^2*cdy^2*ar^2+interval(6)*abs(γ)*cdy*Br+
        interval(2)*(interval(1)+cdy^2)*Cr+interval(4)*(interval(1)+interval(2)*g)*(interval(1)+cdy^2)*ar
    Z2 = normA*Hessian
    all(isguaranteed,(Y,Z1,Z2,normA))||error("Physical point bound lost interval guarantee.")
    return (;Y,Z1,Z2,normA,Yscalar,Yprofile,Z10,Z11,Z11q,Z12,Z∞,r0,winding=weight.winding)
end


#### Theorem 9.1. The two point radii refer to U_big in physical variables.
function proof_wave()
    K0 = 200
    setprecision(384)

    #### The physical approximate solution and its normalized coefficients.
    file = joinpath(@__DIR__,"U.jld2")
    U_cheb = load(file,"U_cheb")
    parameters = load(file,"parameters")
    U = (;U_cheb,parameters...)
    U_big = setprecision(256) do ; load(file,"U_big") ; end
    @assert U.K0 == K0 && U.N == (0,0) && length(U_cheb) == K0+2
    @assert all(p -> space(p) == Chebyshev(0)⊗Chebyshev(0),U_cheb)
    @assert all(p -> all(isguaranteed,coefficients(p)),U_cheb)
    @assert space(U_big) == ParameterSpace()×CosFourier(K0,interval(1))
    @assert all(isguaranteed,coefficients(U_big))
    @assert all(issubset_interval(y,x) for (x,y) in
        ((U.h,interval(BigFloat,2)),(U.mu_cheb[(0,0)],interval(BigFloat,-17//100)),
         (U.nu_cheb[(0,0)],interval(BigFloat,1//25))))

    #### Compute the residual in extended precision, then A_K, w, Y, Z₁ and Z₂.
    residual = full_surface_residual(U)
    bounds = bounds_wave(U;residual)
    Y = bounds.Y ; Z1 = bounds.Z1 ; Z2 = bounds.Z2

    #### Transfer to the saved physical centre. Only Q changes under the scaling.
    δ = interval(BigFloat,0)
    for j = 1:K0+2
        u = U_cheb[j][(0,0)]*(j==1 ? interval(BigFloat,25) : interval(BigFloat,1))
        δ += interval(BigFloat,j<=2 ? 1 : 2*(j-1))*abs(interval(BigFloat,coefficients(U_big)[j])-u)
    end
    @assert sup(δ) <= big"1e-70"
    δ = interval(Float64,δ)

    #### Both printed radii satisfy the radii polynomial and contraction tests.
    r⁻ = I"1.16e-35" ; r⁺ = I"1.857e-7"
    R,success = interval_of_existence(interval(BigFloat,sup(Y)),interval(BigFloat,sup(Z1)),
        interval(BigFloat,sup(Z2)),BigFloat(inf(bounds.r0)))
    @assert success && issubset_interval(interval(r⁻-δ,r⁺+δ),R)
    p(r) = Y-(interval(1)-Z1)*r+Z2*r^2/interval(2)
    q(r) = Z1+Z2*r
    @assert all(sup(p(r))<0 && sup(q(r))<1 for r in (r⁻-δ,r⁺+δ))
    @assert sup(Y)<=inf(I"9.21540e-36") && sup(Z1)<=inf(I".101130") && sup(Z2)<=inf(I"3.58733e6")
    @assert sup(r⁺+δ)<inf(bounds.r0)
    printed_p(r) = I"9.21540e-36"-(interval(1)-I".101130")*r+I"3.58733e6"*r^2/interval(2)
    printed_q(r) = I".101130"+I"3.58733e6"*r
    @assert all(sup(printed_p(r))<0 && sup(printed_q(r))<1 for r in (r⁻,r⁺))

    #### Positivity, closed-strip regularity, monotonicity, injectivity and overhang.
    U_float = surface_geometry_coefficients(U)
    geometry = nothing
    for ϵx in (.1,.05,.025,.0125)
        geometry = surface_geometry_box(U,U_float,interval(0),interval(0),I"1e-10";
            dx = .005,ϵx,monotonicity=true)
        geometry.physical_overhang && break
    end
    @assert geometry.positive && geometry.nonstagnating && geometry.strip_regular
    @assert geometry.monotone && geometry.injective && geometry.physical_overhang
    @assert sup(r⁻)<1e-10
    @assert bounds.winding.success && bounds.winding.winding == 0
    return (;candidate=U,bounds,geometry,δ,r⁻,r⁺,pminus=p(r⁻),qminus=q(r⁻),pplus=p(r⁺),qplus=q(r⁺))
end


function show_wave_bounds(wave)
    println("\nEXISTENCE PROOF of the isolated wave at m = -0.85, γ = -5")
    (;Y,Z1,Z2,normA) = wave.bounds
    (;r⁻,r⁺,pminus,qminus,pplus,qplus) = wave
    @show Y Z1 Z2 normA r⁻ r⁺ pminus qminus pplus qplus
end
