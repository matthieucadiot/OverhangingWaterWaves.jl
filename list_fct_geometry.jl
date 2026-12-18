#### Geometry of the exact profiles in the H₁ validation tube.
#### The parameter maps are the saved mu_cheb and nu_cheb polynomials.
#### Include list_fct.jl before this file.
using RadiiPolynomial, IntervalArithmetic, LinearAlgebra, JLD2

#### The C² identity uses its own finite weight and convolution defect.
#### Its namespace leaves the shared Fourier operators unchanged.
module SurfaceDerivativeBounds
using RadiiPolynomial, IntervalArithmetic, LinearAlgebra
import ..cos2exp, ..sin2exp, ..Dy_fct_1D

################# Second derivative of the free surface #################
#### For a true solution,  D_x² ã = T(Ũ)*(D_x ã) + (D_y ã)*(𝓗_h T(Ũ))  with  T = T₀ * ((Q-2ga)² * ((D_x a)²+(D_y a)²))⁻¹  and
####     T₀(U) = (Q-2ga) * [ γ (𝒞[a]D_x a)*N(a) + g (D_x a)*((D_x a)² + (D_y a)²) ],
####     N(a) = m D_y e₀ + γ/2 D_y(a²) - γ a*(D_y a)   (numerator of the Bernoulli condition, f = N² - (Q-2ga)*|∇a|²),
####     𝒞[a]u = D_y(a*u) - a*(D_y u) - (D_y a)*u        (commutator of the jacobian),  γ 𝒞[a](D_x a) = D_x N(a).
#### The inverse of (Q-2ga)²|∇a|² is approximated by 4|w|², where w ≈ (iv₃+v₄)⁻¹ = (-2(Q-2ga)*(iD_x a + D_y a))⁻¹ is the weight
#### of the approximate inverse A∞ (hence the factor 4 = 2², and the factor 2 in ε₁ below).

#### ℓ¹ and X norms of cosine/sine series, computed on the exponential representation (norm of the even/odd extension on ℤ)
nl1(a::Sequence{<:CosFourier}) = norm(cos2exp(a),1)
nl1(a::Sequence{<:SinFourier}) = norm(sin2exp(a),1)
nX(a::Sequence{<:CosFourier}) = (K = order(a) ; norm((interval(1) .+ abs.(interval.(-K:K))) .* cos2exp(a),1))

#### periodic Hilbert transform on the strip  𝓗_h : (𝓗_h v)_n = i tanh(n h) v_n   (θ = 𝓗_h(log f - [log f]) for the angle θ of η_y + iη_x)
Hh(v, h) = Sequence(space(v), [ complex(interval(0),interval(1))*tanh(interval(k)*h) for k = -order(v):order(v) ] .* coefficients(v))

#### D_y on a sine series (no zero mode) : (D_y s)_n = n coth(n h) s_n
function Dy_fct_1D_sin(U,d)
    K = order(space(U))
    dn = interval.(1:K)
    return (dn.*coth.(d*dn)).*U
end

#### N(a)  (cosine)
function N_fct(a, m, h, γ)
    e0 = Sequence(space(a), interval.(zeros(size(a)[1]))) ; e0[0] = interval(1)
    return m*Dy_fct_1D(e0,h) + interval(0.5)*γ*Dy_fct_1D(a^2,h) - γ*a*Dy_fct_1D(a,h)
end

#### 𝒞[a](D_x a) = D_y(a*D_x a) - a*(D_y D_x a) - (D_y a)*(D_x a)   (sine)
function CDxa_fct(a, h)
    Dxa = Derivative(1)*a
    return Dy_fct_1D_sin(a*Dxa,h) - a*Dy_fct_1D_sin(Dxa,h) - Dy_fct_1D(a,h)*Dxa
end

#### T₀(ā), a sine series, returned in the exponential (full Fourier) representation.
function T0(a, Q, m, h, γ, g)
    e0 = Sequence(space(a), interval.(zeros(size(a)[1]))) ; e0[0] = interval(1)
    Dxa = Derivative(1)*a ; Dya = Dy_fct_1D(a,h)
    qa = Q*e0 - interval(2)*g*a
    return sin2exp(qa*(γ*CDxa_fct(a,h)*N_fct(a,m,h,γ) + g*Dxa*(Dxa^2 + Dya^2)))
end

#### 4|w|² = 4 w * w⋆ = 4 w * reverse(w)  (w has real coefficients) : approximate inverse of (Q-2ga)²*((D_x a)²+(D_y a)²)
w2_fct(w) = interval(4)*w*reverse(w)

#### T̄(ā) = 4|w|² * T₀(ā)
Tbar(a, Q, m, h, γ, g, w) = w2_fct(w) * T0(a, Q, m, h, γ, g)

#### approximate second derivative  ā_xx = T̄(ā)*(D_x ā) + (D_y ā)*(𝓗_h T̄(ā)),  returned as a cosine series.
function axx(a, Q, m, h, γ, g, w)
    Tb = Tbar(a, Q, m, h, γ, g, w)
    v  = Tb*sin2exp(Derivative(1)*a) + cos2exp(Dy_fct_1D(a,h))*Hh(Tb, h)                # exponential representation (even, real)
    K  = order(v)
    return Sequence(CosFourier(K,interval(1)), real.(v[0:K]))  # even real part → cosine series
end

#### Rigorous upper bound for the error on the second derivative of the solution :
####     ‖ D_x² ã - ā_xx ‖_{ℓ¹} ≤ bound_error_axx(...)
#### a,Q : candidate (CosFourier) and parameter ; w,δ : weight and defect of Lemma "asymptotic approximate inverse" ; r0 : validation radius.
function bound_error_axx(a, Q, m, h, γ, g, w, δ, r0)
    cth = coth(h) ; max_h = maximum([interval(1) interval(1)/h])
    Dxa = Derivative(1)*a ; Dya = Dy_fct_1D(a,h) ; Dya2 = Dy_fct_1D(a^2,h)
    CDxa = CDxa_fct(a,h)                                        # 𝒞[ā]D_x ā
    w2 = w2_fct(w) ; nT = norm(Tbar(a,Q,m,h,γ,g,w),1)          # 4|w|², ‖T̄(ā)‖_{ℓ1}
    aX = nX(a) ; al1 = nl1(a)                                   # ‖ā‖_X , ‖ā‖_{ℓ1}

    #### ε₁ ≥ ‖e₀ - w*(iṽ₃+ṽ₄)‖_{ℓ1} ≤ δ + ‖w‖ ‖(iṽ₃+ṽ₄) - (iv̄₃+v̄₄)‖, with iv₃+v₄ = -2(Q-2ga)*(iD_xa+D_ya) (hence the factor 2)
    ε1 = δ + interval(2)*norm(w,1)*( max(interval(1),interval(2)*g)*(interval(1)+cth)*aX
           + (abs(Q)+r0+interval(2)*g*(al1+r0))*(interval(1)+cth) )*r0

    #### ‖T₀(ã)-T₀(ā)‖_{ℓ1} via the telescoping product bound of Lemma "estimate difference of products".
    #### For each factor X(a) of T₀ we carry the pair (β,d):
    ####     β  = an upper bound on ‖X(ã)‖_{ℓ1}        (the size of the factor at the true solution)
    ####     d  = an upper bound on ‖X(ã)-X(ā)‖_{ℓ1}   (the "error term" of that factor)
    #### β is always  ‖X(ā)‖_{ℓ1} (computable) + d ; the error d propagates through products by
    #### d_{u*v} = d_u β_v + β_u d_v .  We use ‖ã-ā‖_X ≤ r0 and the operator bounds
    #### ‖D_x b‖_{ℓ1} ≤ ‖b‖_X ,  ‖D_y b‖_{ℓ1} ≤ coth(h)‖b‖_X  and  ‖𝒞[b]u‖_{ℓ1} ≤ 2max{1,1/h}‖b‖_X‖u‖_{ℓ1}.
    dX2     = interval(2)*(aX+r0)*r0                            # ‖ã²-ā²‖_X ≤ 2 r0 (‖ā‖_X+r0)
    βa,da   = al1+r0, r0                                        # factor  a   : d = ‖ã-ā‖_{ℓ1} ≤ r0
    βx,dx   = nl1(Dxa)+r0,           r0                         # factor  D_x a : d = ‖D_x(ã-ā)‖_{ℓ1} ≤ ‖ã-ā‖_X ≤ r0
    βy,dy   = nl1(Dya)+cth*r0,       cth*r0                     # factor  D_y a : d ≤ coth(h)‖ã-ā‖_X ≤ coth(h) r0
    βy2,dy2 = nl1(Dya2)+cth*dX2,     cth*dX2                    # factor  D_y(a²) : d ≤ coth(h)‖ã²-ā²‖_X = coth(h) dX2
    βay,day = βa*βy,                 da*βy+βa*dy                # factor  a*(D_y a)
    βN,dN   = abs(m)/h+abs(γ)*(interval(0.5)*βy2+βay), abs(γ)*(interval(0.5)*dy2+day)   # N = m/h + γ/2 D_y(a²) - γ a*(D_y a) ; the constant m/h has zero error
    dC      = interval(2)*max_h*r0*(interval(2)*aX+r0)          # 𝒞[a]D_x a : ‖𝒞[ã-ā]D_xã‖ + ‖𝒞[ā]D_x(ã-ā)‖ ≤ 2max{1,1/h}(r0(‖ā‖_X+r0) + ‖ā‖_X r0)
    βC      = nl1(CDxa)+dC
    βCN,dCN = βC*βN,                 dC*βN+βC*dN                # (𝒞[a]D_x a)*N
    βsq,dsq = βx^2+βy^2,             interval(2)*(βx*dx+βy*dy)  # (D_x a)² + (D_y a)²      (each square: d = 2 β d)
    βP3,dP3 = βx*βsq,                dx*βsq+βx*dsq              # P3 = (D_x a)*((D_x a)²+(D_y a)²)
    βbr,dbr = abs(γ)*βCN+g*βP3,      abs(γ)*dCN+g*dP3           # bracket = γ (𝒞[a]D_x a)*N + g P3
    βqa,dqa = abs(Q)+interval(2)*g*al1+(interval(1)+interval(2)*g)*r0, (interval(1)+interval(2)*g)*r0   # factor  Q-2ga : d ≤ |Q̃-Q̄| + 2g‖ã-ā‖ ≤ (1+2g) r0
    dT0     = dqa*βbr + βqa*dbr                                 # T₀ = (Q-2ga)*bracket : only the error term d_{T₀} is needed

    #### ε₂ : T(Ũ) = b₀ * 4|w|² * T₀(Ũ) with ‖b₀‖ ≤ (1-2ε₁-ε₁²)⁻¹ and ‖e₀-b₀‖ ≤ (2ε₁+ε₁²)(1-2ε₁-ε₁²)⁻¹  (Neumann series)
    den = interval(1) - interval(2)*ε1 - ε1^2                  # the lemma requires 2ε₁+ε₁² < 1
    inf(den) > 0 || error("hypothesis 2ε₁+ε₁² < 1 is not satisfied : ε₁ = $ε1")
    ε2 = (norm(w2,1)*dT0 + (interval(2)*ε1+ε1^2)*nT) / den

    #### ‖D_x²ã - ā_xx‖_{ℓ1} ≤ (‖D_xã‖+‖D_yã‖)‖T(Ũ)-T̄(Ū)‖ + ‖T̄(Ū)‖(‖D_x(ã-ā)‖+‖D_y(ã-ā)‖),  using ‖𝓗_h‖_{ℓ1→ℓ1} ≤ 1
    return (aX+r0)*(interval(1)+cth)*ε2 + nT*(interval(1)+cth)*r0
end

end # SurfaceDerivativeBounds

function surface_geometry_coefficients(candidate)
    return [Sequence(space(u), interval.(Float64,coefficients(u))) for u in candidate.U_cheb]
end

#### Intersect interval evaluation with the coefficient ℓ¹ bound. Both tensor
#### Chebyshev factors have |T_n|≤1 on the parameter square.
function surface_geometry_range(u,sI,tI)
    y = space(u) isa Chebyshev ? u(tI) : u(sI,tI)
    c = coefficients(u)
    b = norm(u,1)-abs(c[1])
    value = intersect_interval(y,c[1]+interval(-1,1)*b)
    isempty_interval(value) && error("Inconsistent enclosures of the surface polynomial.")
    return value
end

function surface_geometry_parameters(candidate,sI,tI)
    μ = interval(Float64,surface_geometry_range(candidate.mu_cheb,sI,tI))
    ν = interval(Float64,surface_geometry_range(candidate.nu_cheb,sI,tI))
    ν = intersect_interval(ν,interval(0,Inf))
    isempty_interval(ν) && error("Expected nonnegative gravity.")
    return μ,ν
end

function surface_geometry_sign(f,xlo,xhi;dx=0.01,positive=true,max_depth=12)
    n = max(1,ceil(Int,(xhi-xlo)/dx))
    xs = range(xlo,xhi,length=n+1)
    stack = [(xs[i],xs[i+1],0) for i = 1:n]
    margin = Inf
    while !isempty(stack)
        xa,xb,depth = pop!(stack)
        y = f(interval(xa,xb))
        lower = positive ? inf(y) : -sup(y)
        if lower>0
            margin = min(margin,lower)
        elseif depth==max_depth
            return lower
        else
            xm = (xa+xb)/2
            push!(stack,(xm,xb,depth+1)) ; push!(stack,(xa,xm,depth+1))
        end
    end
    return margin
end

#### The second-derivative error estimate requires its inverse denominator to be
#### strictly positive. Check this before calling the original routine.
function surface_second_derivative(a, Q, μ, ν, h, r)
    B = SurfaceDerivativeBounds
    ax = Derivative(1)*a ; ay = B.Dy_fct_1D(a,h)
    v3 = -interval(2)*(Q-interval(2)*ν*a)*ax
    v4 = -interval(2)*(Q-interval(2)*ν*a)*ay
    b = real.(complex(interval(0),interval(1))*B.sin2exp(v3) + B.cos2exp(v4))
    w = try
        interval.(mid.(inv(mid.(b))))
    catch err
        err isa SingularException || err isa DomainError || rethrow()
        return nothing
    end
    δ = norm(interval(1)-w*b,1)
    cth = coth(h) ; aX = B.nX(a) ; al1 = B.nl1(a)
    ε1 = δ + interval(2)*norm(w,1)*(max(interval(1),interval(2)*ν)*(interval(1)+cth)*aX
          + (abs(Q)+r+interval(2)*ν*(al1+r))*(interval(1)+cth))*r
    denominator = interval(1)-interval(2)*ε1-ε1^2
    all(isguaranteed,(δ,ε1,denominator)) || return nothing
    inf(denominator) > 0 || return nothing
    err = B.bound_error_axx(a,Q,μ,h,-interval(1),ν,w,δ,r)
    a2 = Derivative(2)*a
    #### The original formula approximates the true second derivative by ā_xx.
    #### Transfer its enclosure to D_x²a, a much shorter Fourier polynomial.
    err += norm(B.axx(a,Q,μ,h,-interval(1),ν,w)-a2,1)
    isguaranteed(err) && all(isguaranteed,coefficients(a2)) || return nothing
    return a2, err
end

function surface_geometry_box(candidate, U_cheb, sI, tI, r;
                              dx = 0.01, ϵx=0.1, monotonicity=false)
    h = interval(Float64,candidate.h)
    r = interval(sup(interval(Float64,r)))
    μ,ν = surface_geometry_parameters(candidate,sI,tI)
    Q = surface_geometry_range(U_cheb[1],sI,tI)
    a = Sequence(CosFourier(candidate.K0,interval(1)),
                    [surface_geometry_range(u,sI,tI) for u in U_cheb[2:end]])
    ax = Derivative(1)*a ; finite_a2 = Derivative(2)*a
    ay = SurfaceDerivativeBounds.Dy_fct_1D(a,h)
    Hha = Sequence(SinFourier(candidate.K0,interval(1)),
                    [coth(interval(k)*h)*a[k] for k = 1:candidate.K0])
    βx = coth(h)*r ; error_x = interval(-1,1)*βx ; error_a = interval(-1,1)*r
    nx = ceil(Int, π/dx) ; xnodes = range(inf(-interval(π)),0.0,length=nx+1)
    ξx_values = Vector{Interval{Float64}}(undef,nx)
    ξ_values = similar(ξx_values)
    graph = true ; overhanging = false ; self_intersecting = false ; winding_criterion = true
    ξx_witness = NaN ; ξ_witness = NaN ; ξx_witness_upper = Inf ; ξ_witness_upper = Inf
    η_lower = Inf ; bernoulli_lower = Inf ; jacobian_lower = Inf
    for i = 1:nx
        xI = interval(xnodes[i],xnodes[i+1])
        x = interval((xnodes[i]+xnodes[i+1])/2)
        ξx = ay(xI)+error_x
        ax_eval = ax(x)+finite_a2(xI)*(xI-x)+error_a
        #### Integrating ξx from the cell centre removes the dependency between
        #### x and H_h a(x), especially close to a horizontal turning point.
        ξ = x+Hha(x)+error_x+(xI-x)*ξx
        ξx_values[i] = ξx ; ξ_values[i] = ξ
        graph = graph && inf(ξx)>0
        η_lower = min(η_lower,inf(a(xI)+error_a))
        bernoulli_lower = min(bernoulli_lower,inf(Q-interval(2)*ν*a(xI)
                                  -(interval(1)+interval(2)*ν)*r))
        jacobian_lower = min(jacobian_lower,inf(ax_eval^2+ξx^2))
        #### η_y+iη_x avoids the negative real axis on y=0. Together with η>0,
        #### this gives non-vanishing in the closed strip by the winding criterion
        #### in the paper, before the axx identity is used.
        winding_criterion = winding_criterion &&
                        (inf(ξx)>0 || inf(ax_eval)>0 || sup(ax_eval)<0)
        #### A fixed interior x, uniform in the parameter box, is a valid witness.
        bx = sup(ay(x)+error_x) ; bξ = sup(x+Hha(x)+error_x)
        if bx<ξx_witness_upper
            ξx_witness_upper = bx ; ξx_witness = mid(x)
        end
        if bξ<ξ_witness_upper
            ξ_witness_upper = bξ ; ξ_witness = mid(x)
        end
        overhanging = overhanging || bx<0
        self_intersecting = self_intersecting || bξ<inf(-interval(π))
    end
    #### Refine spatial cells only where a near-touching profile makes the
    #### coarse ξ enclosure inconclusive. Parameter subdivision cannot fix
    #### this loss of spatial resolution.
    function ξ_range(xI)
        x = interval(mid(xI))
        return x+Hha(x)+error_x+(xI-x)*(ay(xI)+error_x)
    end

    #### At x=−π and x=0 the exact horizontal coordinates are −π and 0.
    #### Positive ξx on endpoint strips resolves the equality at the endpoints.
    trough_safe = true ; incr = true
    for i = 1:nx
        if incr
            dx_positive = inf(ξx_values[i])>0
            if !dx_positive && monotonicity
                dx_positive = surface_geometry_sign(xI -> ay(xI)+error_x,
                                                    xnodes[i],xnodes[i+1];dx)>0
            end
            incr = dx_positive
        end
        safe = incr || inf(ξ_values[i])>sup(-interval(π))
        if !safe && monotonicity
            safe = surface_geometry_sign(xI -> ξ_range(xI)+interval(π),
                                         xnodes[i],xnodes[i+1];dx)>0
        end
        trough_safe = trough_safe && safe
    end
    crest_safe = true ; incr = true
    for i = nx:-1:1
        if incr
            dx_positive = inf(ξx_values[i])>0
            if !dx_positive && monotonicity
                dx_positive = surface_geometry_sign(xI -> ay(xI)+error_x,
                                                    xnodes[i],xnodes[i+1];dx)>0
            end
            incr = dx_positive
        end
        safe = incr || sup(ξ_values[i])<0
        if !safe && monotonicity
            safe = surface_geometry_sign(xI -> -ξ_range(xI),
                                         xnodes[i],xnodes[i+1];dx)>0
        end
        crest_safe = crest_safe && safe
    end

    ηx_lower = -Inf ; trough_curvature_lower = -Inf ; crest_curvature_upper = Inf
    monotone = false
    if monotonicity
        0 < ϵx < π/2 || throw(ArgumentError("ϵx must lie in (0,π/2)"))
        ηx_lower = surface_geometry_sign(inf(-interval(π))+ϵx,-ϵx;dx) do xI
            x = interval(mid(xI))
            ax(x)+finite_a2(xI)*(xI-x)+error_a
        end
        if ηx_lower>0 && η_lower>0 && bernoulli_lower>0 && winding_criterion
            second = surface_second_derivative(a,Q,μ,ν,h,r)
            if second !== nothing
                a2, err = second
                e2 = interval(-1,1)*err
                trough_curvature_lower = surface_geometry_sign(xI -> a2(xI)+e2,
                                          inf(-interval(π)),sup(-interval(π))+ϵx;dx)
                crest_curvature_upper = -surface_geometry_sign(xI -> a2(xI)+e2,
                                          -ϵx,0.0 ; dx,positive = false)
                monotone = trough_curvature_lower>0 && crest_curvature_upper<0
            end
        end
    end
    positive = η_lower>0 ; nonstagnating = bernoulli_lower>0
    boundary_regular = jacobian_lower>0
    strip_regular = positive && winding_criterion
    injective = monotone && trough_safe && crest_safe
    physical_overhang = injective && positive && nonstagnating && strip_regular && overhanging
    return (; graph, overhanging, self_intersecting, trough_safe, crest_safe,
            positive, nonstagnating, boundary_regular, strip_regular, monotone, injective, physical_overhang,
            η_lower, bernoulli_lower, jacobian_lower, ηx_lower,
            trough_curvature_lower, crest_curvature_upper,
            ξx_witness,ξx_witness_upper,ξ_witness,ξ_witness_upper)
end


function full_geometry_polynomial(p)
    N = order(space(p))
    dp = N==0 ? zero(p) : Derivative(1)*p
    #### RadiiPolynomial 0.9.11 implements first Chebyshev derivatives only.
    ddp = N<=1 ? zero(p) : Derivative(1)*dp
    tail = interval(0)
    for j = 1:N
        tail += interval(2)*abs(p[j])
    end
    return (;p,dp,ddp,tail=interval(sup(tail)))
end

#### Both the coefficient bound and the centred Taylor enclosure contain
#### p(tI). The latter retains the quadratic variation near a contact point.
function full_geometry_range(poly,tI)
    p = poly.p ; c = interval(mid(tI)) ; Δ = tI-c
    coefficient_bound = p[0]+interval(-1,1)*poly.tail
    direct = intersect_interval(p(tI),coefficient_bound)
    taylor = p(c)+poly.dp(c)*Δ+poly.ddp(tI)*Δ^2/interval(2)
    value = intersect_interval(direct,taylor)
    isempty_interval(value) && error("The two Chebyshev enclosures are disjoint.")
    return value
end

#### Collapse the first continuation coordinate before summing the Fourier modes. For s=±1 this is a point
#### evaluation; for s∈[-1,1] the coefficient intervals enclose all masses.
function full_geometry_collapse(candidate,sI)
    Ns,Nt = candidate.N
    T = Vector{Interval{Float64}}(undef,Ns+1)
    T[1] = interval(1)
    if Ns>=1
        T[2] = sI
        for i = 2:Ns
            T[i+1] = intersect_interval(interval(2)*sI*T[i]-T[i-1],interval(-1,1))
            isempty_interval(T[i+1]) && error("Invalid Chebyshev argument.")
        end
    end
    collapsed = Matrix{Interval{Float64}}(undef,Nt+1,candidate.K0+2)
    for k = 1:candidate.K0+2
        C = reshape(interval.(Float64,coefficients(candidate.U_cheb[k])),Ns+1,Nt+1)
        for j = 1:Nt+1
            value = C[1,j]
            for i = 1:Ns
                value += interval(2)*C[i+1,j]*T[i+1]
            end
            collapsed[j,k] = value
        end
    end
    return collapsed
end

function full_geometry_field(A,h,xI,kind)
    K = size(A,2)-1 ; Nt = size(A,1)-1
    n = interval.(1:K)
    φ = fill(interval(0),K+1)
    if kind==:eta
        φ[1] = interval(1) ; φ[2:end] .= interval(2)*cos.(n*xI)
    elseif kind==:ax
        φ[2:end] .= -interval(2)*n.*sin.(n*xI)
    elseif kind==:a2
        φ[2:end] .= -interval(2)*n.^2 .*cos.(n*xI)
    elseif kind==:ay
        φ[1] = inv(h) ; φ[2:end] .= interval(2)*n.*coth.(n*h).*cos.(n*xI)
    elseif kind==:ayx
        φ[2:end] .= -interval(2)*n.^2 .*coth.(n*h).*sin.(n*xI)
    elseif kind==:Ha
        φ[2:end] .= interval(2)*coth.(n*h).*sin.(n*xI)
    else
        throw(ArgumentError("unknown geometric field $kind"))
    end
    return Sequence(Chebyshev(Nt),A*φ)
end

function full_geometry_cache(candidate,sI;dx=0.01)
    collapsed = full_geometry_collapse(candidate,sI)
    h = interval(Float64,candidate.h)
    A = collapsed[:,2:end]
    Q = full_geometry_polynomial(Sequence(Chebyshev(candidate.N[2]),collapsed[:,1]))
    nx = ceil(Int,π/dx)
    xnodes = range(inf(-interval(π)),0.0,length=nx+1)
    cells = NamedTuple[]
    for i = 1:nx
        xI = interval(xnodes[i],xnodes[i+1]) ; x = interval(mid(xI))
        field(kind,z) = full_geometry_polynomial(full_geometry_field(A,h,z,kind))
        ξmid = full_geometry_polynomial(x+full_geometry_field(A,h,x,:Ha))
        push!(cells,(;xa=xnodes[i],xb=xnodes[i+1],x,
                     η = field(:eta,xI),ax=field(:ax,x),a2=field(:a2,xI),
                     ay = field(:ay,xI),ayx=field(:ayx,xI),ay_mid=field(:ay,x),ξmid))
    end
    return (;s=sI,A,Q,h,cells,dx)
end

function full_geometry_xi(cache,tI,r,xI)
    x = interval(mid(xI)) ; β = interval(-1,1)*coth(cache.h)*r
    p0 = full_geometry_polynomial(x+full_geometry_field(cache.A,cache.h,x,:Ha))
    p1 = full_geometry_polynomial(full_geometry_field(cache.A,cache.h,x,:ay))
    p2 = full_geometry_polynomial(full_geometry_field(cache.A,cache.h,xI,:ayx))
    ay = full_geometry_range(p1,tI)+(xI-x)*full_geometry_range(p2,tI)+β
    return full_geometry_range(p0,tI)+β+(xI-x)*ay
end

#### Numerical Newton iterations only SELECT a fixed witness x. The returned
#### point is subsequently checked by an interval polynomial evaluation over
#### the entire parameter box. No convergence assumption enters the proof.
function full_geometry_contact_witness(cache,tI)
    c = interval(mid(tI))
    a = [mid(Sequence(Chebyshev(size(cache.A,1)-1),cache.A[:,k])(c))
         for k = axes(cache.A,2)]
    n = collect(1:length(a)-1)
    b = n.*coth.(n*mid(cache.h)).*a[2:end]
    ξx(x) = 1.0+2*sum(b.*cos.(n*x))
    ξxx(x) = -2*sum(n.*b.*sin.(n*x))
    guesses = [-0.9]
    x = guesses[argmin(abs.(ξx.(guesses)))]
    for iteration = 1:16
        value = ξx(x) ; slope = ξxx(x)
        isfinite(value) && isfinite(slope) && abs(slope)>1e-12 || break
        step = clamp(value/slope,-0.1,0.1)
        next = x-step
        -π<next<0 || break
        x = next
        abs(step)<1e-13 && break
    end
    isfinite(x) && -π<x<0 || return nothing
    return interval(x)
end

function full_geometry_box(candidate,cache,tI,r;axis_bounds=false)
    r = interval(sup(interval(Float64,r)))
    μ,ν = surface_geometry_parameters(candidate,cache.s,tI)
    Q = full_geometry_range(cache.Q,tI)
    e = interval(-1,1)*r ; β = interval(-1,1)*coth(cache.h)*r
    η_lower = Inf ; bernoulli_lower = Inf ; jacobian_lower = Inf
    strip_regular = true ; overhanging = false ; self_intersecting = false
    ξx_witness = NaN ; ξx_witness_upper = Inf ; ξ_witness = NaN ; ξ_witness_upper = Inf
    ξx_values = Interval{Float64}[] ; ξ_values = Interval{Float64}[]
    for cell = cache.cells
        xI = interval(cell.xa,cell.xb)
        η = full_geometry_range(cell.η,tI)+e
        ay = full_geometry_range(cell.ay_mid,tI)+(xI-cell.x)*full_geometry_range(cell.ayx,tI)+β
        ax = full_geometry_range(cell.ax,tI)+(xI-cell.x)*full_geometry_range(cell.a2,tI)+e
        ξ = full_geometry_range(cell.ξmid,tI)+β+(xI-cell.x)*ay
        η_lower = min(η_lower,inf(η))
        bernoulli_lower = min(bernoulli_lower,
                             inf(Q-interval(2)*ν*full_geometry_range(cell.η,tI)
                                   -(interval(1)+interval(2)*ν)*r))
        jacobian_lower = min(jacobian_lower,inf(ax^2+ay^2))
        strip_regular = strip_regular && (inf(ay)>0 || inf(ax)>0 || sup(ax)<0)
        bx = sup(full_geometry_range(cell.ay_mid,tI)+β)
        bξ = sup(full_geometry_range(cell.ξmid,tI)+β)
        if bx<ξx_witness_upper
            ξx_witness_upper = bx ; ξx_witness = mid(cell.x)
        end
        if bξ<ξ_witness_upper
            ξ_witness_upper = bξ ; ξ_witness = mid(cell.x)
        end
        overhanging = overhanging || bx<0
        self_intersecting = self_intersecting || bξ<inf(-interval(π))
        push!(ξx_values,ay) ; push!(ξ_values,ξ)
    end
    if inf(cache.s)==-1 && sup(cache.s)==-1
        x = full_geometry_contact_witness(cache,tI)
        if x!==nothing
            p = full_geometry_polynomial(x+full_geometry_field(cache.A,cache.h,x,:Ha))
            bξ = sup(full_geometry_range(p,tI)+β)
            if bξ<ξ_witness_upper
                ξ_witness_upper = bξ ; ξ_witness = mid(x)
            end
            self_intersecting = self_intersecting || bξ<inf(-interval(π))
        end
    end
    trough_safe = nothing ; crest_safe = nothing
    if axis_bounds
        for (indices_,trough) = ((eachindex(cache.cells),true),(reverse(eachindex(cache.cells)),false))
            incr = true ; safe_all = true
            for i = indices_
                cell = cache.cells[i]
                if incr
                    positive = inf(ξx_values[i])>0
                    if !positive
                        positive = surface_geometry_sign(cell.xa,cell.xb;dx=cache.dx) do xI
                            p = full_geometry_polynomial(full_geometry_field(cache.A,cache.h,xI,:ay))
                            full_geometry_range(p,tI)+β
                        end > 0
                    end
                    incr = positive
                end
                safe = incr || (trough ? inf(ξ_values[i])>sup(-interval(π)) : sup(ξ_values[i])<0)
                if !safe
                    safe = surface_geometry_sign(cell.xa,cell.xb;dx=cache.dx) do xI
                        ξ = full_geometry_xi(cache,tI,r,xI)
                        trough ? ξ+interval(π) : -ξ
                    end > 0
                end
                safe_all = safe_all && safe
            end
            trough ? (trough_safe=safe_all) : (crest_safe=safe_all)
        end
    end
    positive = η_lower>0 ; nonstagnating = bernoulli_lower>0
    strip_regular = positive && strip_regular
    return (;positive,nonstagnating,strip_regular,overhanging,self_intersecting,
            trough_safe,crest_safe,η_lower,bernoulli_lower,jacobian_lower,
            ξx_witness,ξx_witness_upper,ξ_witness,ξ_witness_upper)
end


function complete_geometry_graph(cache,tI,r)
    err = interval(-1,1)*coth(cache.h)*r
    lower = Inf
    for cell in cache.cells
        xI = interval(cell.xa,cell.xb)
        ay = full_geometry_range(cell.ay_mid,tI)+
             (xI-cell.x)*full_geometry_range(cell.ayx,tI)+err
        lower = min(lower,inf(ay))
    end
    return (;success=lower>0,lower)
end

#### Exact endpoint sweep, including one-dimensional and edge covers.
#### Closed rectangles with disjoint interiors cover their boundary cuts too.
function complete_geometry_partition(boxes,domain)
    isempty(boxes) && return false
    all(length(b)==2 && all(isfinite,(b[1]...,b[2]...)) &&
        all(domain[k][1]<=b[k][1]<=b[k][2]<=domain[k][2] for k=1:2) for b in boxes) || return false
    active = [k for k=1:2 if domain[k][1]<domain[k][2]]
    isempty(active) && return length(boxes)==1 && only(boxes)==domain
    all(all(k in active ? b[k][1]<b[k][2] : b[k]==domain[k] for k=1:2) for b in boxes) || return false
    function interval_cover(intervals,target)
        cursor = target[1]
        for (a,z) in sort(intervals;by=first)
            a==cursor || return false
            cursor = z
        end
        return cursor==target[2]
    end
    if length(active)==1
        k = only(active)
        return interval_cover([b[k] for b in boxes],domain[k])
    end
    # Interval endpoints may represent the same real cut as either -0.0 or +0.0.
    endpoints = vcat([domain[1][1],domain[1][2]],[[b[1]...] for b in boxes]...)
    cuts = sort!(unique(x -> iszero(x) ? zero(x) : x,endpoints))
    for j = 1:length(cuts)-1
        left,right = cuts[j],cuts[j+1]
        rows = [b[2] for b in boxes if b[1][1]<=left && right<=b[1][2]]
        interval_cover(rows,domain[2]) || return false
    end
    return true
end

#### Only a subdivision heuristic; all acceptance tests use intervals.
function geometry_variation(candidate)
    variation = zeros(2)
    for k in eachindex(candidate.U_cheb)
        w = k<=2 ? 1.0 : 2.0*(k-1)
        for (i,j) in indices(space(candidate.U_cheb[k]))
            c = Float64(sup(abs(candidate.U_cheb[k][(i,j)])))
            variation[1]+=w*c*(i==0 ? 0 : 2i^2)*(j==0 ? 1 : 2)
            variation[2]+=w*c*(i==0 ? 1 : 2)*(j==0 ? 0 : 2j^2)
        end
    end
    return variation .+ eps(Float64)
end

function complete_geometry_cover(candidate,r;kind=:safety,
        domain = ((-1.0,1.0),(-1.0,1.0)),initial_subdivisions=(8,1),
        dx = .01,max_depth=24,max_attempts=20000,verbose=true)
    kind in (:safety,:physical,:overhanging,:physical_overhang,:crossing,:graph,:crest_safe) || error("Unknown geometry criterion.")
    length(domain)==2 && all(length(d)==2 && all(isfinite,d) && -1<=d[1]<=d[2]<=1 for d in domain) ||
        error("Geometry domains must be closed subrectangles of [-1,1]².")
    isfinite(dx) && dx>0 || error("The spatial mesh width must be finite and positive.")
    length(initial_subdivisions)==2 && all(n -> n isa Integer && n>0 && ispow2(n),initial_subdivisions) ||
        error("Use two positive dyadic initial subdivisions.")
    max_depth>=0 && max_attempts>0 || error("Invalid geometry subdivision budget.")
    initial_subdivisions = ntuple(i -> domain[i][1]==domain[i][2] ? 1 : initial_subdivisions[i],2)
    isguaranteed(r) && isfinite(inf(r)) && isfinite(sup(r)) && inf(r)>0 || error("A positive guaranteed error radius is required.")
    edges = ntuple(axis -> collect(range(domain[axis]...;length=initial_subdivisions[axis]+1)),2)
    d0 = sum(trailing_zeros(Int(n)) for n in initial_subdivisions)
    pending = [(((edges[1][i],edges[1][i+1]),(edges[2][j],edges[2][j+1])),d0)
        for j = initial_subdivisions[2]:-1:1 for i=initial_subdivisions[1]:-1:1]
    boxes = NamedTuple[] ; unresolved = NamedTuple[] ; attempts = 0
    cache = nothing ; cached_s = nothing ; variation = geometry_variation(candidate)
    while !isempty(pending) && attempts<max_attempts
        box,depth = pop!(pending)
        if cached_s!=box[1]
            cache = full_geometry_cache(candidate,interval(box[1]...);dx)
            cached_s = box[1]
        end
        axis_bounds_checked = kind in (:physical,:physical_overhang,:crest_safe)
        b = full_geometry_box(candidate,cache,interval(box[2]...),r;axis_bounds=axis_bounds_checked)
        safe = b.positive && b.nonstagnating && b.strip_regular
        physical = axis_bounds_checked && safe && b.trough_safe && b.crest_safe
        graph = kind==:graph ? complete_geometry_graph(cache,interval(box[2]...),r) : nothing
        success = kind==:safety ? safe : kind==:physical ? physical :
            kind==:overhanging ? safe && b.overhanging :
            kind==:physical_overhang ? physical && b.overhanging :
            kind==:crossing ? safe && b.self_intersecting :
            kind==:crest_safe ? safe && b.crest_safe : safe && graph.success
        record = (;box,depth,bounds=b,graph,axis_bounds_checked)
        attempts += 1
        if success
            push!(boxes,record)
            verbose && println("  geometry $kind accepted $(length(boxes)): $box")
        elseif depth>=max_depth
            push!(unresolved,record)
        else
            widths = ntuple(i -> box[i][2]-box[i][1],2)
            axis = widths[1]*variation[1]>widths[2]*variation[2] ? 1 : 2
            a,z = box[axis] ; c = (a+z)/2
            if !(a<c<z)
                push!(unresolved,record)
                continue
            end
            left = axis==1 ? ((a,c),box[2]) : (box[1],(a,c))
            right = axis==1 ? ((c,z),box[2]) : (box[1],(c,z))
            push!(pending,(right,depth+1)) ; push!(pending,(left,depth+1))
        end
    end
    covered = isempty(pending)&&isempty(unresolved)&&complete_geometry_partition([b.box for b in boxes],domain)
    result = (;success=covered,covered,kind,domain,radius=r,boxes,unresolved,pending,attempts)
    return result
end

#### Fixed-vorticity branch geometry and the mass-derivative enclosure.
#### The physical mass is five times the normalized mass in these curves.
function branch_s(i,m::Rational)
    #### Physical m(s)=-(2i+1)/20-s/20; s increases toward negative mass.
    return -20m-(2i+1)
end


function branch_geometry_cover_verified(result)
    isempty(result.pending)&&isempty(result.unresolved)&&!isempty(result.boxes) || return false
    rows = sort(result.boxes;by=b->b.box[1][1]);cursor=result.domain[1][1]
    for cell in rows
        cell.box[2]==result.domain[2] && cell.box[1][1]==cursor || return false
        cursor = cell.box[1][2]
        b = cell.bounds
        safe = b.positive&&b.nonstagnating&&b.strip_regular&&b.η_lower>0&&b.bernoulli_lower>0&&b.jacobian_lower>0
        safe || return false
        result.kind==:graph && !(cell.graph.success&&cell.graph.lower>0) && return false
        result.kind==:overhanging && !(b.overhanging&&b.ξx_witness_upper<0&&sup(-interval(π))<b.ξx_witness<0) && return false
        result.kind==:physical && !(b.crest_safe&&b.trough_safe&&cell.axis_bounds_checked) && return false
        result.kind==:crest_safe && !(b.crest_safe&&cell.axis_bounds_checked) && return false
        result.kind==:crossing && !(b.self_intersecting&&b.ξ_witness_upper<inf(-interval(π))&&sup(-interval(π))<b.ξ_witness<0) && return false
    end
    return cursor==result.domain[1][2]
end


function branch_geometry_tasks(i)
    out = NamedTuple[(;kind=:crest_safe,s=(-1.0,1.0),name="safety_crest")]
    if i<=5
        push!(out,(;kind=:graph,s=(-1.0,1.0),name="graph"))
    elseif i==6
        push!(out,(;kind=:graph,s=(-1.0,sup(interval(Float64,branch_s(i,-6707//10000)))),name="graph"))
    end
    if i==6
        push!(out,(;kind=:overhanging,s=(inf(interval(Float64,branch_s(i,-698//1000))),1.0),name="overhang"))
    elseif i>=7
        push!(out,(;kind=:overhanging,s=(-1.0,1.0),name="overhang"))
    end
    if i<=7
        push!(out,(;kind=:physical,s=(-1.0,1.0),name="physical"))
    elseif i==8
        push!(out,(;kind=:physical,s=(-1.0,sup(interval(Float64,branch_s(i,-8781//10000)))),name="physical"))
    end
    if i==8
        push!(out,(;kind=:crossing,s=(inf(interval(Float64,branch_s(i,-8884//10000))),1.0),name="crossing"))
    elseif i==9
        push!(out,(;kind=:crossing,s=(-1.0,1.0),name="crossing"))
    end
    return out
end


function branch_derivative_residual(residual,μs)
    diff(p)=(Derivative(1,0)*p)/μs
    return merge(residual,(;mean=diff(residual.mean),f=diff.(residual.f),
        derivative_kind = :mass_chain_rule))
end


function branch_derivative_box(candidate,residual,sI,r)
    μs = interval(-1//100)
    derivative_residual = branch_derivative_residual(residual,μs)
    b = full_proof_patch(candidate,sI,interval(-1,1);residual=derivative_residual)
    all(name -> hasproperty(b,name),(:Y,:Z1,:Z2,:normA,:Z10,:Z11,:Z12)) ||
        return (;success=false,reason="Derivative inverse construction failed",s=sI)
    b.guaranteed && b.winding.success && b.winding.winding==0 || error("Non-guaranteed derivative bounds.")
    sup(r)<=inf(b.r0) || error("The derivative remainder ball does not contain the state enclosure.")
    qcol = full_surface_q_column_bound(candidate,sI,interval(-1,1))
    Z1 = max(b.Z10+max(b.Z11,qcol.bound),(interval(1)+b.Z12)*b.Z∞)
    contraction = Z1+b.Z2*r
    sup(contraction)<1 || return (;success=false,reason="Derivative contraction failed",s=sI,Z1)
    dU = [(Derivative(1,0)*p)/μs for p in candidate.U_cheb]
    values = surface_enclosure(dU,sI,interval(-1,1))
    W = Sequence(ParameterSpace()×CosFourier(candidate.K0,interval(1)),values)
    Wnorm = abs(component(W,1)[1])+norm(surface_D0_fct(component(W,2)),1)
    U = Sequence(space(W),surface_enclosure(candidate.U_cheb,sI,interval(-1,1)))
    a = component(U,2) ; h = interval(Float64,candidate.h)
    ar = norm(surface_D0_fct(a),1)+r
    c = coth(h)
    numerator = b.Y+b.Z2*r*Wnorm+b.normA*(interval(6)*c*ar/h)*r
    err = numerator/(interval(1)-contraction)
    all(isguaranteed,(Wnorm,ar,err,contraction)) || error("Derivative error lost guarantee.")
    derivative_candidate = merge(candidate,(;U_cheb=dU,N=order(space(first(dU)))))
    return (;success=true,s=sI,error=err,contraction,Yμ=b.Y,Z1,Z2=b.Z2,normA=b.normA,
        Wnorm,ar,q_column = qcol.bound,derivative_candidate)
end


function branch_spatial_tests(candidate,derivative_candidate,sI,r,err,window,kind;dx=.003)
    cache = full_geometry_cache(candidate,sI;dx)
    derivative = full_geometry_collapse(derivative_candidate,sI)[:,2:end]
    h = cache.h ; tI = interval(-1,1)
    β = coth(h)*r
    kind in (:graph,:touching) || error("Choose :graph or :touching.")
    βd = coth(h)*err/interval(5)
    inside_lower = Inf ; outside_lower = Inf ; axis_lower = Inf
    left,right = window
    nodes = sort!(unique!(vcat([c.xa for c in cache.cells],[last(cache.cells).xb,left,right])))
    increasing = true
    for j = 1:length(nodes)-1
        xa,xb = nodes[j],nodes[j+1] ; xI = interval(xa,xb)
        ay = full_geometry_range(full_geometry_polynomial(full_geometry_field(cache.A,h,xI,:ay)),tI)+interval(-1,1)*β
        if kind==:touching && increasing
            increasing = inf(ay)>0
            increasing && (axis_lower=min(axis_lower,inf(ay)))
        end
        inside = xa>=left && xb<=right
        if inside
            field = kind==:graph ? :ay : :Ha
            value = full_geometry_range(full_geometry_polynomial(full_geometry_field(derivative,h,xI,field)),tI)/interval(5)
            inside_lower = min(inside_lower,inf(interval(inf(value))-interval(sup(βd))))
        elseif kind==:graph
            outside_lower = min(outside_lower,inf(ay))
        elseif !increasing
            value = full_geometry_xi(cache,tI,r,xI)+interval(π)
            outside_lower = min(outside_lower,inf(value))
        end
    end
    axis_valid = kind!=:touching || (isfinite(axis_lower)&&axis_lower>0)
    return (;success=inside_lower>0&&outside_lower>0&&axis_valid,inside_lower,outside_lower,
        axis_lower,window,dx,pointwise_derivative_error = sup(βd),spatial_nodes=nodes)
end

