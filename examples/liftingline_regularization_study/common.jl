#=
Target-dependent ("effective") spanwise regularization, by analogy with the
effective lifting line of Reid / Goates & Hunsaker: each target i sees nearby
sources filtered and far-away sources unfiltered,

    V_i = sum_j g_ij [ (1 - w_ij) Gamma_j + w_ij (F Gamma)_j ]
    w_ij = exp(-(y_i - y_j)^2 / L^2)                  (blending, like Reid's Delta s_b)
    F    = Gaussian filter of width eps                (row-normalized, or odd-reflected at tips)

which is absorbed into the precomputed matrix:  G~ = G.*(1 - W) + (G.*W) * F.

Schemes registered in SCHEME[ll] = (; kind, eps, L, mode):
    kind = :uniform   -> G~ = G * F  (the current FLOWPanel/paper regularization)
    kind = :blend     -> target-dependent blend above
The lifting line is built with filterwidth = 0 so FLOWPanel's native filter stays off.
=#
import FLOWPanel as pnl
const ForwardDiff = pnl.FD
import LinearAlgebra
import LinearAlgebra: eigvals

const SCHEME = IdDict{Any, Any}()

function element_geometry(ll)
    n = ll.nelements
    y = [ll.midpoints[2, e] for e in 1:n]
    dy = [abs(ll.horseshoes[2, 3, e] - ll.horseshoes[2, 2, e]) for e in 1:n]
    ytip = maximum(abs(ll.horseshoes[2, k, e]) for k in 2:3, e in 1:n)
    return y, dy, ytip
end

function filter_matrix(ll, eps; mode=:normalize, tipwiden=false, M=0, tipzone=1.0, blend=(1.0, 1.0))
    y, dy, ytip = element_geometry(ll)
    n = length(y)
    if mode in (:glauert, :glauert_avg, :glauert_tip, :glauert_tipzone, :glauert_blend)
        # Weighted least-squares projection onto the first M Glauert modes sin(k*theta),
        # eta = y/ytip = cos(theta): exact for smooth loadings (incl. sqrt tip behavior),
        # removes every finer mode uniformly along the span, tips included.
        #   :glauert      basis evaluated at element midpoints
        #   :glauert_avg  basis averaged over each element (consistent with a
        #                 horseshoe's circulation representing its element)
        #   :glauert_tip  midpoint basis + one indicator per tip element
        theta = acos.(clamp.(y ./ ytip, -1, 1))
        if mode == :glauert_avg
            B = zeros(n, M)
            for j in 1:n
                ya = ll.horseshoes[2, 2, j]; yb = ll.horseshoes[2, 3, j]
                ta = acos(clamp(ya/ytip, -1, 1)); tb = acos(clamp(yb/ytip, -1, 1))
                # (1/dy) * integral of sin(k theta) dy, with y = ytip*cos(theta)
                nq = 64; xs = range(0, 1, length=nq+1); xm = (xs[1:end-1] .+ xs[2:end]) ./ 2
                for k in 1:M
                    acc = 0.0
                    for xq in xm
                        t = ta + (tb - ta)*xq
                        acc += sin(k*t) * ytip*sin(t) * abs(tb - ta) / nq
                    end
                    B[j, k] = acc / abs(yb - ya)
                end
            end
        else
            B = [sin(k*theta[j]) for j in 1:n, k in 1:M]
        end
        if mode == :glauert_tip
            itips = (argmax(y), argmin(y))
            B = hcat(B, [j == itips[1] ? 1.0 : 0.0 for j in 1:n], [j == itips[2] ? 1.0 : 0.0 for j in 1:n])
        elseif mode == :glauert_tipzone
            # one indicator per element in the tip zones |2y/b| > tipzone: their
            # circulation always passes through the exact (singular) kernel
            izone = [j for j in 1:n if abs(y[j])/ytip > tipzone]
            B = hcat(B, [j == i ? 1.0 : 0.0 for j in 1:n, i in izone])
        end
        W = dy
        P = B * ((B' * (W .* B)) \ (B' .* W'))
        if mode == :glauert_blend
            # Smooth tip blend: smooth part = P*Gamma + w .* (Gamma - P*Gamma), with
            # w rising from 0 (|2y/b| <= eta0) to 1 (|2y/b| >= eta1) as a C2 smootherstep
            sstep(s) = s <= 0 ? 0.0 : s >= 1 ? 1.0 : s^3*(10 - 15*s + 6*s^2)
            wts = [sstep((abs(y[j])/ytip - blend[1]) / (blend[2] - blend[1])) for j in 1:n]
            return P .+ wts .* (LinearAlgebra.I(n) .- P)
        end
        return P
    end
    F = zeros(n, n)
    for i in 1:n, j in 1:n
        F[i, j] = exp(-(y[i] - y[j])^2 / eps^2) * dy[j]
        if mode == :odd
            F[i, j] -= exp(-(y[i] - (2*ytip - y[j]))^2 / eps^2) * dy[j]
            F[i, j] -= exp(-(y[i] - (-2*ytip - y[j]))^2 / eps^2) * dy[j]
        end
    end
    if mode in (:ll, :lq, :ll_xi, :lq_xi, :ll_s, :lq_s)
        # Local-polynomial (Gaussian-weighted least-squares) smoother of degree p:
        # preserves polynomials of degree <= p exactly, including at the tips.
        # The *_xi variants fit the polynomial in the Glauert coordinate
        # xi = sqrt(1 - eta^2), eta = y/ytip, in which the sqrt(d) tip behavior
        # of the circulation is smooth (an elliptic loading is linear in xi).
        p = mode in (:ll, :ll_xi, :ll_s) ? 1 : 2
        x = mode in (:ll_xi, :lq_xi) ? sqrt.(max.(1 .- (y ./ ytip).^2, 0)) :
            mode in (:ll_s, :lq_s)   ? sign.(y) .* (sqrt(ytip) .- sqrt.(max.(ytip .- abs.(y), 0))) : y
        for i in 1:n
            # Optionally widen the window near the tips (where the fit is one-sided)
            epsi = tipwiden ? eps * (1 + exp(-(ytip - abs(y[i])) / eps)) : eps
            wts = [exp(-(y[i] - y[j])^2 / epsi^2) * dy[j] for j in 1:n]
            X = [(x[j] - x[i])^q for j in 1:n, q in 0:p]
            A = X' * (wts .* X)
            F[i, :] .= (A \ (X' .* wts'))[1, :]
        end
        return F
    end
    mode == :normalize ? (F ./= sum(F, dims=2)) : (F ./= sqrt(pi) * eps)
    return F
end

function blend_matrix(ll, L)
    y, _, _ = element_geometry(ll)
    return [exp(-(y[i] - y[j])^2 / L^2) for i in eachindex(y), j in eachindex(y)]
end

"Apply the registered scheme to the (unfiltered) Geff in place"
function apply_scheme!(ll)
    sch = get(SCHEME, ll, nothing)
    isnothing(sch) && return
    F = filter_matrix(ll, sch.eps; mode = get(sch, :mode, :normalize), tipwiden = get(sch, :tipwiden, false))
    for k in 1:3
        G = ll.Geff[:, :, k]
        if sch.kind == :uniform
            ll.Geff[:, :, k] .= G * F
        elseif sch.kind == :blend
            W = blend_matrix(ll, sch.L)
            ll.Geff[:, :, k] .= G .* (1 .- W) .+ (G .* W) * F
        end
    end
end


# ------------------------------------------------------------------------------
# Core-regularized Biot-Savart kernels (Branlard 2017, Eqs. 31.32, 31.42, 41.98)
#   u_reg = K(r) * u_singular,   K(r) = 1 - exp(-r^2/eps^2)   (Gaussian/Lamb-Oseen core)
#   r = perpendicular distance to the filament, or distance to the closest end
#       point when the target projects outside the filament (Hoydonck "capsule")
# ------------------------------------------------------------------------------
@inline corefactor(r2, eps) = eps > 0 ? 1 - exp(-r2/eps^2) : one(r2)

"Velocity induced by a straight segment xa->xb of strength G at x (Eq. 31.32), with core"
function seg_velocity(xa, xb, x, G, eps)
    r1 = x .- xa; r2 = x .- xb; r0 = xb .- xa
    c = (r1[2]*r2[3] - r1[3]*r2[2], r1[3]*r2[1] - r1[1]*r2[3], r1[1]*r2[2] - r1[2]*r2[1])
    c2 = c[1]^2 + c[2]^2 + c[3]^2
    n1 = sqrt(sum(abs2, r1)); n2 = sqrt(sum(abs2, r2)); L2 = sum(abs2, r0)
    den = n1*n2*(n1*n2 + sum(r1 .* r2))
    (c2 < 1e-24 || den < 1e-24) && return (0.0, 0.0, 0.0)
    s = sum(r1 .* r0) / L2
    dist2 = s < 0 ? n1^2 : s > 1 ? n2^2 : c2 / L2
    f = G/(4*pi) * (n1 + n2) / den * corefactor(dist2, eps)
    return (f*c[1], f*c[2], f*c[3])
end

"Velocity induced by a semi-infinite line from xa along unit e of strength G at x (Eq. 31.42), with core"
function semiinf_velocity(xa, e, x, G, eps)
    r1 = x .- xa
    c = (e[2]*r1[3] - e[3]*r1[2], e[3]*r1[1] - e[1]*r1[3], e[1]*r1[2] - e[2]*r1[1])
    n1 = sqrt(sum(abs2, r1)); s = sum(e .* r1)
    den = n1*(n1 - s)
    (sum(abs2, c) < 1e-24 || den < 1e-24) && return (0.0, 0.0, 0.0)
    dist2 = s < 0 ? n1^2 : sum(abs2, c)
    f = G/(4*pi) / den * corefactor(dist2, eps)
    return (f*c[1], f*c[2], f*c[3])
end

"""
Rebuild ll.Geffnowake (surface: closed ring 1-2-3-4-1) and/or ll.Geff (surface +
wake: leg into node 1, TE segment 1->4, leg out of node 4) with core-regularized
kernels, mirroring FLOWPanel's calc_Geff! (no ground plane).
"""
function calc_Geff_core!(ll, eps; add_surface=true, add_wake=true)
    @assert !isfinite(sum(abs, ll.ground_position)) "ground effect not supported in this prototype"
    n = ll.nelements
    basis = (ll.swepttangents, ll.lines, ll.sweptnormals)
    node(H, k) = (H[1, k], H[2, k], H[3, k])
    if add_surface
        ll.Geffnowake .= 0
        Threads.@threads for mi in 1:n
            x = (ll.midpoints[1, mi], ll.midpoints[2, mi], ll.midpoints[3, mi])
            for ei in 1:n
                H = view(ll.effective_horseshoes, :, :, ei, mi)
                u = (0.0, 0.0, 0.0)
                for (a, b) in ((1, 2), (2, 3), (3, 4), (4, 1))
                    u = u .+ seg_velocity(node(H, a), node(H, b), x, 1.0, eps)
                end
                for k in 1:3
                    ll.Geffnowake[mi, ei, k] = u[1]*basis[k][1, mi] + u[2]*basis[k][2, mi] + u[3]*basis[k][3, mi]
                end
            end
        end
    end
    ll.Geff .= ll.Geffnowake
    if add_wake
        Threads.@threads for mi in 1:n
            x = (ll.midpoints[1, mi], ll.midpoints[2, mi], ll.midpoints[3, mi])
            for ei in 1:n
                H = view(ll.effective_horseshoes, :, :, ei, mi)
                da = (ll.Dinfs[1, 1, ei], ll.Dinfs[2, 1, ei], ll.Dinfs[3, 1, ei])
                db = (ll.Dinfs[1, 2, ei], ll.Dinfs[2, 2, ei], ll.Dinfs[3, 2, ei])
                u = semiinf_velocity(node(H, 1), da, x, -1.0, eps)
                u = u .+ seg_velocity(node(H, 1), node(H, 4), x, 1.0, eps)
                u = u .+ semiinf_velocity(node(H, 4), db, x, 1.0, eps)
                for k in 1:3
                    ll.Geff[mi, ei, k] += u[1]*basis[k][1, mi] + u[2]*basis[k][2, mi] + u[3]*basis[k][3, mi]
                end
            end
        end
    end
    return nothing
end

# Override: same as FLOWPanel's calc_Geff!(self), with the scheme applied at the end
@eval pnl function calc_Geff!(self::LiftingLine; add_surface=true, add_wake=true, optargs...)
    sch = get(Main.SCHEME, self, nothing)
    if !isnothing(sch) && sch.kind == :state
        Main.state_geff!(self, sch)
        return nothing
    end
    if !isnothing(sch) && sch.kind == :core
        Main.calc_Geff_core!(self, sch.eps; add_surface, add_wake)
        return nothing
    elseif !isnothing(sch) && sch.kind == :corr
        # Subfilter correction: G = G_eps + (G_0 - G_eps) * F
        Main.calc_Geff_core!(self, 0.0; add_surface=true, add_wake=true)
        G0 = copy(self.Geff)
        Main.calc_Geff_core!(self, sch.eps; add_surface=true, add_wake=true)
        F = Main.filter_matrix(self, sch.feps; mode=sch.mode, M=sch.M, tipzone=sch.tipzone, blend=sch.blend)
        for k in 1:3
            Ge = self.Geff[:, :, k]
            self.Geff[:, :, k] .= Ge .+ (G0[:, :, k] .- Ge) * F
        end
        return nothing
    end
    if add_surface
        self.Geffnowake .= 0
        calc_Geff!(self.Geffnowake, self.effective_horseshoes, self.Dinfs, self.midpoints,
                    self.swepttangents, self.lines, self.sweptnormals, self.nelements;
                    offset=self.kerneloffset, cutoff=self.kernelcutoff,
                    ground_position=self.ground_position, ground_normal=self.ground_normal,
                    add_surface=true, add_wake=false, optargs...)
    end
    self.Geff .= self.Geffnowake
    if add_wake
        calc_Geff!(self.Geff, self.effective_horseshoes, self.Dinfs, self.midpoints,
                    self.swepttangents, self.lines, self.sweptnormals, self.nelements;
                    offset=self.kerneloffset, cutoff=self.kernelcutoff,
                    ground_position=self.ground_position, ground_normal=self.ground_normal,
                    add_surface=false, add_wake=true, optargs...)
    end
    Main.apply_scheme!(self)
    return nothing
end

const rho = 1.225

"Discretization: FLOWPanel default (tip clustering 1/10) or cosine spacing (uniform in theta)"
function discretization(nel, mesh)
    mesh == :default && return [(1.0, nel, 1/10, false)]
    eta = [sin(pi*k/(2*nel)) for k in 0:nel]          # root (eta=0) to tip (eta=1)
    return [(eta[k+1] - eta[k], 1, 1.0, false) for k in 1:nel]
end

function weber(; nel=40, mesh=:default)
    b = 98*0.0254; cref = 0.2*b
    ll = pnl.LiftingLine{Float64}([(0.0, "rae101-Re1p7e6-smooth180-2.csv", pnl.SimpleAirfoil), (1.0, "rae101-Re1p7e6-smooth180-2.csv", pnl.SimpleAirfoil)];
        b, chord_distribution=[0.0 0.2; 1.0 0.2], twist_distribution=[0.0 0.0; 1.0 0.0], sweep_distribution=[0.0 45.0; 1.0 45.0],
        dihedral_distribution=[0.0 0.0; 1.0 0.0], spanaxis_distribution=[0.0 0.25; 1.0 0.25], discretization=discretization(nel, mesh),
        symmetric=true, deltasb=1.0, deltajoint=1.0, sigmafactor=0.0, sigmaexponent=4.0, filterwidth=0.0,
        element_optargs=(; path=joinpath(pnl.examples_path, "data"), plot_polars=false, extrapolatepolar=false, verbose=false))
    return (; ll, b, cref, Aref=cref*b, X0=[-0.25*cref, 0, 0], magUinf=49.7, align=false, chord=cref)
end

function a50k27(; nel=40, mesh=:default)
    b = 2*1.5490
    ll = pnl.LiftingLine{Float64}([(0.0, "n64_1_A612-Re0p5e6-neuralfoil180-3.csv", pnl.SimpleAirfoil), (1.0, "n64_1_A612-Re0p5e6-neuralfoil180-3.csv", pnl.SimpleAirfoil)];
        b, chord_distribution=[0.0 0.132989; 1.0 0.0664945], twist_distribution=[0.0 0.0; 1.0 0.0], sweep_distribution=[0.0 36.2603; 1.0 36.2603],
        dihedral_distribution=[0.0 0.0; 1.0 0.0], spanaxis_distribution=[0.0 0.25; 1.0 0.25], discretization=discretization(nel, mesh),
        symmetric=true, deltasb=1.0, deltajoint=1.0, sigmafactor=0.0, sigmaexponent=1.0, filterwidth=0.0,
        element_optargs=(; path=joinpath(pnl.examples_path, "data"), plot_polars=false, extrapolatepolar=false, verbose=false))
    return (; ll, b, cref=0.2472, Aref=0.957, X0=[0.492, 0, 0], magUinf=91.3, align=true, chord=0.2472)
end


# ------------------------------------------------------------------------------
# State-dependent blend:  V_ind = Ge*G + D*(P*G + W(alpha)*(G - P*G)),  D = G0 - Ge
# w_j = smootherstep((s_j - slo)/(shi - slo)),  s_j = local lift slope dcl/dalpha (1/deg)
# ------------------------------------------------------------------------------
const BASE = IdDict{Any, Any}()

function state_geff!(ll, sch)
    calc_Geff_core!(ll, 0.0; add_surface=true, add_wake=true); G0 = copy(ll.Geff)
    calc_Geff_core!(ll, sch.eps; add_surface=true, add_wake=true); Ge = copy(ll.Geff)
    P = filter_matrix(ll, sch.feps; mode=:glauert, M=sch.M)
    y, _, _ = element_geometry(ll)
    BASE[ll] = (; Ge, D = G0 .- Ge, P, slo=sch.slo, shi=sch.shi, dalpha=sch.dalpha, nb=sch.nb, y)
    ll.Geff .= G0
    return nothing
end

sstep(x) = x <= 0 ? zero(x) : x >= 1 ? one(x) : x^3*(10 - 15*x + 6*x^2)

"Blend weights from the local lift slope (AD-compatible central difference)"
function state_weights(ll, aoas, settings, b)
    v = map(1:ll.nelements) do j
        sw = pnl.calc_sweep(ll, j); st = view(settings, j, :)
        s = (pnl.calc_sweptcl(ll.elements[j], sw, aoas[j] + b.dalpha, st...; claero=true) -
             pnl.calc_sweptcl(ll.elements[j], sw, aoas[j] - b.dalpha, st...; claero=true)) / (2*b.dalpha)
        sstep((s - b.slo) / (b.shi - b.slo))
    end
    b.nb <= 0 && return v
    # Neighbourhood weighting: w_i = prod_k [1 - g_ik (1 - v_k)], g_ik = exp(-(y_i - y_k)^2/nb^2)
    y = b.y
    return map(1:ll.nelements) do i
        acc = one(eltype(v))
        for k in 1:ll.nelements
            g = exp(-(y[i] - y[k])^2 / b.nb^2)
            g > 1e-12 && (acc *= 1 - g*(1 - v[k]))
        end
        acc
    end
end

"Self-induced velocity with the state-dependent operator (mirrors _selfUind_precomputed!)"
function state_selfUind!(ll, aoas, Gammas, out, settings)
    b = BASE[ll]
    w = state_weights(ll, aoas, settings, b)
    PG = b.P * Gammas
    Geff_G = PG .+ w .* (Gammas .- PG)
    for ei in 1:ll.nelements
        U1, U2, U3 = out[1, ei], out[2, ei], out[3, ei]
        out[1, ei] = U1*ll.swepttangents[1, ei] + U2*ll.swepttangents[2, ei] + U3*ll.swepttangents[3, ei]
        out[2, ei] = U1*ll.lines[1, ei] + U2*ll.lines[2, ei] + U3*ll.lines[3, ei]
        out[3, ei] = U1*ll.sweptnormals[1, ei] + U2*ll.sweptnormals[2, ei] + U3*ll.sweptnormals[3, ei]
    end
    for k in 1:3
        view(out, k, :) .+= view(b.Ge, :, :, k) * Gammas .+ view(b.D, :, :, k) * Geff_G
    end
    for ei in 1:ll.nelements
        U1, U2, U3 = out[1, ei], out[2, ei], out[3, ei]
        for i in 1:3
            out[i, ei] = U1*ll.swepttangents[i, ei] + U2*ll.lines[i, ei] + U3*ll.sweptnormals[i, ei]
        end
    end
end

"Write the effective (state-frozen) matrix into ll.Geff for post-processing"
function set_effective_geff!(ll, aoas)
    b = BASE[ll]
    w = state_weights(ll, aoas, ll.elements_settings, b)
    F = b.P .+ w .* (LinearAlgebra.I(ll.nelements) .- b.P)
    for k in 1:3
        ll.Geff[:, :, k] .= b.Ge[:, :, k] .+ b.D[:, :, k] * F
    end
end

# Residual override: identical to FLOWPanel's calc_residuals!, except for the
# self-induced velocity when the state-dependent scheme is active
@eval pnl function calc_residuals!(residuals::AbstractVector, ll::LiftingLine, Uinfs::AbstractMatrix,
                            aoas::AbstractVector, Gammas::AbstractVector, sigmas::AbstractVector,
                            Us::AbstractMatrix, elements_settings::AbstractMatrix, update_states)
    calc_Gammas!(Gammas, ll, aoas, Uinfs, elements_settings)
    for ei in 1:ll.nelements
        sweep = calc_sweep(ll, ei)
        cd = calc_cd(ll.elements[ei], aoas[ei], view(elements_settings, ei, :)...)
        UsΛ = Uinfs[1, ei]*ll.lines[1, ei] + Uinfs[2, ei]*ll.lines[2, ei] + Uinfs[3, ei]*ll.lines[3, ei]
        UinfΛ1 = Uinfs[1, ei] - UsΛ*ll.lines[1, ei]
        UinfΛ2 = Uinfs[2, ei] - UsΛ*ll.lines[2, ei]
        UinfΛ3 = Uinfs[3, ei] - UsΛ*ll.lines[3, ei]
        magUinfΛ = sqrt(UinfΛ1^2 + UinfΛ2^2 + UinfΛ3^2)
        beta = calc_sweptaoa(ll, UinfΛ1, UinfΛ2, UinfΛ3, ei)
        phi = aoas[ei] - beta
        magUΛ = magUinfΛ / cosd(phi)
        dl1 = ll.horseshoes[1, 3, ei] - ll.horseshoes[1, 2, ei]
        dl2 = ll.horseshoes[2, 3, ei] - ll.horseshoes[2, 2, ei]
        dl3 = ll.horseshoes[3, 3, ei] - ll.horseshoes[3, 2, ei]
        Uxdl1 = UinfΛ2*dl3 - UinfΛ3*dl2
        Uxdl2 = UinfΛ3*dl1 - UinfΛ1*dl3
        Uxdl3 = UinfΛ1*dl2 - UinfΛ2*dl1
        magUxdl = sqrt(Uxdl1^2 + Uxdl2^2 + Uxdl3^2)
        magUxdl /= math.abs_smooth(cosd(phi), 0.01)
        area = ll.chords[ei] * math.abs_smooth( dl1*ll.spans[1, ei] + dl2*ll.spans[2, ei] + dl3*ll.spans[3, ei], 0.01)
        Lambda = cd * 0.5*magUΛ^2*area / magUxdl
        sigma = Lambda/math.abs_smooth(ll.chords[ei]*cosd(sweep), 0.01)
        for i in 1:3
            Us[i, ei] = -0.5 * sigma^ll.sigmaexponent/2 * ll.swepttangents[i, ei]
            Us[i, ei] *= ll.sigmafactor
        end
        sigmas[ei] = sigma
    end
    Us .+= Uinfs
    sch = get(Main.SCHEME, ll, nothing)
    if !isnothing(sch) && sch.kind == :state
        Main.state_selfUind!(ll, aoas, Gammas, Us, elements_settings)
    else
        selfUind!(ll, Gammas, Us)
    end
    calc_UΛs!(ll, Us)
    for ei in 1:ll.nelements
        residuals[ei] = aoas[ei] - calc_sweptaoa(ll, Us, ei)
    end
    update_states(elements_settings, ll, aoas, Uinfs)
end

# Named schemes (widths in units of the reference chord)
const SCHEMES = Dict(
    "none"         => (; kind=:none),
    "uniform"      => (; kind=:uniform, epsc=0.25),
    "core0"        => (; kind=:core, epsc=0.0),      # kernel rebuilt with K = 1 (must match "none")
    "core0.125"    => (; kind=:core, epsc=0.125),
    "core0.25"     => (; kind=:core, epsc=0.25),
    "core0.5"      => (; kind=:core, epsc=0.5),
    "corr0.25-lc"  => (; kind=:corr, epsc=0.25, mode=:normalize),
    "corr0.5-lc"   => (; kind=:corr, epsc=0.5, mode=:normalize),
    "corr0.25-lq"  => (; kind=:corr, epsc=0.25, mode=:lq_xi),
    "corr0.5-lq"   => (; kind=:corr, epsc=0.5, mode=:lq_xi),
    "corr0.25-g8"  => (; kind=:corr, epsc=0.25, mode=:glauert, M=8),
    "corr0.25-g12" => (; kind=:corr, epsc=0.25, mode=:glauert, M=12),
    "corr0.25-g16" => (; kind=:corr, epsc=0.25, mode=:glauert, M=16),
    "corr0.25-ga12"  => (; kind=:corr, epsc=0.25, mode=:glauert_avg, M=12),
    "corr0.25-ga16"  => (; kind=:corr, epsc=0.25, mode=:glauert_avg, M=16),
    "corr0.25-gt12"  => (; kind=:corr, epsc=0.25, mode=:glauert_tip, M=12),
    "corr0.25-g20"   => (; kind=:corr, epsc=0.25, mode=:glauert, M=20),
    "corr0.25-g24"   => (; kind=:corr, epsc=0.25, mode=:glauert, M=24),
    "corr0.25-g30"   => (; kind=:corr, epsc=0.25, mode=:glauert, M=30),
    "corr0.25-tz0.90" => (; kind=:corr, epsc=0.25, mode=:glauert_tipzone, M=12, tipzone=0.90),
    "corr0.25-tz0.95" => (; kind=:corr, epsc=0.25, mode=:glauert_tipzone, M=12, tipzone=0.95),
    "corr0.25-tz0.98" => (; kind=:corr, epsc=0.25, mode=:glauert_tipzone, M=12, tipzone=0.98),
    "corr0.25-bl90-97" => (; kind=:corr, epsc=0.25, mode=:glauert_blend, M=12, blend=(0.90, 0.97)),
    "corr0.25-bl85-95" => (; kind=:corr, epsc=0.25, mode=:glauert_blend, M=12, blend=(0.85, 0.95)),
    "corr0.25-bl93-99" => (; kind=:corr, epsc=0.25, mode=:glauert_blend, M=12, blend=(0.93, 0.99)),
    "state-a"          => (; kind=:state, epsc=0.25, M=12, slo=0.01, shi=0.05),
    "state-b"          => (; kind=:state, epsc=0.25, M=12, slo=0.03, shi=0.07),
    "state-c"          => (; kind=:state, epsc=0.25, M=12, slo=0.0, shi=0.03),
    "nbr0.125"         => (; kind=:state, epsc=0.25, M=12, slo=0.03, shi=0.07, nbc=0.125),
    "nbr0.25"          => (; kind=:state, epsc=0.25, M=12, slo=0.03, shi=0.07, nbc=0.25),
    "nbr0.5"           => (; kind=:state, epsc=0.25, M=12, slo=0.03, shi=0.07, nbc=0.5),
)

function build(wing, scheme; nel=40, mesh=Symbol(get(ENV, "MESH", "default")))
    w = (wing == "weber" ? weber : a50k27)(; nel, mesh)
    if scheme.kind != :none
        SCHEME[w.ll] = (; kind=scheme.kind, eps=scheme.epsc*w.chord, L=get(scheme, :Lc, 0.0)*w.chord,
                          mode=get(scheme, :mode, :normalize), tipwiden=get(scheme, :tipwiden, false),
                          feps=get(scheme, :fepsc, scheme.epsc)*w.chord, M=get(scheme, :M, 0), tipzone=get(scheme, :tipzone, 1.0), blend=get(scheme, :blend, (1.0, 1.0)),
                          slo=get(scheme, :slo, 0.01), shi=get(scheme, :shi, 0.05), dalpha=get(scheme, :dalpha, 0.5),
                          nb=get(scheme, :nbc, 0.0)*w.chord)
        pnl.calc_Geff!(w.ll)
    end
    return w
end

solver_optargs = (; abstol = 1e-9, maxiters = 800)

function coefficients(w, Uinfs, Uinf; distributions=nothing)
    sch = get(SCHEME, w.ll, nothing)
    if !isnothing(sch) && sch.kind == :state
        set_effective_geff!(w.ll, w.ll.aoas)
    end
    pnl.calc_forcemoment_coefficients(w.ll, Uinfs, Uinf, rho, w.cref, w.b;
                    Aref = w.Aref, X0 = w.X0, use_Uind_for_force = false, distributions)
end

function sweep(w; solver=pnl.optimization_solver, step=0.5, amax=50.0, cold=true)
    ll = w.ll; rows = []; cache = Dict()
    for AOAs in (range(0, -amax, step=-step), range(0, amax, step=step))
        last = nothing; lastok = 0
        for AOA in AOAs
            Uinf = w.magUinf*[cosd(AOA), 0, sind(AOA)]; Uinfs = repeat(Uinf, 1, ll.nelements)
            guess = !isnothing(last) && lastok <= 3 ? last : AOA
            t = time()
            res, cache = pnl.solve(ll, Uinfs; aoas_initial_guess=guess, align_joints_with_Uinfs=w.align,
                                   solver, solver_optargs, solver_cache=cache)
            t = time() - t
            ok = pnl.SimpleNonlinearSolve.SciMLBase.successful_retcode(res)
            c = coefficients(w, Uinfs, Uinf)
            f! = pnl.generate_f_residual(ll, Uinfs, tuple; cache=Dict())
            J = ForwardDiff.jacobian(x -> (du = similar(x); f!(du, x, nothing); du), collect(ll.aoas))
            eigmin = minimum(real.(eigvals(J)))
            warm = deepcopy(ll.aoas); CLc, okc = NaN, false
            if cold
                rc, cache = pnl.solve(ll, Uinfs; aoas_initial_guess=AOA, align_joints_with_Uinfs=w.align,
                                      solver, solver_optargs, solver_cache=cache)
                okc = pnl.SimpleNonlinearSolve.SciMLBase.successful_retcode(rc)
                CLc = coefficients(w, Uinfs, Uinf).CL
                ll.aoas .= warm
            end
            push!(rows, (; aoa=AOA, ok, CL=c.CL, CD=c.CD, Cm=c.Cm, eigmin, t, okc, CLc))
            if ok; last = deepcopy(ll.aoas); lastok = 0; else; lastok += 1; end
        end
    end
    return sort(rows, by = r -> r.aoa)
end

function write_rows(file, rows)
    open(file, "w") do f
        println(f, join(keys(rows[1]), ","))
        for r in rows; println(f, join(values(r), ",")); end
    end
end
