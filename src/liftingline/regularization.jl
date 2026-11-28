#=##############################################################################
# DESCRIPTION
    Spanwise regularization of the lifting line.

    Past stall, the lifting-line residual folds first through spanwise-
    alternating (grid-scale) modes, whose self-influence grows as c/Δy. The
    regularization replaces the induced-velocity operator by

        V_ind = G_ε Γ + (G_0 - G_ε) F Γ,     F = P + W (I - P)

    where G_0 is the exact (singular) effective-horseshoe influence, G_ε the
    same influence with core-regularized (Lamb-Oseen) Biot-Savart kernels of
    core size ε, P the least-squares projection of the circulation onto the
    first M Glauert modes sin(kθ), and W = diag(w) an optional smooth blend that
    restores the exact kernel near the wing tips. Smooth loadings thus see the
    exact kernel, while the grid-scale remainder sees the cored kernel. The
    operator does not depend on the solution, so it is folded into the
    precomputed matrix `Geff` and adds no cost per residual evaluation.

    See the docs page "Lifting Line → Spanwise Regularization" for the
    derivation, the comparison against other regularizations, and trade-offs.

# AUTHORSHIP
  * Created   : Nov 2026
  * License   : MIT License
=###############################################################################


"""
Core factor of a Gaussian (Lamb-Oseen) regularized vortex filament,
``K(r) = 1 - \\exp(-r^2/\\varepsilon^2)``, where `dist2` is ``r^2``.
"""
_corefactor(dist2, corewidth) = corewidth > 0 ? -expm1(-dist2/corewidth^2) : one(dist2)

"""
    _U_coresegment(xa, xb, x, strength, corewidth)

Velocity induced at `x` by a straight vortex segment from `xa` to `xb` with
constant circulation `strength` (Eq. 31.32 in Branlard 2017), multiplied by the
core factor ``K(r)``. The distance ``r`` is the perpendicular distance to the
segment when the target projects onto it, and the distance to the closest end
point otherwise (Hoydonck's "capsule" definition). Returns a 3-tuple.
"""
function _U_coresegment(xa, xb, x, strength, corewidth)
    r11, r12, r13 = x[1] - xa[1], x[2] - xa[2], x[3] - xa[3]
    r21, r22, r23 = x[1] - xb[1], x[2] - xb[2], x[3] - xb[3]
    r01, r02, r03 = xb[1] - xa[1], xb[2] - xa[2], xb[3] - xa[3]

    c1 = r12*r23 - r13*r22
    c2 = r13*r21 - r11*r23
    c3 = r11*r22 - r12*r21
    cc = c1^2 + c2^2 + c3^2

    n1 = sqrt(r11^2 + r12^2 + r13^2)
    n2 = sqrt(r21^2 + r22^2 + r23^2)
    L2 = r01^2 + r02^2 + r03^2
    den = n1*n2*(n1*n2 + r11*r21 + r12*r22 + r13*r23)

    T = promote_type(typeof(cc), typeof(strength), typeof(corewidth))
    if cc < 1e-24 || den < 1e-24 || L2 < 1e-24          # Target on the filament line
        return (zero(T), zero(T), zero(T))
    end

    s = (r11*r01 + r12*r02 + r13*r03) / L2              # Projection onto the segment
    dist2 = s < 0 ? n1^2 : s > 1 ? n2^2 : cc/L2

    f = strength/(4*pi) * (n1 + n2) / den * _corefactor(dist2, corewidth)
    return (f*c1, f*c2, f*c3)
end

"""
    _U_coresemiinfinite(xa, d, x, strength, corewidth)

Velocity induced at `x` by a semi-infinite vortex line starting at `xa` in the
unit direction `d` (Eq. 31.42 in Branlard 2017), multiplied by the core factor
``K(r)`` with the same distance definition as [`_U_coresegment`](@ref).
"""
function _U_coresemiinfinite(xa, d, x, strength, corewidth)
    r11, r12, r13 = x[1] - xa[1], x[2] - xa[2], x[3] - xa[3]

    c1 = d[2]*r13 - d[3]*r12
    c2 = d[3]*r11 - d[1]*r13
    c3 = d[1]*r12 - d[2]*r11
    cc = c1^2 + c2^2 + c3^2

    n1 = sqrt(r11^2 + r12^2 + r13^2)
    s = d[1]*r11 + d[2]*r12 + d[3]*r13
    den = n1*(n1 - s)

    T = promote_type(typeof(cc), typeof(strength), typeof(corewidth))
    if cc < 1e-24 || den < 1e-24                        # Target on the filament line
        return (zero(T), zero(T), zero(T))
    end

    dist2 = s < 0 ? n1^2 : cc

    f = strength/(4*pi) / den * _corefactor(dist2, corewidth)
    return (f*c1, f*c2, f*c3)
end

"Mirror point `p` about the plane through `x0` with unit normal `n`"
function _mirror_point(p, x0, n)
    h = (p[1] - x0[1])*n[1] + (p[2] - x0[2])*n[2] + (p[3] - x0[3])*n[3]
    return (p[1] - 2*h*n[1], p[2] - 2*h*n[2], p[3] - 2*h*n[3])
end

"Mirror direction `d` about a plane with unit normal `n`"
function _mirror_direction(d, n)
    dn = d[1]*n[1] + d[2]*n[2] + d[3]*n[3]
    return (d[1] - 2*dn*n[1], d[2] - 2*dn*n[2], d[3] - 2*dn*n[3])
end

"Segment with its ground-plane image (if `ground` is not `nothing`)"
function _U_coresegment_ground(xa, xb, x, strength, corewidth, ground)
    u = _U_coresegment(xa, xb, x, strength, corewidth)
    if !isnothing(ground)
        um = _U_coresegment(_mirror_point(xa, ground[1], ground[2]),
                            _mirror_point(xb, ground[1], ground[2]), x, -strength, corewidth)
        u = u .+ um
    end
    return u
end

"Semi-infinite line with its ground-plane image (if `ground` is not `nothing`)"
function _U_coresemiinfinite_ground(xa, d, x, strength, corewidth, ground)
    u = _U_coresemiinfinite(xa, d, x, strength, corewidth)
    if !isnothing(ground)
        um = _U_coresemiinfinite(_mirror_point(xa, ground[1], ground[2]),
                                 _mirror_direction(d, ground[2]), x, -strength, corewidth)
        u = u .+ um
    end
    return u
end

"""
    calc_Geff_core!(Geff, effective_horseshoes, Dinfs, midpoints,
                        swepttangents, lines, sweptnormals, nelements, corewidth;
                        ground_position, ground_normal, add_surface, add_wake)

Add to `Geff[mi, ei, k]` the unit-strength velocity induced by the `ei`-th
effective horseshoe on the `mi`-th midpoint, projected on the `k`-th local
basis vector (`swepttangents`, `lines`, `sweptnormals`), using core-regularized
kernels of core size `corewidth` (`corewidth = 0` gives the exact kernel).

Each effective horseshoe is a closed ring through nodes 1-2-3-4 (surface
contribution) plus a semi-infinite horseshoe shed from the trailing-edge nodes
1 and 4 along `Dinfs` (wake contribution), as in [`calc_Geff!`](@ref).
"""
function calc_Geff_core!(Geff::AbstractArray{<:Number, 3},
                            effective_horseshoes::AbstractArray{<:Number},
                            Dinfs::AbstractArray{<:Number, 3},
                            midpoints::AbstractMatrix,
                            swepttangents::AbstractMatrix, lines::AbstractMatrix,
                            sweptnormals::AbstractMatrix,
                            nelements::Int, corewidth::Number;
                            ground_position=[-Inf, -Inf, -Inf], ground_normal=[0, 0, 1],
                            add_surface=true, add_wake=true)

    ground = isfinite(norm(ground_position)) ? (Tuple(ground_position), Tuple(ground_normal)) : nothing

    Threads.@threads for mi in axes(midpoints, 2)                     # Iterate over midpoints

        x = (midpoints[1, mi], midpoints[2, mi], midpoints[3, mi])

        for ei in 1:nelements                                  # Iterate over effective horseshoes

            H = view(_horseshoes_at(effective_horseshoes, mi), :, :, ei)
            node(k) = (H[1, k], H[2, k], H[3, k])

            u = _U_coresegment_ground(node(1), node(2), x, 0.0, corewidth, nothing)   # Zero of the right type

            if add_surface                                     # Closed ring 1-2-3-4-1
                for (a, b) in ((1, 2), (2, 3), (3, 4), (4, 1))
                    u = u .+ _U_coresegment_ground(node(a), node(b), x, 1, corewidth, ground)
                end
            end

            if add_wake                                        # Semi-infinite horseshoe from TE nodes
                da = (Dinfs[1, 1, ei], Dinfs[2, 1, ei], Dinfs[3, 1, ei])
                db = (Dinfs[1, 2, ei], Dinfs[2, 2, ei], Dinfs[3, 2, ei])
                u = u .+ _U_coresemiinfinite_ground(node(1), da, x, -1, corewidth, ground)
                u = u .+ _U_coresegment_ground(node(1), node(4), x, 1, corewidth, ground)
                u = u .+ _U_coresemiinfinite_ground(node(4), db, x, 1, corewidth, ground)
            end

            Geff[mi, ei, 1] += u[1]*swepttangents[1, mi] + u[2]*swepttangents[2, mi] + u[3]*swepttangents[3, mi]
            Geff[mi, ei, 2] += u[1]*lines[1, mi] + u[2]*lines[2, mi] + u[3]*lines[3, mi]
            Geff[mi, ei, 3] += u[1]*sweptnormals[1, mi] + u[2]*sweptnormals[2, mi] + u[3]*sweptnormals[3, mi]
        end
    end

    return Geff
end

"""
    _Uind_core!(self::LiftingLine, Gammas, targets, out; horseshoes=self.horseshoes,
                    add_boundvortices=true, ground_normal, ground_position)

Add to `out[:, i]` the velocity induced on `targets[:, i]` by horseshoes of
circulation `Gammas` evaluated with the core-regularized kernels of core size
`corewidth` (default `self.corewidth[]`; 0 gives the exact kernel): closed ring 1-2-3-4-1 (if `add_boundvortices`) plus the
semi-infinite horseshoe shed from nodes 1 and 4 along `self.Dinfs`, with ground
images if a ground plane is set. Same geometry as the exact [`Uind!`](@ref) and
as [`calc_Geff_core!`](@ref).
"""
function _Uind_core!(self, Gammas::AbstractVector,
                        targets::AbstractMatrix, out::AbstractMatrix;
                        horseshoes::AbstractArray=self.horseshoes,
                        add_boundvortices=true,
                        ground_normal=self.ground_normal,
                        ground_position=self.ground_position,
                        corewidth=self.corewidth[],
                        optargs...)

    ground = isfinite(norm(ground_position)) ? (Tuple(ground_position), Tuple(ground_normal)) : nothing
    Dinfs = self.Dinfs

    Threads.@threads for ti in 1:size(targets, 2)              # Iterate over targets

        x = (targets[1, ti], targets[2, ti], targets[3, ti])

        for ei in 1:self.nelements                             # Iterate over horseshoes

            node(k) = (horseshoes[1, k, ei], horseshoes[2, k, ei], horseshoes[3, k, ei])
            G = Gammas[ei]

            u = _U_coresegment_ground(node(1), node(2), x, zero(G), corewidth, nothing)   # Zero of the right type

            if add_boundvortices                               # Closed ring 1-2-3-4-1
                for (a, b) in ((1, 2), (2, 3), (3, 4), (4, 1))
                    u = u .+ _U_coresegment_ground(node(a), node(b), x, G, corewidth, ground)
                end
            end

            # Semi-infinite horseshoe from TE nodes
            da = (Dinfs[1, 1, ei], Dinfs[2, 1, ei], Dinfs[3, 1, ei])
            db = (Dinfs[1, 2, ei], Dinfs[2, 2, ei], Dinfs[3, 2, ei])
            u = u .+ _U_coresemiinfinite_ground(node(1), da, x, -G, corewidth, ground)
            u = u .+ _U_coresegment_ground(node(1), node(4), x, G, corewidth, ground)
            u = u .+ _U_coresemiinfinite_ground(node(4), db, x, G, corewidth, ground)

            out[1, ti] += u[1]
            out[2, ti] += u[2]
            out[3, ti] += u[3]
        end
    end

    return out
end

"""
    calc_Freg!(Freg, horseshoes, nelements, glauertmodes, tipblend)

Smooth-part operator ``F = P + W (I - P)``.

``P`` is the weighted least-squares projection of the circulation onto the
first `glauertmodes` Glauert modes ``\\sin(k\\theta)``, ``k = 1, …, M``, with
``\\eta = \\cos\\theta`` the arc length along the lifting line normalized to
``[-1, 1]`` (the spanwise position ``2y/b`` for wings without dihedral) and
weights equal to the element lengths. The modes vanish at both ends with the
square-root behavior of the circulation near a tip, so smooth loadings are
reproduced while every finer mode, including the grid-scale sawtooth, is
removed uniformly along the span.

``W = \\mathrm{diag}(w)`` blends back the exact kernel near the tips, with
``w`` rising from 0 at ``|\\eta| = `` `tipblend[1]` to 1 at ``|\\eta| = ``
`tipblend[2]` as a ``C^2`` smoother step. Use `tipblend = nothing` to disable
the blend (``F = P``).
"""
function calc_Freg!(Freg::AbstractMatrix, horseshoes::AbstractArray{<:Number, 3},
                        nelements::Int, glauertmodes::Int, tipblend)

    if glauertmodes >= nelements
        # The sampled sine basis already spans all strip strengths.
        copyto!(Freg, I(nelements))
        return Freg
    end
    ds = [sqrt((horseshoes[1, 3, j] - horseshoes[1, 2, j])^2 +
               (horseshoes[2, 3, j] - horseshoes[2, 2, j])^2 +
               (horseshoes[3, 3, j] - horseshoes[3, 2, j])^2) for j in 1:nelements]
    s = cumsum(ds) .- ds./2                                 # Arc length at midpoints
    eta = 2 .* s ./ sum(ds) .- 1
    theta = acos.(clamp.(eta, -1, 1))

    B = [sin(k*theta[j]) for j in 1:nelements, k in 1:glauertmodes]
    Bt = transpose(B)                                       # (not B', which conjugates complex-step numbers)
    P = B * ((Bt * (ds .* B)) \ (Bt .* transpose(ds)))

    Freg .= P
    if !isnothing(tipblend)
        eta0, eta1 = tipblend
        for j in 1:nelements
            aeta = eta[j] < 0 ? -eta[j] : eta[j]          # abs() that preserves complex-step perturbations
            w = _smootherstep((aeta - eta0) / (eta1 - eta0))
            for i in 1:nelements
                Freg[j, i] = (1 - w)*P[j, i] + (i == j ? w : zero(w))
            end
        end
    end

    return Freg
end

"C² smoother step: 0 for x ≤ 0, 1 for x ≥ 1"
_smootherstep(x) = x <= 0 ? zero(x) : x >= 1 ? one(x) : x^3*(10 - 15*x + 6*x^2)

calc_Freg!(self::LiftingLine) = calc_Freg!(self.Freg, self.horseshoes, self.nelements,
                                            self.glauertmodes, self.tipblend)

"""
    calc_autocorewidth(horseshoes, chords, nelements, factor)
    calc_autocorewidth(self::LiftingLine)

Core size of the spanwise regularization when `corewidth = :auto`: `factor`
times the mean chord weighted by the length of each bound vortex,
``\\varepsilon = f \\sum_i c_i \\Delta s_i / \\sum_i \\Delta s_i``.
"""
function calc_autocorewidth(horseshoes::AbstractArray{<:Number, 3}, chords::AbstractVector,
                            nelements::Int, factor::Number)
    num = zero(eltype(chords))
    den = zero(eltype(horseshoes))
    for ei in 1:nelements
        ds = sqrt((horseshoes[1, 3, ei] - horseshoes[1, 2, ei])^2 +
                  (horseshoes[2, 3, ei] - horseshoes[2, 2, ei])^2 +
                  (horseshoes[3, 3, ei] - horseshoes[3, 2, ei])^2)
        num += chords[ei]*ds
        den += ds
    end
    return factor * num / den
end

calc_autocorewidth(self::LiftingLine) = calc_autocorewidth(self.horseshoes, self.chords,
                                                            self.nelements, self.corewidthfactor)

"""
    calc_Geff_regularized!(self::LiftingLine; add_surface=true, add_wake=true)

Assemble the regularized influence ``G_\\varepsilon + (G_0 - G_\\varepsilon) F``
into `self.Geff`, caching the surface contributions of the exact and cored
kernels (`Geffnowake`, `Geffcorenowake`) so that only the wake is recomputed
when the freestream direction changes.
"""
function calc_Geff_regularized!(self::LiftingLine; add_surface=true, add_wake=true)

    args = (self.effective_horseshoes, self.Dinfs, self.midpoints,
            self.swepttangents, self.lines, self.sweptnormals, self.nelements)
    kwargs = (; ground_position=self.ground_position, ground_normal=self.ground_normal)

    if add_surface
        calc_Freg!(self)                                    # Geometry might have changed

        self.Geffnowake .= 0
        self.Geffcorenowake .= 0
        calc_Geff_core!(self.Geffnowake, args..., 0; kwargs..., add_surface=true, add_wake=false)
        calc_Geff_core!(self.Geffcorenowake, args..., self.corewidth[]; kwargs..., add_surface=true, add_wake=false)
    end

    self.Geff .= self.Geffnowake
    self.Geffcore .= self.Geffcorenowake

    if add_wake
        calc_Geff_core!(self.Geff, args..., 0; kwargs..., add_surface=false, add_wake=true)
        calc_Geff_core!(self.Geffcore, args..., self.corewidth[]; kwargs..., add_surface=false, add_wake=true)
    end

    # G = G_eps + (G_0 - G_eps) F
    for k in 1:3
        G0 = self.Geff[:, :, k]
        Ge = view(self.Geffcore, :, :, k)
        self.Geff[:, :, k] .= Ge .+ (G0 .- Ge) * self.Freg
    end

    return nothing
end
