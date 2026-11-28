#=##############################################################################
# Direct coupling between distinct, continuous lifting lines.
# See Goates & Hunsaker, J. Aircraft 60 (2023), Sec. IV.A.
=###############################################################################

"""
    MultiLiftingLine(surfaces, names)

Group positioned `LiftingLine` objects in a common Cartesian frame. Each child
is one continuous lifting line and retains its own section polars, effective
horseshoes, tip regularization, and wake. Names default to Surface1, Surface2,
etc. Use `get_body(system, name)` or `get_body(system, index)` to access a child.
Pass `origin` and `orientation` to the child constructor or to `remorph!` to
place the geometry. A subsequent remorph preserves its installation by default.
"""
struct MultiLiftingLine{S,R}
    surfaces::S
    names::Vector{String}
    ranges::Vector{UnitRange{Int}}
    nelements::Int
    Geff::Array{R,3}
end

function MultiLiftingLine(surfaces, names=["Surface$i" for i in eachindex(surfaces)])
    lines = Tuple(surfaces)
    isempty(lines) && throw(ArgumentError("supply at least one lifting line"))
    all(s -> s isa LiftingLine, lines) || throw(ArgumentError("expected LiftingLine children"))
    length(names) == length(lines) && allunique(names) || throw(ArgumentError("supply a unique name for each surface"))
    allunique(objectid(s.Gammas) for s in lines) || throw(ArgumentError("each child needs independent solution storage"))
    R = eltype(first(lines).Gammas)
    all(s -> eltype(s.Gammas) == R, lines) || throw(ArgumentError("construct all surfaces with the same number type"))
    ends = cumsum([s.nelements for s in lines])
    ranges = [ends[i]-s.nelements+1:ends[i] for (i,s) in pairs(lines)]
    return MultiLiftingLine(lines, collect(String, names), ranges, ends[end], zeros(R, ends[end], ends[end], 3))
end

get_body(sys::MultiLiftingLine, index::Integer) = sys.surfaces[index]
function get_body(sys::MultiLiftingLine, name::AbstractString)
    i = findfirst(==(name), sys.names)
    isnothing(i) && throw(KeyError(name))
    return sys.surfaces[i]
end

_horseshoes_at(h::AbstractArray{T,3}, i) where T = h
_horseshoes_at(h::AbstractArray{T,4}, i) where T = view(h, :, :, :, i)

# The rows use the receiving section's frame. Regularization acts on the
# columns (source circulation), so interpolation across a gap is impossible.
function _cross_influence!(block, dst, src)
    fill!(block, 0)
    args = (src.horseshoes, src.Dinfs, dst.midpoints, dst.swepttangents,
            dst.lines, dst.sweptnormals, src.nelements)
    ground = (; src.ground_position, src.ground_normal)
    if src.corewidth[] > 0
        cored = zero(block)
        calc_Geff_core!(block, args..., 0; ground...)
        calc_Geff_core!(cored, args..., src.corewidth[]; ground...)
        for k in 1:3
            exact = view(block, :, :, k)
            core = view(cored, :, :, k)
            exact .= core + (exact - core)*src.Freg
        end
    else
        calc_Geff!(block, args...; ground..., offset=src.kerneloffset, cutoff=src.kernelcutoff)
    end
    return block
end

function _assemble_system!(sys)
    for (j, src) in pairs(sys.surfaces), (i, dst) in pairs(sys.surfaces)
        block = view(sys.Geff, sys.ranges[i], sys.ranges[j], :)
        if i == j
            block .= src.Geff
        else
            _cross_influence!(block, dst, src)
        end
    end
end

function Uind!(sys::MultiLiftingLine, targets::AbstractMatrix, out::AbstractMatrix; kwargs...)
    for s in sys.surfaces
        Uind!(s, targets, out; kwargs...)
    end
    return out
end

function save(sys::MultiLiftingLine, filename::AbstractString; kwargs...)
    return join(save(s, filename*"_"*name; kwargs...) for (s,name) in zip(sys.surfaces,sys.names))
end

# Store the three freestream components in receiver coordinates and the section
# geometry used by both closures. All quantities have the child's number type.
function _section_data(sys, U)
    N = sys.nelements
    data = (; velocity=similar(sys.Geff,N,3), speed=similar(sys.Geff,N),
              beta=similar(sys.Geff,N), sweep=similar(sys.Geff,N),
              chord=similar(sys.Geff,N))
    for (s, rows) in zip(sys.surfaces, sys.ranges), (i, row) in enumerate(rows)
        t, l, n = view(s.swepttangents,:,i), view(s.lines,:,i), view(s.sweptnormals,:,i)
        velocity = view(U,:,row)
        x, y, z = dot(t,velocity), dot(l,velocity), dot(n,velocity)
        dl = view(s.horseshoes,:,3,i) - view(s.horseshoes,:,2,i)
        base = sqrt(x*x + z*z)
        base > 0 || throw(DomainError(base, "upstream velocity normal to each lifting line must be nonzero"))
        data.velocity[row,1] = x
        data.velocity[row,2] = y
        data.velocity[row,3] = z
        data.speed[row] = base
        data.beta[row] = atand(z,x)
        data.sweep[row] = calc_sweep(s,i)
        data.chord[row] = s.chords[i] * _strip_width(s,i) / norm(dl)
    end
    return data
end

function _system_work(sys, ::Type{T}) where T
    return (; gamma=zeros(T,sys.nelements), sigma=zeros(T,sys.nelements),
            drag=zeros(T,sys.nelements), claero=zeros(T,sys.nelements),
            velocity=zeros(T,sys.nelements,3),
            settings=map(s -> Matrix{T}(s.elements_settings),sys.surfaces))
end

@inline _polar_parameters(::StripwiseElement{N}, settings, i) where N =
    ntuple(k -> @inbounds(settings[i,k]), Val(N-1))

function _strengths!(work, state, full, data, s, settings, rows, N)
    @inbounds for (i, j) in enumerate(rows)
        alpha, base, sweep = state[j], data.speed[j], data.sweep[j]
        params = _polar_parameters(s.elements[i],settings,i)
        cl = calc_sweptcl(s.elements[i], sweep, alpha, params...; claero=true)
        scale = full ? state[N+j] : inv(cosd(alpha - data.beta[j]))
        chord = data.chord[j]
        speed = base*scale
        work.claero[j] = cl
        work.gamma[j] = cl*speed*chord/2
        if !iszero(s.sigmafactor)
            cd = calc_cd(s.elements[i], alpha, params...)
            if full
                sigma = cd*speed*chord/(2*s.chords[i]*cosd(sweep))
            else
                # Same magnitude and smooth denominators as calc_residuals!.
                cosine = cosd(alpha-data.beta[j])
                sigma = cd*base*scale^2*math.abs_smooth(cosine,0.01)*chord /
                        (2*math.abs_smooth(s.chords[i]*cosd(sweep),0.01))
            end
            work.sigma[j] = sigma
            work.drag[j] = -s.sigmafactor*sigma^s.sigmaexponent/4
        end
    end
end

function _system_residual!(out, state, work, sys, data, U, update_states, full)
    N = sys.nelements
    for (s,rows,settings) in zip(sys.surfaces, sys.ranges, work.settings)
        if update_states !== tuple
            settings .= s.elements_settings
            update_states(settings, s, view(state,rows), view(U,:,rows))
        end
        _strengths!(work,state,full,data,s,settings,rows,N)
    end
    for k in 1:3
        LA.mul!(view(work.velocity,:,k),view(sys.Geff,:,:,k),work.gamma)
    end
    @inbounds for i in 1:N
        x = work.velocity[i,1] + data.velocity[i,1] + work.drag[i]
        z = work.velocity[i,3] + data.velocity[i,3]
        out[i] = state[i] - atand(z,x)
        if full
            out[N+i] = state[N+i] - sqrt(x*x+z*z)/data.speed[i]
        end
    end
    return nothing
end

function _store_system_solution!(sys, state, work, U, full, addfields, raise_warn)
    for (s,rows,settings) in zip(sys.surfaces,sys.ranges,work.settings)
        s.aoas .= view(state,rows)
        s.Gammas .= view(work.gamma,rows)
        s.sigmas .= view(work.sigma,rows)
        s.claeros .= view(work.claero,rows)
        s.elements_settings .= settings
        for (i,j) in enumerate(rows), k in 1:3
            # Legacy force evaluation omits the empirical dragging-line velocity.
            drag = full ? work.drag[j] : zero(eltype(state))
            s.external_induction[k,i] = (work.velocity[j,1]+drag)*s.swepttangents[k,i] +
                    work.velocity[j,2]*s.lines[k,i] + work.velocity[j,3]*s.sweptnormals[k,i]
        end
        s.Us .= view(U,:,rows) .+ s.external_induction
        # Remove effective self-induction, leaving the ambient correction needed
        # when a child recomputes its force using physical self-horseshoes.
        selfUind!(s,-s.Gammas,s.external_induction)
        if addfields
            gt.add_field(s.grid,"Uinf","vector",collect(eachcol(view(U,:,rows))),"cell"; raise_warn)
            gt.add_field(s.grid,"Gamma","scalar",s.Gammas,"cell"; raise_warn)
            gt.add_field(s.grid,"angleofattack","scalar",s.aoas,"cell"; raise_warn)
        end
    end
end

"""
    solve(system::MultiLiftingLine, Uinfs; closure=:angle, ...)

Solve one directly coupled nonlinear system. Input is a world-frame velocity
vector or a 3 × N matrix in surface order. The default angle closure uses
`|V∞Λ| / cos(α - β)`. With `closure=:full_speed` each strip also solves for
`s = |VΛ| / |V∞Λ|` using the total projected velocity. Its circulation is
`Γ = cℓΛ |VΛ| dA / (2 |dl|)`. The result state is [angles; speed ratios] in
full-speed mode. Children always store angles in degrees in `aoas`.
"""
function solve(sys::MultiLiftingLine, Uinf::AbstractVector; kwargs...)
    length(Uinf) == 3 || throw(DimensionMismatch("expected a three-component freestream"))
    return solve(sys, repeat(Uinf,1,sys.nelements); kwargs...)
end

function solve(sys::MultiLiftingLine, U::AbstractMatrix;
               closure=:angle, aoas_initial_guess=0.0, align_joints_with_Uinfs=false,
               addfields=true, raise_warn=false, solver=optimization_solver,
               solver_optargs=(; abstol=1e-9), solver_cache=Dict(), debug=false,
               Dinfs=U, update_states=tuple)
    closure in (:angle,:full_speed) || throw(ArgumentError("closure must be :angle or :full_speed"))
    N = sys.nelements
    size(U) == (3,N) || throw(DimensionMismatch("expected a 3 × $N inflow matrix"))
    wake = Dinfs isa AbstractVector ? repeat(Dinfs,1,N) : Dinfs
    size(wake) == (3,N) || throw(DimensionMismatch("expected a 3 × $N wake-direction matrix"))
    for (s,rows) in zip(sys.surfaces,sys.ranges)
        align_joints_with_Uinfs && align_joints_with_Uinfs!(s,view(U,:,rows))
        calc_Dinfs!(s,view(wake,:,rows))
    end
    _assemble_system!(sys)
    data = _section_data(sys,U)
    full = closure === :full_speed
    guess = similar(data.speed, full ? 2N : N)
    guess[1:N] .= aoas_initial_guess
    full && fill!(view(guess,N+1:2N),1)
    work_by_type = Dict{DataType,Any}()
    calls = Ref(0)
    history = Float64[]
    function f!(res, state::AbstractVector{T}, p) where T
        work = get!(work_by_type,T) do
            _system_work(sys,T)
        end
        _system_residual!(res,state,work,sys,data,U,update_states,full)
        calls[] += 1
        debug && push!(history, real(FD.value(sqrt(mean(res.^2)))))
        return nothing
    end
    problem = SimpleNonlinearSolve.NonlinearProblem{true}(f!,guess)
    result = SimpleNonlinearSolve.solve(problem,solver; solver_optargs...)
    work = get!(() -> _system_work(sys,eltype(result.u)),work_by_type,eltype(result.u))
    _system_residual!(similar(result.u),result.u,work,sys,data,U,update_states,full)
    _store_system_solution!(sys,result.u,work,U,full,addfields,raise_warn)
    solver_cache[:fcalls] = calls[]
    debug && (solver_cache[:residual_rms] = history)
    return result, solver_cache
end

function jointerize!(sys::MultiLiftingLine; kwargs...)
    foreach(s -> jointerize!(s; kwargs...), sys.surfaces)
    return nothing
end

"""Install one world-frame ground plane for all surfaces and their images."""
function set_ground!(sys::MultiLiftingLine, args...; kwargs...)
    foreach(s -> set_ground!(s,args...; kwargs...), sys.surfaces)
    return nothing
end
