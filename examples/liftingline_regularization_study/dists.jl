include("common.jl")
wing, name = ARGS[1], ARGS[2]
w = build(wing, SCHEMES[name]); ll = w.ll
# Attenuation of the sawtooth mode by the filter (interior elements)
if SCHEMES[name].kind != :none
    F = filter_matrix(ll, 0.25*w.chord; mode=get(SCHEMES[name], :mode, :normalize))
    v = [(-1.0)^k for k in 1:ll.nelements]; m = 10:ll.nelements-10
    println("$name sawtooth attenuation |F v|/|v| (interior) = $(round(sqrt(sum((F*v)[m].^2)/sum(v[m].^2)), sigdigits=3))")
end
function main()
    cache = Dict(); last = nothing
    for AOA in 0:0.5:40.0
        Uinf = w.magUinf*[cosd(AOA), 0, sind(AOA)]; Uinfs = repeat(Uinf, 1, ll.nelements)
        res, cache = pnl.solve(ll, Uinfs; aoas_initial_guess = isnothing(last) ? AOA : last,
                               align_joints_with_Uinfs=w.align, solver=pnl.optimization_solver, solver_optargs, solver_cache=cache)
        pnl.SimpleNonlinearSolve.SciMLBase.successful_retcode(res) && (last = deepcopy(ll.aoas))
        if AOA in (16.0, 20.0, 30.0, 40.0)
            dist = []; c = coefficients(w, Uinfs, Uinf; distributions=dist); d = dist[end]
            i = sortperm(d.spanposition); y = d.spanposition[i]; a = ll.aoas[i]
            m = (y .> 0) .& (y .< 0.995); ao = a[m]; saw = sqrt(sum(diff(diff(ao)).^2)/(length(ao)-2))
            open("out/$(get(ENV, "MESH", "default") == "default" ? "" : "cos-")dist-$wing-$name-$(Int(AOA)).csv", "w") do f
                println(f, "y,alpha,cl"); for k in eachindex(y); println(f, "$(y[k]),$(a[k]),$(d.cl[i][k])"); end
            end
            println("$wing $name AOA=$AOA CL=$(round(c.CL, digits=4)) sawtooth(rms 2nd diff)=$(round(saw, sigdigits=3)) deg")
        end
    end
end
main()
