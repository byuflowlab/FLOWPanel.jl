include("common.jl")
y2b_web = [0.0, 0.041, 0.082, 0.163, 0.245, 0.367, 0.510, 0.653, 0.898, 0.949]
cls_web = Dict(2.1=>[0.118,0.121,0.126,0.129,0.129,0.129,0.131,0.125,NaN,0.087],
               4.2=>[0.235,0.241,0.248,0.253,0.251,0.251,0.251,0.246,0.192,0.171],
               6.3=>[0.351,0.358,0.367,0.374,0.375,0.373,0.377,0.365,NaN,0.256],
               8.4=>[0.466,0.476,0.483,0.494,0.494,0.493,0.493,0.48,NaN,0.34])
CLexp = Dict(2.1=>0.121, 4.2=>0.238, 6.3=>0.350, 8.4=>0.456)
names = isempty(ARGS) ? ["none", "uniform", "corr0.25-g12", "corr0.25-bl90-97", "state-b", "nbr0.25"] : ARGS
ref = Dict()
open("out/linear.csv", "w") do f
println(f, "scheme,aoa,CL,CLerr,rms_exp,maxdev_outboard,maxdev_all")
for name in names
    w = build("weber", SCHEMES[name])
    for AOA in (2.1, 4.2, 6.3, 8.4)
        Uinf = w.magUinf*[cosd(AOA), 0, sind(AOA)]; Uinfs = repeat(Uinf, 1, w.ll.nelements)
        pnl.solve(w.ll, Uinfs; aoas_initial_guess=AOA, solver=pnl.optimization_solver, solver_optargs)
        dist = []; c = coefficients(w, Uinfs, Uinf; distributions=dist); d = dist[end]
        i = sortperm(d.spanposition); ys = d.spanposition[i]; cls = d.cl[i]
        name == "none" && (ref[AOA] = cls)
        interp(yy) = (k = clamp(searchsortedfirst(ys, yy), 2, length(ys)); cls[k-1] + (cls[k]-cls[k-1])*(yy-ys[k-1])/(ys[k]-ys[k-1]))
        errs = [interp(yy) - ce for (yy, ce) in zip(y2b_web, cls_web[AOA]) if !isnan(ce)]
        dev = abs.(cls .- ref[AOA]); mo = (ys .>= 0.6) .& (ys .<= 0.99)
        println(f, "$name,$AOA,$(c.CL),$(100*(c.CL-CLexp[AOA])/CLexp[AOA]),$(sqrt(sum(errs.^2)/length(errs))),$(maximum(dev[mo])),$(maximum(dev[ys .>= 0]))")
        open("out/$(get(ENV, "MESH", "default") == "default" ? "" : "cos-")loading-$name-$AOA.csv", "w") do g
            println(g, "y,cl"); for (yy, cl) in zip(ys, cls); println(g, "$yy,$cl"); end
        end
    end
end
end
