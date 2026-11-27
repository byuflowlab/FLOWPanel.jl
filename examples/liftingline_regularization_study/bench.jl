include("common.jl")
import Statistics: median
tm(f, n) = median([(t = time_ns(); f(); (time_ns() - t)/1e9) for _ in 1:n])
names = ["none", "uniform", "corr0.25-g12", "corr0.25-bl90-97", "state-b", "nbr0.25"]
res = Dict(n => Float64[] for n in names); jac = Dict(n => Float64[] for n in names); set = Dict(n => Float64[] for n in names)
for rep in 1:3, name in names
    w = build("weber", SCHEMES[name]); ll = w.ll
    Uinfs = repeat(w.magUinf*[cosd(16.0), 0, sind(16.0)], 1, ll.nelements)
    pnl.calc_Dinfs!(ll, Uinfs)
    pnl.solve(ll, Uinfs; aoas_initial_guess=16.0, solver=pnl.optimization_solver, solver_optargs)
    f! = pnl.generate_f_residual(ll, Uinfs, tuple; cache=Dict()); x = collect(ll.aoas); du = similar(x)
    jf = x -> (d = similar(x); f!(d, x, nothing); d); ForwardDiff.jacobian(jf, x); f!(du, x, nothing); pnl.calc_Geff!(ll)
    push!(res[name], tm(() -> f!(du, x, nothing), 3000)); push!(jac[name], tm(() -> ForwardDiff.jacobian(jf, x), 200))
    push!(set[name], tm(() -> pnl.calc_Geff!(ll), 20))
end
println("scheme,setup_ms,residual_us,jacobian_ms")
for n in names
    println("$n,$(round(1e3*minimum(set[n]), digits=2)),$(round(1e6*minimum(res[n]), digits=1)),$(round(1e3*minimum(jac[n]), digits=2))")
end
