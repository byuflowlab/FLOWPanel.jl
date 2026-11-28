import FLOWPanel as pnl
using Printf, CSV, DataFrames
b = 98*0.0254; magUinf = 49.7; rho = 1.225; cref = 0.2*b
study = CSV.read(ARGS[1], DataFrame)
function run(solver)
    ll = pnl.LiftingLine{Float64}([(0.0, "rae101-Re1p7e6-smooth180-2.csv", pnl.SimpleAirfoil), (1.0, "rae101-Re1p7e6-smooth180-2.csv", pnl.SimpleAirfoil)];
        b, chord_distribution=[0.0 0.2; 1.0 0.2], twist_distribution=[0.0 0.0; 1.0 0.0], sweep_distribution=[0.0 45.0; 1.0 45.0],
        dihedral_distribution=[0.0 0.0; 1.0 0.0], spanaxis_distribution=[0.0 0.25; 1.0 0.25], discretization=[(1.0, 40, 1/10, false)],
        symmetric=true, deltasb=1.0, deltajoint=1.0, sigmafactor=0.0, sigmaexponent=4.0,
        element_optargs=(; path=joinpath(pnl.examples_path, "data"), plot_polars=false, extrapolatepolar=false, verbose=false))
    rows = []; cache = Dict(); last = nothing; lastok = 0
    for AOA in 0:0.5:50
        Uinf = magUinf*[cosd(AOA), 0, sind(AOA)]; Uinfs = repeat(Uinf, 1, ll.nelements)
        guess = !isnothing(last) && lastok <= 3 ? last : AOA
        res, cache = pnl.solve(ll, Uinfs; aoas_initial_guess=guess, solver, solver_optargs=(; abstol=1e-9, maxiters=800), solver_cache=cache)
        ok = pnl.SimpleNonlinearSolve.SciMLBase.successful_retcode(res)
        cf = pnl.calc_forcemoment_coefficients(ll, Uinfs, Uinf, rho, cref, b; use_Uind_for_force=false).CL
        ct = pnl.calc_forcemoment_coefficients(ll, Uinfs, Uinf, rho, cref, b; use_Uind_for_force=true).CL
        push!(rows, (AOA, ok, cf, ct, maximum(abs.(diff(ll.aoas)))))
        if ok; last = copy(ll.aoas); lastok = 0; else; lastok += 1; end
    end
    return rows
end
ro = run(pnl.optimization_solver); ra = run(pnl.analysis_solver)
@printf("%5s | %7s | %-28s | %-28s\n", "aoa", "study", "optimization: CL(false) CL(true) maxΔα", "analysis: CL(false) CL(true) maxΔα")
for (o, a) in zip(ro, ra)
    o[1] >= 28 || continue
    i = findfirst(==(o[1]), study.aoa)
    @printf("%5.1f | %7.4f | %7.4f %7.4f %6.1f %s | %7.4f %7.4f %6.1f %s\n", o[1], study.CL[i], o[3], o[4], o[5], o[2] ? " " : "F", a[3], a[4], a[5], a[2] ? " " : "F")
end
rough(v) = maximum(abs.(diff(diff(v))))
sel(r) = [x for x in r if x[1] >= 25]
@printf("roughness (max |2nd diff| of CL, 25..50): study %.4f | opt false %.4f true %.4f | an false %.4f true %.4f\n",
    rough(study.CL[study.aoa .>= 25]), rough([x[3] for x in sel(ro)]), rough([x[4] for x in sel(ro)]), rough([x[3] for x in sel(ra)]), rough([x[4] for x in sel(ra)]))
