import FLOWPanel as pnl
import ForwardDiff as FD
import LinearAlgebra: eigvals
using Printf
function sweep(solver, aoas)
    cache = Dict(); guess = 0.0; res = []
    for aoa in aoas
        t = @elapsed out = pnl.run_liftingline(; alpha=aoa, solver, solver_optargs=(; abstol=1e-9, maxiters=800),
                        aoas_initial_guess=guess, verbose=false, solver_verbose=false, cache)
        ll = cache["ll"][Float64]; Uinfs = cache["Uinfs"][Float64]
        f! = pnl.generate_f_residual(ll, Uinfs, tuple)
        J = FD.jacobian((r, u) -> f!(r, u, nothing), zeros(ll.nelements), copy(ll.aoas))
        lmin = minimum(real.(eigvals(J)))
        push!(res, (aoa, out.CL, out.CD, out.success, lmin, t, maximum(abs.(diff(ll.aoas)))))
        guess = out.success ? copy(ll.aoas) : aoa
    end
    return res
end
aoas = 0:0.5:50
ra = sweep(pnl.analysis_solver, aoas); ro = sweep(pnl.optimization_solver, aoas)
@printf("%5s | %8s %8s %9s %6s %6s | %8s %8s %9s %6s %6s\n", "aoa", "CL_an", "CD_an", "minReλ", "maxΔα", "t", "CL_opt", "CD_opt", "minReλ", "maxΔα", "t")
for (a, o) in zip(ra, ro)
    a[1] >= 25 || continue
    @printf("%5.1f | %8.4f %8.4f %9.3f %6.1f %6.2f | %8.4f %8.4f %9.3f %6.1f %6.2f %s%s\n", a[1], a[2], a[3], a[5], a[7], a[6], o[2], o[3], o[5], o[7], o[6], a[4] ? "" : " an-FAIL", o[4] ? "" : " opt-FAIL")
end
@printf("total time: analysis %.1f s, optimization %.1f s\n", sum(x[6] for x in ra), sum(x[6] for x in ro))
@printf("unstable roots (minReλ<0) over 0..50: analysis %d, optimization %d\n", count(x->x[5]<0, ra), count(x->x[5]<0, ro))
