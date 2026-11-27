include("common.jl")
for wing in ("weber", "a50k27")
    a = build(wing, SCHEMES["none"]); b = build(wing, SCHEMES["core0"])
    for AOA in (4.2, 25.0)
        Uinf = a.magUinf*[cosd(AOA), 0, sind(AOA)]; Uinfs = repeat(Uinf, 1, a.ll.nelements)
        ra, _ = pnl.solve(a.ll, Uinfs; aoas_initial_guess=AOA, align_joints_with_Uinfs=a.align, solver=pnl.optimization_solver, solver_optargs)
        rb, _ = pnl.solve(b.ll, Uinfs; aoas_initial_guess=AOA, align_joints_with_Uinfs=b.align, solver=pnl.optimization_solver, solver_optargs)
        println("$wing AOA=$AOA: max|Geff_core0 - Geff_FLOWPanel| = $(maximum(abs.(a.ll.Geff .- b.ll.Geff)))  (max|Geff| = $(round(maximum(abs.(a.ll.Geff)), sigdigits=3)));  CL: $(coefficients(a, Uinfs, Uinf).CL) vs $(coefficients(b, Uinfs, Uinf).CL)")
    end
end
