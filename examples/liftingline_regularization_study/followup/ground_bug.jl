import FLOWPanel as pnl
using Printf
tag = ARGS[1]
b = 3.0; AR = 8; chord = b/AR
common(cw) = (; magUinf=50.0, b, nelements=40,
    chord_distribution=[0.0 chord/b; 1.0 chord/b], twist_distribution=[0.0 0.0; 1.0 0.0],
    sweep_distribution=[0.0 0.0; 1.0 0.0], dihedral_distribution=[0.0 0.0; 1.0 0.0],
    airfoil_distribution=[(0.00, "n64_1_A612-Re0p5e6-neuralfoil180-3.csv", pnl.SimpleAirfoil),
                          (1.00, "n64_1_A612-Re0p5e6-neuralfoil180-3.csv", pnl.SimpleAirfoil)],
    airfoil_path=joinpath(pnl.examples_path, "data"), deltasb=1.0, deltajoint=1.0, sigmafactor=0.0,
    corewidth=cw, solver=pnl.optimization_solver, solver_optargs=(; abstol=1e-10, maxiters=800),
    use_Uind_for_force=true, verbose=false, solver_verbose=false)
open("ground_$(tag).csv", "w") do io
  println(io, "reg,mode,h_over_c,aoa,CL,CD,ok")
  for (reg, cw) in (("none", 0.0), ("blend", :auto)), hc in (Inf, 1.0, 0.5, 0.25)
    # (a) ground parallel to the freestream at every AOA (run_liftingline sets the normal from alpha)
    for aoa in (1.0, 4.0, 8.0, 12.0)
        r = pnl.run_liftingline(; common(cw)..., alpha=aoa, ground_distance=hc*chord, cache=Dict())
        @printf(io, "%s,parallel,%g,%g,%.6f,%.6f,%s\n", reg, hc, aoa, r.CL, r.CD, r.success)
    end
    # (b) as in examples/liftingline_groundeffect.jl: ground set at alpha=1, then run_polarsweep
    r = pnl.run_liftingline(; common(cw)..., alpha=1.0, ground_distance=hc*chord, cache=Dict())
    pol = pnl.run_polarsweep(r.ll, 50.0, 1.225, r.X0, r.cref, r.bref; Aref=r.Aref,
            aoa_sweeps=[range(1.0, 12.0, step=0.5)], solver=pnl.optimization_solver, plot_sweep=false)
    for aoa in (1.0, 4.0, 8.0, 12.0)
        i = findfirst(==(aoa), pol.AOA)
        isnothing(i) ? @printf(io, "%s,sweep,%g,%g,NaN,NaN,false\n", reg, hc, aoa) :
            @printf(io, "%s,sweep,%g,%g,%.6f,%.6f,true\n", reg, hc, aoa, pol.CL[i], pol.CD[i])
    end
  end
end
println("done $tag")
