import FLOWPanel as pnl
using Printf
for (lbl, cw) in (("no reg", 0.0), ("smooth blend", :auto))
  for aoa in (4.2, 20.0, 40.0)
    for (sf, U) in ((0.0, 49.7), (-1.0, 12.4), (-1.0, 24.85), (-1.0, 49.7), (-1.0, 99.4))
        out = pnl.run_liftingline(; alpha=aoa, magUinf=U, sigmafactor=sf, sigmaexponent=4.0,
                    corewidth=cw, solver=pnl.optimization_solver,
                    solver_optargs=(; abstol=1e-9, maxiters=800), verbose=false, solver_verbose=false, cache=Dict())
        @printf("%-13s aoa=%5.1f sigmafactor=%4.1f U=%6.2f  CL=%7.4f CD=%7.4f ok=%s\n", lbl, aoa, sf, U, out.CL, out.CD, out.success)
    end
  end
end
