import FLOWPanel as pnl
import ForwardDiff as FD
b = 98*0.0254
chord2 = [0.0 0.25; 1.0 0.125]
optargs = (; alpha=4.2, verbose=false, solver_verbose=false, solver=pnl.optimization_solver,
             solver_optargs=(; abstol=1e-12, maxiters=800))
cache_morph = Dict()
out1 = pnl.run_liftingline(; optargs..., cache=cache_morph)
cw1 = cache_morph["ll"][Float64].corewidth[]
out_morph = pnl.run_liftingline(; optargs..., chord_distribution=chord2, cache=cache_morph)
cache_fresh = Dict()
out_fresh = pnl.run_liftingline(; optargs..., chord_distribution=chord2, cache=cache_fresh)
llm = cache_morph["ll"][Float64]; llf = cache_fresh["ll"][Float64]
println("corewidth first=$(cw1) (0.05b=$(0.05b)) morphed=$(llm.corewidth[]) fresh=$(llf.corewidth[])")
println("Geff diff = ", maximum(abs.(llm.Geff - llf.Geff)), "  Freg diff = ", maximum(abs.(llm.Freg - llf.Freg)))
println("CL morph=$(out_morph.CL) fresh=$(out_fresh.CL) diff=$(out_morph.CL - out_fresh.CL)")
display(llm)
# Derivative of CL w.r.t. a chord scale now includes the core size dependence: AD vs FD
f(s) = pnl.run_liftingline(; optargs..., chord_distribution=[0.0 0.2*s; 1.0 0.2*s], cache=Dict()).CL
h = 1e-5
println("\ndCL/ds AD=$(FD.derivative(f, 1.0))  FD=$((f(1+h)-f(1-h))/(2h))")
