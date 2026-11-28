import FLOWPanel as pnl
using Printf
b = 98*0.0254; magUinf = 49.7; rho = 1.225; cref = 0.2*b
ll = pnl.LiftingLine{Float64}([(0.0, "rae101-Re1p7e6-smooth180-2.csv", pnl.SimpleAirfoil), (1.0, "rae101-Re1p7e6-smooth180-2.csv", pnl.SimpleAirfoil)];
    b, chord_distribution=[0.0 0.2; 1.0 0.2], twist_distribution=[0.0 0.0; 1.0 0.0], sweep_distribution=[0.0 45.0; 1.0 45.0],
    dihedral_distribution=[0.0 0.0; 1.0 0.0], spanaxis_distribution=[0.0 0.25; 1.0 0.25], discretization=[(1.0, 40, 1/10, false)],
    symmetric=true, deltasb=1.0, deltajoint=1.0, sigmafactor=0.0, sigmaexponent=4.0,
    element_optargs=(; path=joinpath(pnl.examples_path, "data"), plot_polars=false, extrapolatepolar=false, verbose=false))
n = ll.nelements; cache = Dict(); last = nothing
eta = [ (ll.midpoints[2, i]) / (b/2) for i in 1:n ]
function CLwith(mode, Uinfs, Uinf)
    if mode == :self
        ll.Us .= Uinfs; pnl.selfUind!(ll, ll.Us)
    else
        ll.Us .= Uinfs; pnl.Uind!(ll, ll.midpoints, ll.Us; regularize = mode == :uind_reg)
    end
    pnl.calc_UΛs!(ll, ll.Us); pnl.calcfield_cl(ll); pnl.calcfield_cd(ll); pnl.calcfield_cm(ll)
    pnl.calcfield_F(ll, rho)
    L = pnl.calcfield_LDS(ll, pnl.cross(pnl.direction(; alpha=atand(Uinf[3], Uinf[1])), [0,1,0]), pnl.direction(; alpha=atand(Uinf[3], Uinf[1])), [0,1,0])
    return L[1]/(0.5*rho*magUinf^2*cref*b)
end
@printf("%5s %6s %9s | %8s %8s %8s\n", "aoa", "maxΔα", "η(jump)", "selfUind", "Uind reg", "Uind exact")
for AOA in 0:0.5:50
    Uinf = magUinf*[cosd(AOA), 0, sind(AOA)]; Uinfs = repeat(Uinf, 1, n)
    res, _ = pnl.solve(ll, Uinfs; aoas_initial_guess=isnothing(last) ? AOA : last, solver=pnl.optimization_solver,
                           solver_optargs=(; abstol=1e-9, maxiters=800), solver_cache=cache)
    global last = copy(ll.aoas)
    AOA >= 38 || continue
    d = abs.(diff(ll.aoas)); j = argmax(d)
    @printf("%5.1f %6.1f %9.3f | %8.4f %8.4f %8.4f\n", AOA, d[j], eta[j], CLwith(:self, Uinfs, Uinf), CLwith(:uind_reg, Uinfs, Uinf), CLwith(:uind_exact, Uinfs, Uinf))
end
