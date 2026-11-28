# Mutual induction between a rectangular wing and a horizontal tail.
import FLOWPanel as pnl
using Printf

polar = "rae101-Re1p7e6-smooth180-2.csv"
airfoils = [(eta, polar, pnl.SimpleAirfoil) for eta in (0.0, 1.0)]

function rectangular_surface(airfoils, span, chord, strips, origin)
    return pnl.LiftingLine(airfoils; b=span, origin,
        chord_distribution=[0.0 chord/span; 1.0 chord/span],
        discretization=[(1.0, strips, 1.0, false)],
        deltajoint=0.75, sigmafactor=0.0, plot_discretization=false,
        element_optargs=(; path=joinpath(pnl.examples_path, "data"),
                           extrapolatepolar=false, plot_polars=false, verbose=false))
end

wing = rectangular_surface(airfoils, 2.5, 0.5, 40, [0.0, 0.0, 0.0])
tail = rectangular_surface(airfoils, 1.2, 0.2, 20, [1.5, 0.0, -0.25])
aircraft = pnl.MultiLiftingLine([wing, tail], ["wing", "tail"])

# Use the same polar, closure, solver, inflow and force convention in all three solves.
function solve_loads(body, velocity, rho)
    U = repeat(velocity, 1, body.nelements)
    result, _ = pnl.solve(body, U; closure=:full_speed, solver=pnl.optimization_solver,
                           aoas_initial_guess=4.2, solver_optargs=(; abstol=1e-12))
    @assert pnl.SimpleNonlinearSolve.SciMLBase.successful_retcode(result)
    return pnl.calc_forcesmoments(body, U, velocity, rho;
                                  X0=zeros(3), use_Uind_for_force=false)
end

rho = 1.225
Uinf = 30 * pnl.direction(alpha=4.2)
q = 0.5 * rho * pnl.dot(Uinf, Uinf)
wing_area, tail_area = 2.5 * 0.5, 1.2 * 0.2
lift_coefficient(load, q, area) = pnl.dot(load.lift, load.Lhat) / (q * area)

# Capture both isolated values before the aircraft solve updates the children.
wing_isolated = lift_coefficient(solve_loads(wing, Uinf, rho), q, wing_area)
tail_isolated = lift_coefficient(solve_loads(tail, Uinf, rho), q, tail_area)
loads = solve_loads(aircraft, Uinf, rho)
wing_installed = lift_coefficient(loads.surfaces["wing"], q, wing_area)
tail_installed = lift_coefficient(loads.surfaces["tail"], q, tail_area)

@printf("%-8s %11s %11s %11s\n", "Surface", "Isolated CL", "Installed CL", "Change")
@printf("%-8s %11.6f %11.6f %+11.6f\n", "Wing", wing_isolated, wing_installed, wing_installed - wing_isolated)
@printf("%-8s %11.6f %11.6f %+11.6f\n", "Tail", tail_isolated, tail_installed, tail_installed - tail_isolated)

# Aircraft moments use the wing root quarter-chord, wing area and wing chord.
U = repeat(Uinf, 1, aircraft.nelements)
coeffs = pnl.calc_forcemoment_coefficients(aircraft, U, Uinf, rho, 0.5, 2.5;
                                           Aref=wing_area, forcesmoments=loads)
@printf("Aircraft CL = %.6f, Cm = %.6f\n", coeffs.CL, coeffs.Cm)
