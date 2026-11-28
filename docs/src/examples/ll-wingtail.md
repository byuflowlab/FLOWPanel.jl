# Coupled wing and tail

How much lift does the tail lose in the wing's downwash, and can the wing feel the tail upstream? Solve each surface in isolation, then install them together at the same incidence. Subtract the isolated lift coefficient from the installed coefficient of each surface. A coefficient uses its own surface area in both configurations.

The rectangular wing has span 2.5 m and chord 0.5 m. The horizontal tail has span 1.2 m and chord 0.2 m. Its root quarter-chord is 1.5 m aft and 0.25 m below the wing root quarter-chord. Both surfaces are untwisted and use the same RAE 101 polar at fixed Reynolds number. The freestream is 30 m/s at 4.2° incidence and zero sideslip.

A `MultiLiftingLine` combines named surfaces in a common coordinate frame. Keep a continuous lifting line, including both halves of a wing, in one child. The solver updates the circulation on every child in the same nonlinear solve. Each strip sees its own surface through its effective horseshoes and the other surfaces through their original horseshoes. The wake direction and circulation filter belong to each source surface.

`origin` sets the root position in metres and `orientation` sets the rotation from surface to world axes. The default `closure=:angle` estimates section speed from the projected freestream and inflow angle. Here `closure=:full_speed` solves an additional speed ratio using the total velocity perpendicular to each bound filament. Both closures use the same geometric strip area, chord times projected spanwise width. We use a rigid wake, disable the dragging line and use the solved effective velocity to recover forces.

```julia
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
```
## Compare the change in component lift

| Method | Wing isolated | Wing installed | Wing change | Tail isolated | Tail installed | Tail change |
|:---|---:|---:|---:|---:|---:|---:|
| FLOWPanel | 0.312847 | 0.314410 | +0.001563 | 0.329915 | 0.209281 | −0.120634 |
| MachUpX | 0.312905 | 0.314468 | +0.001563 | 0.329984 | 0.209325 | −0.120659 |
| OpenVSP 3.45.4 / VSPAERO 7.2.2 | 0.289248 | 0.291202 | +0.001954 | 0.307770 | 0.193351 | −0.114419 |

The tail loses 37% of its isolated lift in FLOWPanel. The wing gains 0.5%. The smaller upstream change checks that the tail also influences the wing in the coupled solve.

FLOWPanel and MachUpX used the same tabulated RAE 101 polar and 40 wing and 20 tail strips per semispan. In FLOWPanel, refining to 240/120 gave wing and tail increments of +0.001536 and −0.119520. VSPAERO used thin lifting surfaces built from RAE 101 geometry, a fixed wake and its own inviscid section model, with 80 wing and 40 tail panels per semispan and 24 chordwise panels. The VSPAERO entries are surface-integrated pressure lift in wind axes from named component groups, normalized by the corresponding component area. The VSPAERO reference uses a multipole far-distance criterion of 30 and a forward GMRES tolerance factor of 0.01. On its 40/20 mesh with 16 chordwise panels and the same settings it gave increments of +0.001925 and −0.113791. With the solver defaults, the 80/40 mesh gave +0.001880 and −0.110142. These are three numerical predictions for the same geometry. Absolute lift also depends on the sectional model. [MachUpX](https://github.com/usuaero/MachUpX/tree/9935476) · [OpenVSP](https://openvsp.org/)

With the default angle closure, the 240/120 mesh gave wing and tail increments of +0.001550 and −0.119562. Scaling all lengths by five at fixed polar changed the installed tail lift coefficient (0.206624) by less than 2 × 10⁻¹⁵.

For aircraft coefficients the example uses a single reference area of 1.25 m², a reference chord of 0.5 m and the wing root quarter-chord as the moment center. It gives aircraft lift coefficient 0.354591 and pitching-moment coefficient −0.116617. FLOWPanel normalizes roll and yaw moments with the reference chord as well. Multiply their coefficients by `cref/bref` for a span-based comparison.

`get_body(aircraft, "tail")` gives the child holding the solved circulation and angle distribution. Read coupled results before solving a child separately. `Uind!` evaluates the summed induced velocity at points in space and `save` writes the surfaces in their installed positions. `run_polarsweep` returns per-surface strip indices in `surface_ranges`. When differentiating with respect to geometry, construct each child with the promoted numeric type.
