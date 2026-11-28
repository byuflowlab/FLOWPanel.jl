# AOA Sweep
    
Using the wing defined in the previous section, we now sweep the angle
    of attack.

```julia
# ----------------- AOA SWEEP --------------------------------------------------

# Sequence of sweeps to run
# NOTE: To help convergence and speed it up the sweep, we recommend starting
#       each sweep at 0deg AOA since the sweep steps over points using the last
#       converged solution as the initial guess
sweep1 = [0, 2.1, 4.2, 6.3, 8.4, 10.5]      # Same AOAs than Weber's experiment
sweep2 = range(0, -50, step=-0.5)           # Sweep from 0 into deep negative stall (-50deg)
sweep3 = range(0, 50, step=0.5)             # Sweep from 0 into deep positive stall (50deg)


@time wingpolar = pnl.run_polarsweep(ll,
                            magUinf, rho, X0, cref, b;
                            aoa_sweeps = (sweep1, sweep2, sweep3),
                            solver,
                            solver_optargs,
                            align_joints_with_Uinfs, 
                            use_Uind_for_force
                        )

```
```@raw html
<span style="font-size: 0.9em; color:gray;"><i>
    The nonlinear solver converged at all 208 angles in this sweep. <br>
</i></span>
<br><br>
```
(see the complete example under
[examples/liftingline_weber.jl](https://github.com/byuflowlab/FLOWPanel.jl/blob/master/examples/liftingline_weber.jl)
to see how to postprocess the solution as plotted here below)

```@raw html
<center>
    <br><b>Spanwise loading distribution</b>
    <img src="../../assets/images/ll-weber-sweep-loading.png" alt="Pic here" style="width: 100%;"/>

    <br><br><b>Wing Polar</b><br>
    <img src="../../assets/images/ll-weber-sweep-CLCDCm.png" alt="Pic here" style="width: 100%;"/>
</center>
```

Notice that the spanwise drag distribution shows really good agreement at 
low angles of attack but it starts to deviate at the tip for ``\alpha \geq 6.3^\circ``.
This also seen in the polar curves.
To get more accurate ``C_D`` predictions (at the trade of a less accurate 
spanwise drag distribution), we recommend using `use_Uind_for_force = false` as follows:

```julia
    # ----------------- AOA SWEEP 2 ------------------------------------------------

    @time wingpolar2 = pnl.run_polarsweep(ll,
                                magUinf, rho, X0, cref, b;
                                use_Uind_for_force = false,
                                aoa_sweeps = (sweep1, sweep2, sweep3),
                                solver,
                                solver_optargs,
                                align_joints_with_Uinfs, 
                            )

```
```@raw html
<center>
    <br><b>Spanwise loading distribution</b>
    <img src="../../assets/images/ll-weber-sweep-loading2.png" alt="Pic here" style="width: 100%;"/>

    <br><br><b>Wing Polar</b><br>
    <img src="../../assets/images/ll-weber-sweep-CLCDCm2.png" alt="Pic here" style="width: 100%;"/>
</center>
```


The lifting line is regularized by default with the smooth tip blend
(`corewidth = :auto`, `glauertmodes = 12`, `tipblend = (0.90, 0.97)`),
which suppresses the spurious post-stall (grid-scale) solutions of the
lifting line while leaving the attached-flow loading essentially unchanged.
See [Spanwise Regularization](ll-regularization.md) for details and
trade-offs. Here are the polars zoomed out to post-stall:

```@raw html
<center>
    <br><br><b>Wing Polar post-stall</b><br>
    <img src="../../assets/images/ll-weber-sweep-CLCDCm-zoomout2.png" alt="Pic here" style="width: 100%;"/>
</center>
```


## Choice of Nonlinear Solver

FLOWPanel provides two preset polyalgorithms (see their docstrings) that
try a sequence of nonlinear solvers until one converges:

* `pnl.optimization_solver`: quasi-Newton (Broyden, Klement), Newton,
    trust-region, and Levenberg–Marquardt methods. Fast and compatible with
    ForwardDiff dual numbers propagated through the solve. This is the
    default of `run_liftingline` and the one to use inside optimization
    loops.
* `pnl.analysis_solver`: nonlinear least-squares methods (Gauss–Newton,
    Levenberg–Marquardt, trust region). Slower and not compatible with dual
    numbers (use ImplicitAD instead), but more robust in deep stall.

The figure and both tables below report a FLOWPanel v2.1.0 comparison of
this tutorial and the [A50K27 wing](ll-a50k27.md). That version smoothed
the projected strip width in the circulation closure. The current solver
uses the geometric width. In the v2.1.0 comparison, full ±50° sweeps took 6 s (Weber) and
15 s (A50K27) with `optimization_solver`, against 12 s and 2 min with
`analysis_solver`, which converged at 100% and 96% of the angles.
Both give the same solution in attached flow and mild stall
(C_L within 1e-11 below 13° on the Weber wing). In deep stall
(|α| ≳ 30°), `optimization_solver` often converges to other roots in
which a single element near the tip sits far from its neighbors (≈140°
apart in the effective angle of attack, at |2y/b| ≈ 0.93–1.0, where the
smooth tip blend of the regularization restores the exact kernel), which
shows up as scatter in the polars, while `analysis_solver` returns
spanwise-smooth roots. Checking the stability of each root (eigenvalues of
the residual Jacobian, which must have positive real parts for a small
perturbation to decay back to the root) along the positive-stall branch of
the Weber wing:

| AOA range | `optimization_solver` | `analysis_solver` |
| --------- | --------------------- | ----------------- |
| 0°–13° (attached) | stable | stable (same solution) |
| 14°–17.5° (just past ``C_{L,\max}``) | stable | 3 unstable roots (ΔC_L ≤ 0.008) |
| 25°–50° (deep stall) | 4 unstable roots, jumps between roots | stable and smooth |

**Force evaluation.** With `use_Uind_for_force = false`, the forces use the
velocity induced on each element by the effective horseshoes, as in the
solver. With `use_Uind_for_force = true` (default of `run_liftingline` and
used by this tutorial), the induced velocity is recomputed with `Uind!`
from the physical horseshoes, which gives a more accurate spanwise drag
distribution. Both apply the spanwise regularization. They differ little in
attached flow (up to 0.008 in C_L and 0.007 in C_D on the Weber wing below
10°; 0.002 and 0.009 on the A50K27 wing) and by up to 0.03 in deep stall,
where `false` gives somewhat higher drag on the A50K27 wing. Their
response to the deep-stall root jumps of `optimization_solver` is very
different. Roughness of the polars (largest second difference along the
sweep, |α| ≥ 25°):

| Wing | Solver | `use_Uind_for_force` | C_L | C_D | C_m |
| ---- | ------ | -------------------- | --- | --- | --- |
| Weber | `analysis_solver` | `true` | 0.003 | 0.002 | 0.004 |
| Weber | `analysis_solver` | `false` | 0.003 | 0.0003 | 0.007 |
| Weber | `optimization_solver` | `true` | 0.254 | 0.266 | 1.059 |
| Weber | `optimization_solver` | `false` | 0.072 | 0.081 | 0.319 |
| A50K27 | `analysis_solver` | `true` | 0.003 | 0.005 | 0.005 |
| A50K27 | `analysis_solver` | `false` | 0.005 | 0.003 | 0.005 |
| A50K27 | `optimization_solver` | `true` | 0.192 | 0.167 | 0.113 |
| A50K27 | `optimization_solver` | `false` | 0.026 | 0.147 | 0.199 |

The physical horseshoes respond more strongly than the effective ones to a
tip element on a far branch, so `use_Uind_for_force = true` amplifies the
scatter 3–7 times in C_L. Recommendations: use `analysis_solver` for
deep-stall polars (either force option); with `optimization_solver` past
stall, prefer `use_Uind_for_force = false`.

This tutorial uses `analysis_solver` for its deep-stall polars. To use the
faster solver, switch the `solver` line at the top of the example.

```@raw html
<center>
    <br><br><b>Nonlinear solvers compared</b><br>
    <img src="../../assets/images/ll-solvers-comparison.png" alt="Pic here" style="width: 100%;"/>
</center>
```

!!! details "Tip"
    You can also automatically run this example and generate these plots
    with the following command:
    ```julia
    import FLOWPanel as pnl

    include(joinpath(pnl.examples_path, "liftingline_weber.jl"))
    
    ```

