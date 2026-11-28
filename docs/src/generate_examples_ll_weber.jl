# ------------- LIFTING LINE WEBER EXAMPLE -------------------------------------

output_name = "ll-weber"
data_path = joinpath(module_path, "..", "resources", "data")




# -------- 4.2deg AOA ----------------------------------------------------------
open(joinpath(output_path, output_name*"-4p2aoa.md"), "w") do fout

    println(fout, """
    In this example we solve the aerodynamics of Weber's \$45^\\circ\$ swept-back 
    wing at an angle of attack of \$4.2^\\circ\$ using a the lifting line solver
    with a rigid wake model.
    """)

    println(fout, "# \$4.2^\\circ\$ Angle of Attack")

    println(fout, "```julia")

    input_name = "liftingline_weber.jl"
    break_flag = "COMPARISON TO EXPERIMENTAL DATA"

    open(joinpath(pnl.examples_path, input_name), "r") do fin
        for (li, l) in enumerate(eachline(fin))
            if contains(l, break_flag)
                break
            end

            if (
                    contains(l, "plotformat.jl") || contains(l, "@L_str") ||
                    contains(l, "import CSV") || contains(l, "import DataFrames") ||
                    contains(l, "save_outputs    =")
                )
                nothing
            else
                println(fout, l)
            end
        end
    end

    println(fout, "```")

    println(fout, """
    (see the complete example under
    [examples/liftingline_weber.jl](https://github.com/byuflowlab/FLOWPanel.jl/blob/master/examples/liftingline_weber.jl)
    to see how to postprocess the spanwise loading that is plotted below)

    ```@raw html
    <center>
        <br><br><b>Spanwise loading distribution</b>
        <img src="../../assets/images/ll-weber-loading.png" alt="Pic here" style="width: 100%;"/>
    </center>
    ```

    """)

    open(joinpath(data_path, "ll-weber-CLCD.md"), "r") do fin
        for l in eachline(fin)
            if contains(l, break_flag)
                break
            end

            println(fout, l)
        end
    end

    println(fout, """

    !!! details "Tip"
        You can also automatically run this example and generate these plots
        with the following command:
        ```julia
        import FLOWPanel as pnl

        include(joinpath(pnl.examples_path, "liftingline_weber.jl"))
        ```
    """
    )

end




# -------- AOA Sweep -----------------------------------------------------------
open(joinpath(output_path, output_name*"-aoasweep.md"), "w") do fout

    println(fout, "# AOA Sweep")

    println(fout, """
        \nUsing the wing defined in the previous section, we now sweep the angle
        of attack.
    """)

    println(fout, "```julia")

    input_name = "liftingline_weber.jl"
    start_flag = "AOA SWEEP"
    break_flag = "COMPARISON TO EXPERIMENTAL SWEEP"

    open(joinpath(pnl.examples_path, input_name), "r") do fin

        started = false

        for (li, l) in enumerate(eachline(fin))
            
            if contains(l, start_flag)
                started = true
            end

            if contains(l, break_flag)
                break
            end

            if (
                    !started || 
                    contains(l, "distributions = []") || 
                    contains(l, "output_distributions=distributions") ||
                    contains(l, "sweepname = run_name") ||
                    contains(l, "plots_path") || contains(l, "extraplots_path")
                )
                nothing
            else
                println(fout, l)
            end
        end

    end

    println(fout, "```")

    println(fout, """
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
    low angles of attack but it starts to deviate at the tip for ``\\alpha \\geq 6.3^\\circ``.
    This also seen in the polar curves.
    To get more accurate ``C_D`` predictions (at the trade of a less accurate 
    spanwise drag distribution), we recommend using `use_Uind_for_force = false` as follows:
    """)


    println(fout, "```julia")

    input_name = "liftingline_weber.jl"
    start_flag = "AOA SWEEP 2"
    break_flag = "# --------- Load distribution 2"

    open(joinpath(pnl.examples_path, input_name), "r") do fin

        started = false

        for (li, l) in enumerate(eachline(fin))
            
            if contains(l, start_flag)
                started = true
            end

            if contains(l, break_flag)
                break
            end

            if (
                    !started || 
                    contains(l, "distributions = []") || 
                    contains(l, "output_distributions=distributions") ||
                    contains(l, "sweepname = run_name") ||
                    contains(l, "plots_path") || contains(l, "extraplots_path")
                )
                nothing
            else
                println(fout, l)
            end
        end

    end

    println(fout, "```")


    println(fout, """
    ```@raw html
    <center>
        <br><b>Spanwise loading distribution</b>
        <img src="../../assets/images/ll-weber-sweep-loading2.png" alt="Pic here" style="width: 100%;"/>

        <br><br><b>Wing Polar</b><br>
        <img src="../../assets/images/ll-weber-sweep-CLCDCm2.png" alt="Pic here" style="width: 100%;"/>
    </center>
    ```
    """)


    println(fout, """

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
    """)


    println(fout, """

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
    | 14°–17.5° (just past ``C_{L,\\max}``) | stable | 3 unstable roots (ΔC_L ≤ 0.008) |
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
    """)



    println(fout, """
    !!! details "Tip"
        You can also automatically run this example and generate these plots
        with the following command:
        ```julia
        import FLOWPanel as pnl

        include(joinpath(pnl.examples_path, "liftingline_weber.jl"))
        
        ```
    """)
end

