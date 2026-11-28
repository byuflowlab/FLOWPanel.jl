#=##############################################################################
# DESCRIPTION
    Unit tests of lifting line solver
=###############################################################################

using Test
import Printf: @printf
import FLOWPanel as pnl
import FLOWPanel: mean, norm, dot, cross

import ForwardDiff
import ForwardDiff: Dual, Partials, value, partials

try
    verbose
catch
    global verbose = true
end
v_lvl = 0


@testset verbose=verbose "Lifting Line Solver Tests" begin

    @testset "Signed load coefficients and span derivatives" begin
        chord, rho, speed = 0.5, 1.225, 30.0
        q = rho * speed^2 / 2
        section = (1, alpha -> 0.1*alpha, zero, zero, alpha -> 0.1*alpha, 0.0)
        foils = [(eta, section, pnl.FunctionalAirfoil) for eta in (0.0, 1.0)]
        function rectangular_wing(b; sweep=0.0)
            return pnl.LiftingLine{typeof(b)}(foils; b,
                chord_distribution=[0.0 chord/b; 1.0 chord/b],
                sweep_distribution=[0.0 sweep; 1.0 sweep],
                discretization=[(1.0, 4, 1.0, false)], sigmafactor=0.0, corewidth=0.0,
                plot_discretization=false,
                element_optargs=(; extrapolatepolar=false, plot_polars=false, verbose=false))
        end

        b = 2.5
        wing = rectangular_wing(b)
        D, S, L = [1.,0.,0.], [0.,1.,0.], [0.,0.,1.]
        U = repeat(speed*D, 1, wing.nelements)
        solution, _ = pnl.solve(wing, U; aoas_initial_guess=0.0)
        @test pnl.SimpleNonlinearSolve.SciMLBase.successful_retcode(solution)
        unloaded = pnl.calc_forcemoment_coefficients(wing, U, speed*D, rho, chord, b)
        @test all(iszero, (unloaded.CL, unloaded.CD, unloaded.CY, unloaded.Cl,
                          unloaded.Cm, unloaded.Cn, unloaded.CLaero, unloaded.CDi, unloaded.CYaero))
        function signed_coefficients(load)
            fm = (; X0=zeros(3), Dhat=D, Shat=S, Lhat=L, lhat=D, mhat=S, nhat=L,
                lift=load*L, drag=load*D, side=load*S, liftaero=load*L,
                dragi=load*D, sideaero=load*S, roll=load*D, pitch=load*S, yaw=load*L)
            c = pnl.calc_forcemoment_coefficients(wing, U, speed*D, rho, chord, b; forcesmoments=fm)
            return [c.CL, c.CD, c.CY, c.CLaero, c.CDi, c.CYaero, c.Cl, c.Cm, c.Cn]
        end
        slopes = [ones(6); fill(1/chord, 3)] / (q*b*chord)
        @test all(iszero, signed_coefficients(0.0))
        for load in (-1.0, 1.0)
            @test signed_coefficients(load) ≈ load*slopes
        end
        h = 1e-5
        @test ForwardDiff.derivative(signed_coefficients, 0.0) ≈ slopes
        @test imag.(signed_coefficients(1e-20im))/1e-20 ≈ slopes
        @test (signed_coefficients(h)-signed_coefficients(-h))/(2h) ≈ slopes

        # Prescribed loads isolate the strip quadrature from the nonlinear solver.
        cl, cm = 0.4, -0.06
        function strip_loads(b)
            ll = rectangular_wing(b)
            ll.Us[1,:] .= speed
            F = zero(ll.Us)
            M = zeros(eltype(F), 3)
            pnl.calcfield_F!(F, ll, fill(cl,ll.nelements), zero(ll.aoas), rho; addfield=false)
            pnl.calcfield_Mtot!(M, ll, zeros(3), ll.midpoints, zero(F), fill(cm,ll.nelements),
                                ll.chords, rho; addfield=false)
            # Distribute a prescribed 1 N per strip to test the inverse width independently.
            f = pnl.calcfield_f!(zero(F), ll, ones(size(F)); addfield=false)
            return [sum(view(F,3,:)), M[2], f[3,1]]
        end
        exact = [q*chord*cl, q*chord^2*cm, -wing.nelements/b^2]
        @test ForwardDiff.derivative(strip_loads, b) ≈ exact
        @test imag.(strip_loads(complex(b,1e-20)))/1e-20 ≈ exact
        @test (strip_loads(b+h)-strip_loads(b-h))/(2h) ≈ exact

        # A fixed tip setback changes the unit filament's projection as span varies.
        effective_nodes(b) = rectangular_wing(b; sweep=atand(0.6/b)).effective_horseshoes
        dnodes = ForwardDiff.derivative(effective_nodes, b)
        @test imag.(effective_nodes(complex(b,1e-20)))/1e-20 ≈ dnodes
        @test (effective_nodes(b+h)-effective_nodes(b-h))/(2h) ≈ dnodes
    end

    @testset "Swept wing validation" begin

        # --------------- SWEPT WING TESTS -----------------------------------------
        if verbose
            println("\n"*"\t"^(v_lvl)*"Swept-wing test of lifting line")
        end

        CLexp = 0.238
        CDexp = 0.005

        CLvsp = 2.572866962740000263e-01
        CDvsp = 3.355815780000000192e-03
        Cmvsp = -3.758078951200000128e-01

        airfoil_path  = joinpath(pnl.examples_path, "data")


        # ----------------- SIMULATION PARAMETERS --------------------------------------
        AOA             = 4.2                           # (deg) angle of attack
        magUinf         = 49.7                          # (m/s) freestream velocity
        Uinf            = magUinf*[cosd(AOA), 0, sind(AOA)] # Freestream

        rho             = 1.225                         # (kg/m^3) air density

        # ------------------ INPUT PARAMETERS ----------------------------------

        # High-level parameters
        b               = 98*0.0254                     # (m) wing span

        # Discretization parameters
        nelements       = 40                            # Number of stripwise elements per semi-span
        discretization  = [                             # Multi-discretization of wing (seg length, ndivs, expansion, central)
                            (1.00,  nelements, 1/10, false),
                        ]
        symmetric       = true                          # Whether the wing is symmetric

        # Chord distribution (nondim y-position, nondim chord)
        chord_distribution = [
        #   2*y/b   c/b
            0.0     0.2
            1.0     0.2
        ]

        # Twist distribution (nondim y-position, twist)
        twist_distribution = [
        #   2*y/b   twist (deg)
            0.0     0.0
            1.0     0.0
        ]

        # Sweep distribution (nondim y-position, sweep)
        sweep_distribution = [
        #   2*y/b   sweep (deg)
            0.0     45.0
            1.0     45.0
        ]

        # Dihedral distribution (nondim y-position, dihedral)
        dihedral_distribution = [
        #   2*y/b   sweep (deg)
            0.0     0.0
            1.0     0.0
        ]

        # Span-axis distribution: chordwise point about which the wing is twisted, swept, and dihedralized (nondim y-position, nondim chord-position)
        spanaxis_distribution = [
        #   2*y/b   x/c
            0.0     0.25
            1.0     0.25
        ]

        # Airfoil contour distribution (nondim y-position, polar, airfoil type)
        airfoil_distribution = [
        #    2*y/b  polar file            airfoil type
            (0.00, "rae101-Re1p7e6.csv",     pnl.SimpleAirfoil),
            (1.00, "rae101-Re1p7e6.csv",     pnl.SimpleAirfoil)
        ]

        # ------------------ SOLVER PARAMETERS -------------------------------------
        deltasb         = 1.0                           # Blending distance, deltasb = 2*dy/b

        # deltajoint    = 0.15                          # Joint distance, deltajoint = dx/c
        deltajoint      = 1.0
                                                        # Nonlinear solver
        solver          = pnl.analysis_solver
        solver_optargs  = (; abstol = 1e-9)

        Dhat            = Uinf/norm(Uinf)               # Drag direction
        Shat            = [0, 1, 0]                     # Span direction
        Lhat            = cross(Dhat, Shat)             # Lift direction

        X0              = [-0.25 * chord_distribution[1, 2]*b, 0, 0] # Center about which to calculate moments
        lhat            = Dhat                          # Rolling direction
        mhat            = Shat                          # Pitching direction
        nhat            = Lhat                          # Yawing direction

        cref            = mean(chord_distribution[:, 2]*b) # Reference chord
        nondim          = 0.5*rho*magUinf^2*b*cref      # Normalization factor


        # ------------------ GENERATE LIFTING LINE ---------------------------------
        ll = pnl.LiftingLine(
                                        airfoil_distribution; 
                                        b, chord_distribution, twist_distribution,
                                        sweep_distribution, dihedral_distribution,
                                        spanaxis_distribution,
                                        discretization,
                                        symmetric,
                                        deltasb, deltajoint,
                                        plot_discretization = false,
                                        element_optargs = (; 
                                            path = airfoil_path, 
                                            plot_polars = false,
                                            verbose = false
                                            )
                                        )

        # Test unit vectors
        @testset "Unit vectors" begin
            for unit in (ll.tangents, ll.spans, ll.normals,
                            ll.swepttangents, ll.lines, ll.sweptnormals)

                @test maximum(abs.(norm.(eachcol(unit)) .- 1)) <= eps(10.0)

            end
        end


        # Test sweep calculation
        @testset "Sweep calculation" begin
            @test abs(-pnl.calc_sweep(ll, 1) - sweep_distribution[1, 2]) < 1e-6
            @test abs(pnl.calc_sweep(ll, ll.nelements) - sweep_distribution[end, 2]) < 1e-6
        end


        # Unregularized lifting line (exact kernel) for the checks below
        ll0 = pnl.LiftingLine(
                                        airfoil_distribution; 
                                        b, chord_distribution, twist_distribution,
                                        sweep_distribution, dihedral_distribution,
                                        spanaxis_distribution,
                                        discretization,
                                        symmetric,
                                        deltasb, deltajoint,
                                        corewidth = 0,
                                        plot_discretization = false,
                                        element_optargs = (; 
                                            path = airfoil_path, 
                                            plot_polars = false,
                                            verbose = false
                                            )
                                        )

        # Test precomputation of velocity geometric matrix
        ll0.Gammas .= 1.0

        Us_lazy = repeat(Uinf, 1, ll0.nelements)
        pnl.selfUind!(ll0, Us_lazy; precomputed=false)

        Us_precomputed = repeat(Uinf, 1, ll0.nelements)
        pnl.selfUind!(ll0, Us_precomputed; precomputed=true)

        @testset "G matrix precomp" begin
            @test maximum(abs.(Us_lazy - Us_precomputed)) <= eps(5e2)

            # Regularized lifting line: `Uind!` (lazy evaluation over the
            # effective horseshoes) must apply the same regularized operator
            # as the precomputed `Geff`. A spanwise-jagged circulation
            # exercises the cored (grid-scale) part.
            Gammas_test = [1 + 0.5*(-1)^ei + 0.1*ei for ei in 1:ll.nelements]
            Us_lazy_reg = repeat(Uinf, 1, ll.nelements)
            pnl.selfUind!(ll, Gammas_test, Us_lazy_reg; precomputed=false)
            Us_precomputed_reg = repeat(Uinf, 1, ll.nelements)
            pnl.selfUind!(ll, Gammas_test, Us_precomputed_reg; precomputed=true)
            @test maximum(abs.(Us_lazy_reg - Us_precomputed_reg)) <= 1e-10*maximum(abs.(Us_precomputed_reg))

            # ... and differs from the exact kernel for such a circulation
            Us_lazy_exact = repeat(Uinf, 1, ll.nelements)
            pnl.selfUind!(ll, Gammas_test, Us_lazy_exact; precomputed=false, regularize=false)
            @test maximum(abs.(Us_lazy_exact - Us_lazy_reg)) > 1e-3*maximum(abs.(Us_precomputed_reg))
        end

        # Test spanwise regularization
        @testset "Spanwise regularization" begin

            # Regularized kernel with zero core size reproduces the exact kernel
            Gcore0 = zeros(size(ll0.Geff))
            pnl.calc_Geff_core!(Gcore0, ll0.effective_horseshoes, ll0.Dinfs, ll0.midpoints,
                                ll0.swepttangents, ll0.lines, ll0.sweptnormals, ll0.nelements, 0.0)
            @test maximum(abs.(Gcore0 - ll0.Geff)) <= 1e-6*maximum(abs.(ll0.Geff))

            # Default is the smooth tip blend
            @test ll.corewidth[] > 0 && ll.glauertmodes == 12 && ll.tipblend == (0.90, 0.97)

            # Glauert projection reproduces an elliptic loading and removes the
            # grid-scale (spanwise-alternating) mode
            F = similar(ll.Freg)
            pnl.calc_Freg!(F, ll.horseshoes, ll.nelements, ll.glauertmodes, nothing)
            ds = [norm(ll.horseshoes[:, 3, j] - ll.horseshoes[:, 2, j]) for j in 1:ll.nelements]
            eta = 2*(cumsum(ds) - ds/2)/sum(ds) .- 1
            Gamma_elliptic = sqrt.(1 .- eta.^2)
            @test maximum(abs.(F*Gamma_elliptic - Gamma_elliptic)) <= 1e-10
            sawtooth = [(-1.0)^j for j in 1:ll.nelements]
            @test maximum(abs.(F*sawtooth)) <= 0.05

            # The tip blend restores the exact treatment of the tip elements
            @test abs(ll.Freg[1, 1] - 1) <= 1e-12 && abs(ll.Freg[end, end] - 1) <= 1e-12

            # `corewidth = :auto` follows the geometry: morphing a cached wing
            # into a new chord distribution (as `run_liftingline` does inside
            # an optimization) must match a wing built at that geometry
            morph_optargs = (; alpha=4.2, verbose=false, solver_verbose=false,
                                solver=pnl.optimization_solver,
                                solver_optargs=(; abstol=1e-12, maxiters=800))
            chord2 = [0.0 0.25; 1.0 0.125]

            cache_morph = Dict()
            pnl.run_liftingline(; morph_optargs..., cache=cache_morph)
            corewidth1 = cache_morph["ll"][Float64].corewidth[]
            out_morph = pnl.run_liftingline(; morph_optargs..., chord_distribution=chord2, cache=cache_morph)

            cache_fresh = Dict()
            out_fresh = pnl.run_liftingline(; morph_optargs..., chord_distribution=chord2, cache=cache_fresh)

            ll_morph = cache_morph["ll"][Float64]
            ll_fresh = cache_fresh["ll"][Float64]

            @test abs(ll_morph.corewidth[] - corewidth1) > 1e-3*corewidth1
            @test abs(ll_morph.corewidth[] - ll_fresh.corewidth[]) <= 1e-12*ll_fresh.corewidth[]
            @test maximum(abs.(ll_morph.Geff - ll_fresh.Geff)) <= 1e-12*maximum(abs.(ll_fresh.Geff))
            @test abs(out_morph.CL - out_fresh.CL) <= 1e-10
        end


        # ------------------ CALL LINEAR SOLVER ------------------------------------

        # First run for JIT compilation (so the later run will be faster after 
        # compilation)
        pnl.solve_linear(ll, Uinf)

        # Timed run
        t_linear = @elapsed pnl.solve_linear(ll, Uinf)


        # ------------------ POSTPROCESS LINEAR SOLUTION ---------------------------
        # Force per stripwise element using Kutta-Joukowski theorem
        Fkj = pnl.calcfield_Fkj(ll, rho; fieldname="Fkj")

        # Integrated force
        Ftot = pnl.calcfield_Ftot(ll; F_fieldname="Fkj")

        # Decompose integrated force into lift and drag
        LDS = pnl.calcfield_LDS(ll, Lhat, Dhat, Shat; F_fieldname="Fkj")

        L = LDS[:, 1]
        D = LDS[:, 2]

        # # Loading distribution (force per unit span) using Kutta-Joukowski theorem
        # fs = pnl.calcfield_fkj(ll, rho)

        # lds = pnl.decompose(fs, Lhat, Dhat)

        # l = lds[1, :]
        # d = lds[2, :]
        
        # Integrated moment
        Mtot = pnl.calcfield_Mtot(ll, X0, rho; F_fieldname="Fkj", cm_fieldname=nothing)
        
        # Moment decomposed into axes
        lmn = pnl.calcfield_lmn(ll, lhat, mhat, nhat)
        roll, pitch, yaw = collect(eachcol(lmn))

        # Force coefficients
        CL_linear = sign(dot(L, Lhat)) * norm(L) / nondim
        CD_linear = sign(dot(D, Dhat)) * norm(D) / nondim

        # cl = l / (nondim/b)
        # cd = d / (nondim/b)

        # Cl = sign(dot(roll, lhat)) * norm(roll) / (nondim*cref)
        Cm_linear = sign(dot(pitch, mhat)) * norm(pitch) / (nondim*cref)
        # Cn = sign(dot(yaw, nhat)) * norm(yaw) / (nondim*cref)

        # Error
        err_CL_linear = abs(CL_linear-CLexp)/CLexp
        err_CD_linear = abs(CD_linear-CDexp)/CDexp
        err_Cm_linear = abs(Cm_linear-Cmvsp)/abs(Cmvsp)

        # ------------------ CALL NONLINEAR SOLVER ---------------------------------
        Uinfs = repeat(Uinf, 1, ll.nelements)

        # First run for JIT compilation (so the later run will be faster after 
        # compilation)
        pnl.solve(ll, Uinfs; solver, solver_optargs)

        # Timed run
        t_nonlinear = @elapsed begin 
            result, solver_cache = pnl.solve(ll, Uinfs; solver, solver_optargs)
        end

        # Check solver success
        # pnl.SimpleNonlinearSolve.SciMLBase.successful_retcode(result)

        # ------------------ POSTPROCESSING NONLINEAR SOLUTION ---------------------

        # Calculate force and moment coefficients
        calcs = pnl.calc_forcemoment_coefficients(ll, Uinfs, Uinf, 
                                                    rho, cref, b;
                                                    X0)
                                                    
        # Unpack calculations
        (; CD, CY, CL) = calcs
        (; Cl, Cm, Cn) = calcs
        (; Dhat, Shat, Lhat) = calcs
        (; lhat, mhat, nhat) = calcs
        (; q, Aref, bref, cref) = calcs


        # Coefficients
        CL_nonlinear = CL
        CD_nonlinear = CD
        Cm_nonlinear = Cm

        # Error
        err_CL_nonlinear = abs(CL_nonlinear-CLexp)/CLexp
        err_CD_nonlinear = abs(CD_nonlinear-CDexp)/CDexp
        err_Cm_nonlinear = abs(Cm_nonlinear-Cmvsp)/abs(Cmvsp)


        if verbose
            println()
            @printf "%s%15.15s %-7s %-7s %-7s %-10s %-10s %-10s %-10s\n" "\t"^(v_lvl+1) "" "CL" "CD" "Cm" "Time" "CL error" "CD error" "Cm error"
            @printf "%s%15.15s %-7s %-7s %-7s %-10s %-10s %-10s %-10s\n" "\t"^(v_lvl+1) "Experimental" CLexp CDexp "-" "-" "-" "-" "-"
            @printf "%s%15.15s %-7.4f %-7.4f %-7.4f %-10s %-10s %-10s %-10s\n" "\t"^(v_lvl+1) "OpenVSP" CLvsp CDvsp Cmvsp "-" "-" "-" "-"
            @printf "%s%15.15s %-7.4f %-7.4f %-7.4f %-3.0f msecs  %4.3g﹪     %4.3g﹪     %4.3g﹪\n" "\t"^(v_lvl+1) "Linear LL" CL_linear CD_linear Cm_linear t_linear*1000 err_CL_linear*100 err_CD_linear*100 err_Cm_linear*100
            @printf "%s%15.15s %-7.4f %-7.4f %-7.4f %-3.0f msecs  %4.3g﹪     %4.3g﹪     %4.3g﹪\n" "\t"^(v_lvl+1) "Nonlinear LL" CL_nonlinear CD_nonlinear Cm_nonlinear t_nonlinear*1000 err_CL_nonlinear*100 err_CD_nonlinear*100 err_Cm_nonlinear*100
        end

        # Test result
        @testset "Weber validation" begin
            @test err_CL_linear <= 0.03
            @test err_CD_linear <= 0.50
            @test err_Cm_linear <= 0.12
            # The geometric strip area and default smooth tip blend give CL and
            # CD errors of 4.1% and 9.9% against the 4.2 deg measurements.
            @test err_CL_nonlinear <= 0.045
            @test err_CD_nonlinear <= 0.125
            @test err_Cm_nonlinear <= 0.06
        end


        # ------------------ TEST STABILITY DERIVATIVES ----------------------------

        # NOTE: Here we define a sideslip angle in addition to the angle of attack

        alpha           = 4.2                           # (deg) angle of attack
        beta            = 2.0                           # (deg) sideslip angle

        # NOTE: In the dual numbers we will implicitely defined the first partial to be 
        #       the derivative w.r.t. angle of attack and the second partial to be
        #       the derivative w.r.t. sideslip angle

        alpha           = Dual(alpha, Partials((1.0, 0.0))) # Convert angle of attack into dual number for automatic differentiation
        beta            = Dual(beta,  Partials((0.0, 1.0))) # Convert sideslip angle into dual number for automatic differentiation
        NumType         = typeof(alpha)                 # Number type for LiftingLine

        Uinf            = magUinf*pnl.direction(; alpha, beta) # Freestream vector

        # NOTE: We need to manually define the direction of lift, drag, and span, as 
        #       well as roll, pitching, and yawing moment since we now have a sideslip
        #       angle

        Dhat            = pnl.direction(; alpha)        # Drag direction
        Shat            = [0, 1, 0]                     # Span direction
        Lhat            = cross(Dhat, Shat)             # Lift direction

        lhat            = Dhat                          # Rolling direction
        mhat            = Shat                          # Pitching direction
        nhat            = Lhat                          # Yawing direction

        # Add dihedral so the sideslip force is non-zero
        dihedral_distribution = [
        #   2*y/b   dihedral (deg)
            0.0     5.0
            1.0     5.0
        ]

        solver = pnl.optimization_solver # NOTE: analysis_solver is not compatible with Duals

        # Redefine lifting line with Dual numbers
        ll = pnl.LiftingLine{NumType}(
                                        airfoil_distribution; 
                                        b, chord_distribution, twist_distribution,
                                        sweep_distribution, dihedral_distribution,
                                        spanaxis_distribution,
                                        discretization,
                                        symmetric,
                                        deltasb, deltajoint,
                                        plot_discretization = false,
                                        element_optargs = (; 
                                            path = airfoil_path, 
                                            plot_polars = false,
                                            verbose = false
                                            )
                                        )

        # Freestream velocity at each stripwise element
        Uinfs = repeat(Uinf, 1, ll.nelements)

        # Run solver
        result, solver_cache = pnl.solve(ll, Uinfs; 
                                            debug=true,             # `true` returns the residual rms
                                            aoas_initial_guess=alpha, 
                                            solver, solver_optargs)


        # Calculate force and moment coefficients
        calcs = pnl.calc_forcemoment_coefficients(ll, Uinfs, Uinf, 
                                                    rho, cref, b;
                                                    X0, 
                                                    Dhat, Shat, Lhat,
                                                    lhat, mhat, nhat)

        # Unpack calculations
        (; CD, CY, CL) = calcs                      # Drag, side, and lift forces
        (; Cl, Cm, Cn) = calcs                      # Roll, pitch, and yawing moment
        (; q, Aref, bref, cref) = calcs             # Reference dynamic pressure, area, span, and chord

        dCLdα = partials(CL)[1]
        dCDdα = partials(CD)[1]
        dCmdα = partials(Cm)[1]

        dCLdβ = partials(CL)[2]
        dCDdβ = partials(CD)[2]
        dCmdβ = partials(Cm)[2]

        CL = value(CL)
        CD = value(CD)
        Cm = value(Cm)

        # # Print values to manually reset reference values
        # for (sym, val) in ((:CL, CL), (:CD, CD), (:Cm, Cm), 
        #                     (:dCLdα, dCLdα), (:dCDdα, dCDdα), (:dCmdα, dCmdα), 
        #                     (:dCLdβ, dCLdβ), (:dCDdβ, dCDdβ), (:dCmdβ, dCmdβ))
        #     println("$(sym)_ref = $(val)")
        # end

        # Weber wing with geometric strip areas in the circulation closure
        CL_ref = 0.24797615149038804
        CD_ref = 0.005519288022282757
        Cm_ref = -0.359184134641207
        dCLdα_ref = 0.067987715160678
        dCDdα_ref = 0.0019311791492278507
        dCmdα_ref = -0.09985307200889298
        dCLdβ_ref = 0.0002200792522921531
        dCDdβ_ref = -6.599211634299645e-6
        dCmdβ_ref = -0.00033791865736883237

        #Tests
        @testset "Stability derivatives" begin
            @test abs(CL - CL_ref) <= 1e-12
            @test abs(CD - CD_ref) <= 1e-12
            @test abs(Cm - Cm_ref) <= 1e-12
            @test abs(dCLdα - dCLdα_ref) <= 1e-12
            @test abs(dCDdα - dCDdα_ref) <= 1e-12
            @test abs(dCmdα - dCmdα_ref) <= 1e-12
            @test abs(dCLdβ - dCLdβ_ref) <= 1e-12
            @test abs(dCDdβ - dCDdβ_ref) <= 1e-12
            @test abs(dCmdβ - dCmdβ_ref) <= 1e-12
        end

    end

end

nothing
