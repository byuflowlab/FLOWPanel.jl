using Test
import FLOWPanel as pnl
import ForwardDiff
import LinearAlgebra as LA

@testset "Coupled lifting surfaces" begin
    foils = [(eta,"rae101-Re1p7e6-smooth180-2.csv",pnl.SimpleAirfoil) for eta in (0.,1.)]
    function surface(b, c, n, x, z; corewidth=:auto, orientation=nothing, sigmafactor=0., expansion=1.)
        T = promote_type(Float64,typeof(b),typeof(z))
        return pnl.LiftingLine{T}(foils; b, origin=[x,0,z], orientation,
            chord_distribution=[0. c/b; 1. c/b], discretization=[(1.,n,expansion,false)],
            deltajoint=0.75, sigmafactor, corewidth, plot_discretization=false,
            element_optargs=(; path=joinpath(pnl.examples_path,"data"),
                               extrapolatepolar=false, plot_polars=false, verbose=false))
    end
    U = 30*pnl.direction(alpha=4.2)
    opts = (; solver=pnl.optimization_solver, solver_optargs=(; abstol=1e-12), aoas_initial_guess=4.2)
    wing = surface(2.5,0.5,20,0.,0.)
    tail = surface(1.2,0.2,10,1.5,-0.25)
    sys = pnl.MultiLiftingLine([wing,tail],["wing","tail"])
    @test pnl.get_body(sys,"tail") === tail
    @test_throws ArgumentError pnl.MultiLiftingLine([wing,wing])
    @test_throws ArgumentError pnl.MultiLiftingLine([wing,tail],["wing","wing"])
    @test_throws KeyError pnl.get_body(sys,"fin")

    @testset "Geometric strip area in the default angle closure" begin
        function scaled_loads(scale, expansion, coupled)
            w = surface(2.5*scale,0.5*scale,16,0.,0.; expansion,sigmafactor=1.)
            lines = if coupled
                t = surface(1.2*scale,0.2*scale,8,1.5*scale,-0.25*scale; expansion,sigmafactor=1.)
                (w,t)
            else
                (w,)
            end
            aircraft = coupled ? pnl.MultiLiftingLine(lines) : w
            V = repeat(U,1,aircraft.nelements)
            result,_ = pnl.solve(aircraft,V; opts...)
            @test pnl.SimpleNonlinearSolve.SciMLBase.successful_retcode(result)
            fm = pnl.calc_forcesmoments(aircraft,V,U,1.225; use_Uind_for_force=false)
            gamma = vcat((s.Gammas for s in lines)...)/scale
            sigma = vcat((s.sigmas for s in lines)...)
            return (; lift=pnl.dot(fm.lift,fm.Lhat), gamma, sigma)
        end
        for expansion in (1.0,0.1), coupled in (false,true)
            large = scaled_loads(1.0,expansion,coupled)
            small = scaled_loads(0.1,expansion,coupled)
            @test small.lift ≈ 0.1^2*large.lift rtol=1e-8
            @test small.gamma ≈ large.gamma rtol=1e-8
            @test small.sigma ≈ large.sigma rtol=1e-8
        end
        # At fixed polar, speed and shape, dimensional lift scales as length squared.
        lift(scale) = scaled_loads(scale,0.1,false).lift
        scale, h = 0.1, 1e-5
        grad = ForwardDiff.derivative(lift,scale)
        @test grad ≈ 2*lift(scale)/scale rtol=1e-7
        @test grad ≈ (lift(scale+h)-lift(scale-h))/(2h) rtol=1e-7

        collapsed = copy(wing.horseshoes)
        collapsed[:,3,1] .= collapsed[:,2,1]
        @test_throws DomainError pnl.calc_normals!(similar(wing.normals),wing.tangents,collapsed,wing.nelements)
    end

    pnl.solve(wing,U; opts...)
    one_gamma = copy(wing.Gammas)
    pnl.solve(pnl.MultiLiftingLine([wing]),U; opts...)
    @test wing.Gammas ≈ one_gamma atol=1e-10

    for (closure,wCL,tCL) in ((:angle,0.31646970,0.21187595),(:full_speed,0.31656012,0.21200336))
        result,_ = pnl.solve(sys,U; closure,opts...)
        @test pnl.SimpleNonlinearSolve.SciMLBase.successful_retcode(result)
        @test length(result.u) == (closure === :angle ? 1 : 2)*sys.nelements
        Uall = repeat(U,1,sys.nelements)
        loads = pnl.calc_forcesmoments(sys,Uall,U,1.225; use_Uind_for_force=false)
        q = 1.225*30^2/2
        @test pnl.dot(loads.surfaces["wing"].lift,loads.Lhat)/(q*2.5*0.5) ≈ wCL atol=1e-7
        @test pnl.dot(loads.surfaces["tail"].lift,loads.Lhat)/(q*1.2*0.2) ≈ tCL atol=1e-7
        reference = [0.3,0.1,0.2]
        shift = pnl.calc_forcesmoments(sys,Uall,U,1.225; X0=reference,use_Uind_for_force=false)
        @test shift.Mtot ≈ loads.Mtot - LA.cross(reference,loads.Ftot)
        for (recv, src) in ((wing,tail),(tail,wing))
            expected = zeros(3,recv.nelements)
            pnl.Uind!(src,recv.midpoints,expected)
            @test expected ≈ recv.external_induction atol=5e-12
            if closure === :full_speed
                for i in 1:recv.nelements
                    V = recv.Us[:,i]
                    speed = LA.norm(LA.cross(V,recv.lines[:,i]))
                    @test recv.Gammas[i] ≈ recv.claeros[i]*recv.chords[i]*speed/2 atol=5e-10
                end
            end
        end
        solved_U = copy(wing.Us)
        pnl.calc_forcesmoments(sys,Uall,U,1.225; use_Uind_for_force=true)
        @test wing.Us == solved_U
        repeat_load = pnl.calc_forcesmoments(sys,Uall,U,1.225; use_Uind_for_force=false)
        @test repeat_load.Ftot ≈ loads.Ftot
        saved = copy(tail.Gammas)
        pnl.solve(pnl.MultiLiftingLine([tail,wing]),U; closure,opts...)
        @test tail.Gammas ≈ saved atol=1e-10
    end

    # Three surfaces with unequal meshes, a rotated fin, mixed core settings,
    # and nonuniform upstream flow. Check the rectangular off-diagonal blocks.
    fin = surface(0.8,0.15,4,1.2,0.7; corewidth=0., orientation=[1 0 0;0 0 -1;0 1 0])
    three = pnl.MultiLiftingLine((wing,tail,fin))
    Uthree = repeat(U,1,three.nelements)
    Uthree[2,three.ranges[3]] .= 1.
    result,_ = pnl.solve(three,Uthree; closure=:full_speed,opts...)
    @test pnl.SimpleNonlinearSolve.SciMLBase.successful_retcode(result)
    for receiver in three.surfaces
        other = zeros(3,receiver.nelements)
        for src in three.surfaces
            src === receiver || pnl.Uind!(src, receiver.midpoints,other)
        end
        @test other ≈ receiver.external_induction atol=5e-11
    end

    # Finite differences step the geometry through the cross influence matrix.
    function tail_lift(z; corewidth=:auto)
        w = surface(2.5,0.5,10,0.,zero(z); corewidth)
        t = surface(1.2,0.2,7,1.5,z; corewidth)
        assembly = pnl.MultiLiftingLine((w,t))
        result,_ = pnl.solve(assembly,U; closure=:full_speed,opts...)
        @assert pnl.SimpleNonlinearSolve.SciMLBase.successful_retcode(result)
        f = pnl.calc_forcesmoments(t,repeat(U,1,t.nelements),U,1.225; use_Uind_for_force=false)
        return pnl.dot(f.lift,f.Lhat)
    end
    h = 1e-5
    @test ForwardDiff.derivative(tail_lift,-0.25) ≈ (tail_lift(-0.25+h)-tail_lift(-0.25-h))/(2h) rtol=2e-6
    fixed_core_lift(z) = tail_lift(z; corewidth=0.05)
    @test imag(fixed_core_lift(complex(-0.25,1e-20)))/1e-20 ≈ ForwardDiff.derivative(fixed_core_lift,-0.25) rtol=2e-6

    @testset "Public sweep and component outputs" begin
        distributions = []
        sweep = pnl.run_polarsweep(sys,30.,1.225,zeros(3),0.5,2.5;
            closure=:full_speed, aoa_sweeps=([4.2,4.3],), solver=pnl.optimization_solver,
            output_distributions=distributions, plot_sweep=false, verbose_sweep0=false, verbose_sweep=false)
        @test sweep.AOA == [4.2,4.3]
        d = only(distributions)
        @test length(first(d.cl)) == sys.nelements
        @test d.surface_ranges["tail"] == sys.ranges[2]

        V = 30*pnl.direction(alpha=4.2,beta=3.)
        pnl.solve(sys,V; opts...)
        velocities = repeat(V,1,sys.nelements)
        f = pnl.calc_forcesmoments(sys,velocities,V,1.225)
        @test f.Ftot ≈ f.lift+f.drag+f.side
        @test f.Mtot ≈ f.roll+f.pitch+f.yaw
        nulls = (; (k=>zeros(3) for k in (:lift,:drag,:side,:roll,:pitch,:yaw,:liftaero,:dragi,:sideaero))...)
        c = pnl.calc_forcemoment_coefficients(sys,velocities,V,1.225,0.5,2.5; forcesmoments=merge(f,nulls))
        @test all(iszero,(c.CL,c.CD,c.CY,c.Cl,c.Cm,c.Cn))
    end

    @testset "Geometric limits" begin
        turn = [1 0 0;0 0 -1;0 1 0]
        moved = surface(1.2,0.2,10,1.5,-0.25; orientation=turn)
        morph = (; b=1.2, chord_distribution=[0. 0.25/1.2;1. 0.25/1.2],
                  discretization=[(1.,10,1.,false)], plot_discretization=false)
        pnl.remorph!(moved; morph...)
        fresh = surface(1.2,0.25,10,1.5,-0.25; orientation=turn)
        @test moved.horseshoes ≈ fresh.horseshoes
        @test moved.Geff ≈ fresh.Geff
        pnl.remorph!(moved; morph..., origin=[1.5,0,0.6], orientation=nothing)
        fresh = surface(1.2,0.25,10,1.5,0.6)
        @test moved.horseshoes ≈ fresh.horseshoes
        pair = pnl.MultiLiftingLine((moved,wing))
        pnl.set_ground!(pair,[0.,0.,-2.],[0.,0.,1.])
        pnl.solve(pair,U; opts...)
        ambient = zeros(3,moved.nelements)
        pnl.Uind!(wing,moved.midpoints,ambient)
        @test moved.external_induction ≈ ambient atol=5e-12
        pnl.set_ground!(pair,Inf; normal=[0.,0.,1.])

        small = surface(0.8,0.15,4,0.,0.)
        @test small.Freg == LA.I(small.nelements)
        far = surface(1.2,0.2,10,1.5,500.)
        pnl.solve(far,U; closure=:full_speed,opts...)
        isolated = copy(far.Gammas)
        pnl.solve(pnl.MultiLiftingLine((wing,far)),U; closure=:full_speed,opts...)
        @test far.Gammas ≈ isolated rtol=5e-6
        lifted = []
        for b in (2.5,0.25)
            s = surface(b,b/5,20,0.,0.)
            pnl.solve(s,U; closure=:full_speed,opts...)
            coeff = pnl.calc_forcemoment_coefficients(s,repeat(U,1,s.nelements),U,1.225,b/5,b;
                                                      use_Uind_for_force=false)
            push!(lifted,coeff.CL)
        end
        @test lifted[1] ≈ lifted[2] rtol=1e-9

        line = LA.normalize([1.,1.,0.])
        vel = [30.,5.,3.]
        H = zeros(3,4,1)
        H[:,3,1] .= line
        pnl.align_joints_with_Uinfs!(H,[1.],reshape(line,3,1),reshape(vel,3,1),1,1.)
        @test LA.normalize(H[:,1,1]-H[:,2,1]) ≈ LA.normalize(vel-LA.dot(vel,line)*line)
    end

    @testset "Current-iterate polar settings" begin
        cl(a,u) = 0.075*a + 0.01*u
        cd(a,u) = 0.01 + zero(a)
        cm(a,u) = zero(a)
        foil = (2,cl,cd,cm,cl,0.)
        s = pnl.LiftingLine([(e,foil,pnl.FunctionalAirfoil) for e in (0.,1.)];
            discretization=[(1.,6,1.,false)], sigmafactor=0., plot_discretization=false,
            element_optargs=(; extrapolatepolar=false,plot_polars=false,verbose=false))
        V = repeat(U,1,s.nelements)
        update!(settings,s,angles,V) = (settings[:,1] .= angles)
        a, b = fill(4.,s.nelements), fill(6.,s.nelements)
        residual! = pnl.generate_f_residual(s,V,update!)
        Ra, R = similar(a), similar(a)
        residual!(Ra,a,nothing)
        residual!(R,b,nothing)
        residual!(R,a,nothing)
        @test R == Ra
        for closure in (:angle,:full_speed)
            r,_ = pnl.solve(pnl.MultiLiftingLine((s,)),U; closure,update_states=update!,opts...)
            @test pnl.SimpleNonlinearSolve.SciMLBase.successful_retcode(r)
            @test s.elements_settings[:,1] == s.aoas
            @test s.claeros ≈ cl.(s.aoas,s.aoas)
        end
        pnl.solve(s,30*pnl.direction(alpha=3.);update_states=update!,opts...)
        @test s.claeros ≈ cl.(s.aoas,s.aoas)
        @test all(iszero,s.sigmas)
        dragging = surface(1.2,0.2,10,0.,0.; sigmafactor=1.)
        pnl.solve(dragging,U; opts...)
        @test all(>(0),dragging.sigmas)
        sigma = copy(dragging.sigmas)
        pnl.solve(pnl.MultiLiftingLine((dragging,)),U; opts...)
        @test dragging.sigmas ≈ sigma rtol=1e-9
    end
end
