---
name: panel-method
description: FLOWPanel's 3D panel (boundary-element) method — potential-flow formulation, element types (source, doublet, vortex ring, semi-infinite wake doublets, vortex sheets), body types (NonLiftingBody, RigidWakeBody, MultiBody), trailing-edge shedding and wake, linear solvers (backslash, LU, GMRES, least squares), CPU threads and GPU, AD through the solve, postprocessing, and what to check. Use before changing panel-method code, choosing a body/solver for a geometry, or debugging a panel solution.
---

# Panel method in FLOWPanel

Theory pages: `docs/src/potentialflow.md` (formulation, after Katz & Plotkin
§3.2) and `docs/src/elements/*.md` (one per element, with its induced
potential and velocity). Tutorials: swept wing (incl. solver benchmark),
centerbody, duct (incl. least squares), blended wing body (CAD, Gmsh,
GPU/CPU), Cessna 210.

## 1. Formulation

u = U∞ + ∇φ with ∇²φ = 0 (incompressible, irrotational outside the body and
its wake). Green's identity turns the field into surface distributions of
sources (σ, jump in normal derivative) and doublets (μ, jump in potential) on
the body, plus doublets on the wake. FLOWPanel imposes the **no-flow-through
(Neumann) condition** u·n̂ = 0 at control points, which are offset slightly off
each panel along its normal (`CPoffset`), giving a dense linear system
G y = −b with b = U∞·n̂.

- A constant-doublet panel is equivalent to a vortex ring of circulation μ
  around its perimeter (the edges carry the difference of μ between
  neighbors), so lifting bodies use `VortexRing` elements.
- Lift requires a wake: semi-infinite doublet (horseshoe-like) elements shed
  from trailing-edge edges, with strength equal to the difference of the
  upper and lower trailing-edge panels (Kutta condition), along directions
  `Das`, `Dbs` (usually the freestream). The wake is rigid (no roll-up).

## 2. Elements and bodies

Elements (`src/FLOWPanel_elements.jl`): `ConstantSource`, `ConstantDoublet`,
`VortexRing`, `ConstantVortexSheet`, `UniformVortexSheet`, plus semi-infinite
(planar and non-planar) doublets for the wake. Kernels take `offset`/`cutoff`
(`kerneloffset`, `kernelcutoff`) to avoid singularities at a target on an edge.

| Body | Unknowns | Use |
|---|---|---|
| `NonLiftingBody{ConstantSource}` | σ per panel | Non-lifting bodies (fuselage, nacelle, centerbody) |
| `NonLiftingBody{ConstantDoublet}` | μ per panel | Same, doublet formulation |
| `NonLiftingBody{Union{ConstantSource, ConstantDoublet}, 2}` | σ and μ | Combined source + doublet |
| `RigidWakeBody{VortexRing, 1}` | Γ per panel | Lifting bodies with **open** meshes (wing without tip caps) |
| `RigidWakeBody{VortexRing, 2}` | Γ, least squares, one prescribed panel (`elprescribe`) | Lifting bodies with **watertight** meshes |
| `RigidWakeBody{Union{VortexRing, UniformVortexSheet}, 2}` | rings + sheets | Variant for watertight lifting bodies (see `liftingbody.jl`) |
| `MultiBody` | concatenation | Several bodies in one solve |

**Watertight meshes need least squares.** On a closed mesh, vortex-ring
strengths are only defined up to a constant (only differences between
neighbors induce velocity), so G is rank deficient. A direct solve then returns
strengths ~1e16 with large noise. `RigidWakeBody{VortexRing, 2}` prescribes
one panel's strength and solves the reduced system by least squares (see the
duct tutorial). The constructor warns when it sees the wrong combination.

**Control points must be outside the body.** For imported (Meshes.jl) meshes
the constructor checks winding numbers at the control points. A nonzero winding
number on a watertight mesh means the normals point inward: flip the sign of
`CPoffset` (or the normals). On open meshes the check is only indicative.

Geometry: `generate_loft_liftbody`, bodies of revolution and other generators
on top of GeometricTools.jl, `shedding` matrices (6 × number of shedding edges:
panel and node indices on each side of the trailing edge), OpenVSP and Gmsh
imports. Check the trailing edge with the TE-export tutorials before solving.

## 3. Linear solvers (`src/FLOWPanel_linearsolver.jl`)

| Solver | When |
|---|---|
| `solve_backslash!` | Small problems, quick checks |
| `solve_ludiv!` (default) | Dense direct solve; pass `Alu = calc_Alu(A)` to reuse the factorization for several right-hand sides |
| `solve_gmres!` | Large problems (≳ 3000 panels); trades accuracy for speed through `atol`/`rtol` (swept-wing benchmark: C_L 0.2335 at 1e-8, 0.2331 at 1e-2, 0.2625 at 1e-1) |
| Least squares | Automatic with `RigidWakeBody{VortexRing, 2}` |

- The matrix is dense: memory is 8N² bytes in Float64 (30k panels ≈ 7 GB) and
  assembly is O(N²). README: 30,000 panels in ~90 s on a laptop.
- CPU threading is on by default (start Julia with `--threads`).
- GPU: pass `GPUArray = CUDA.CuArray{Float32}` (or the AMD/Metal analog) to
  `solve`. Float32 on GPU is less accurate: compare with a CPU Float64 run.
- AD: `solve_ludiv!` and `solve_gmres!` go through
  `ImplicitAD.implicit_linear`, so derivatives of the strengths come from one
  extra linear solve with the same factorization, not from differentiating the
  factorization or the Krylov iterations. Use `calc_Alu`/`calc_Avalue`, which
  are overloaded for Dual and TrackedReal numbers.

## 4. Postprocessing

`Uind!` and `phi!` (induced velocity and potential at arbitrary targets),
`calcfield_U` (surface velocity), `calcfield_Ugradmu` (velocity from the
gradient of μ on the surface, cell or node based), `calcfield_Cp`,
`calcfield_F`, `calcfield_Ftot`, `calcfield_LDS` (lift, drag, side force),
`calcfield_Mtot`, `calcfield_lmn`, `calcfield_sectionalforce`; `save(body, ...)`
writes VTK for ParaView. Fields are stored on the grid (`add_field`,
`get_field`).

## 5. Limitations

Inviscid (no viscous drag, no stall), incompressible, rigid wake, dense O(N²)
solve unless the experimental FMM solver is used (see the `fast-multipole`
skill). For viscous drag and stall on wings use the lifting line (see the
`lifting-line` skill).

## 6. Practice

- Test new elements or solvers on exact cases first: sphere (source or
  doublet) in a uniform flow, compared with the analytic surface velocity and
  Cp; then a wing against the swept-wing tutorial (Weber, C_L ≈ 0.238 at 4.2°).
- Check mesh orientation (normals, winding numbers), trailing-edge
  connectivity, and panel aspect ratio; badly stretched panels worsen the
  conditioning.
- Compare solvers on the same case (LU vs GMRES vs least squares) when a
  result looks off; report the residual ‖G y + b‖.
- Keep kernels allocation-free and generic over the number type (see the
  `automatic-differentiation` skill); check a derivative against finite
  differences after any change to a kernel or solver.
