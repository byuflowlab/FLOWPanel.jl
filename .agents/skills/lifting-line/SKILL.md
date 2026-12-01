---
name: lifting-line
description: FLOWPanel's nonlinear lifting line (src/liftingline/) — inflow-angle formulation, effective horseshoes, swept-section closure, assumptions and limits, non-uniqueness past stall, spanwise regularization (smooth tip blend, core + Glauert modes), dragging line, polyalgorithm solvers and root stability, the run_liftingline cache and remorph! sequence, AD and stability derivatives, validation cases, and the papers it builds on. Use before changing lifting-line code, choosing its settings, or interpreting a lifting-line result.
---

# Nonlinear lifting line in FLOWPanel

Code: `src/liftingline/` — `liftingline.jl` (struct, geometry, effective
horseshoes, `Geff`), `regularization.jl`, `nonlinearsolver.jl` (residual,
`solve`, solver presets), `stripwise.jl` (airfoil polars), `postprocess.jl`
(forces, moments, coefficients), `optimization.jl` (`run_liftingline`),
`polarsweep.jl` (`run_polarsweep`). Tutorials: Weber wing, A50K27 wing,
stability derivatives, ground effect, and the *Spanwise Regularization* page
(`docs/src/examples/ll-regularization.md`), which holds the full regularization
study. Papers: `references.md` in this folder.

## 1. Formulation

**Discretization.** N stripwise elements, each with a horseshoe vortex whose
bound segment lies on the aerodynamic-center line (quarter chord by default)
and whose control point is *on* the bound segment (Phillips–Snyder), not at
3/4 chord (Weissinger). Swept-section frame at each control point
(Goates–Hunsaker): ŝ along the lifting line, â chordwise normal to ŝ,
n̂ = â × ŝ. Effective swept angle of attack α_Λ(V) = atan(V·n̂, V·â) uses only
the velocity normal to the lifting line.

**Swept polars.** c_ℓΛ(α_Λ) = c_ℓ(α_Λ + α_L0 (1 − 1/cos Λ)),
c_mΛ = c_m / cos Λ. Polars are tabulated over ±180° (Viterna extrapolation
when needed) and evaluated with Akima splines, so c_ℓ, c_d, c_m exist and are
differentiable at any α. Element types: `SimpleAirfoil` (one polar),
`GeneralAirfoil{N}` (polars over N parameters, e.g. Re, flap), `FunctionalAirfoil`.

**Effective horseshoes (Reid; Goates–Hunsaker).** On a swept or kinked wing,
neighboring bound vortices lie off the local tangent and induce a velocity that
is singular for a continuous lifting line. Each control point i sees its own
copy of the horseshoe system, blended toward the straight line tangent at i
with weight w_ij = exp[−(2/(Δs_b cos Λ_i))² (η_j − η_i)²] (`deltasb`, default 1).
Horseshoes are "jointed": trailing legs leave along the chord for
`deltajoint`·c, then turn into semi-infinite filaments along the freestream
(`align_joints_with_Uinfs` aligns the joints with the freestream instead; it
helps at very large α). The unit-strength influence of every effective
horseshoe on every control point is precomputed as `Geff` (N × N × 3), so the
induced velocity is a dense mat-vec: V_i = V∞,i + Σ_j Γ_j g_ij.

**Inflow-angle formulation (the unknowns are angles, not circulations).**
Following Martínez-Tossas et al. 2025 (who followed Ning's BEM), the state is
α = {α_Λ,i}. With β_i = α_Λ(V∞,i) and φ_i = α_Λ,i − β_i, assuming the induced
velocity is normal to the freestream in the section plane,
‖V_Λ,i‖ = ‖V∞Λ,i‖ / cos φ_i, so the circulation is explicit in the local state:

    Γ_i(α_i) = c_ℓΛ(α_i) ‖V∞Λ,i‖ c_i cos Λ_i / (2 cos φ_i)

Residual: Γ(α) (+ dragging-line velocity) → V_i = V∞,i + Δu_i + Σ_j Γ_j g_ij →
α_eff,i = α_Λ(V_i) → R_i = α_i − α_eff,i. Why this beats a Γ residual
(MachUpX, AeroSandbox): every sectional quantity depends only on its own
state; the state is dimensionless and uniformly scaled across the span; the
‖V‖² nonlinearity in the unknowns disappears; and drag-driven physics adds no
unknowns. Chreim et al. 2023 also changed control-point and force placement
between formulations. Their results do not isolate the choice of unknown.

**Forces.** After convergence Γ follows from α. Lift ½ρ‖V_Λ‖² c_ℓΛ dA normal to
V_Λ and ŝ, drag ½ρ‖V_Λ‖² c_d dA along V_Λ (induced drag comes from the tilt of
the local velocity). `use_Uind_for_force=true` re-evaluates the induced
velocity with `Uind!` (better spanwise c_d, worse integrated C_D);
`run_polarsweep` defaults to `false`. `Uind!` evaluates the induced velocity
with the physical (not effective) horseshoes. Since 2026-11-27 it applies the
same regularized operator as the solver when `corewidth[] > 0`:
u = U₀(FΓ) + U_ε(Γ − FΓ), with the smooth part through the zero-core segment
kernels used for `Geff`. That's why the lazy `selfUind!(...; precomputed=false)`
over the effective horseshoes reproduces the precomputed regularized `Geff`
(test "G matrix precomp"). `regularize=false` forces the exact kernel, and
`solve_linear` uses it to stay consistent with its unregularized system.
Before that fix, `Uind!` bypassed the regularization. For a spanwise-jagged Γ
(an element on a far branch in deep stall) it induced large velocities at the
neighbors and amplified the jump in the forces: on Weber, 25–50°, with
`optimization_solver`, the C_L roughness was 0.27 with `true` against 0.07
with `false`. If polars look noisy, check how the forces are evaluated before
blaming the solver or the regularization.

## 2. Assumptions and limitations

- **Aspect ratio and lift slope.** Use each surface's own `AR = b²/S`.
  For preliminary integrated lift in attached flow, AR 5–6 is a reasonable
  starting point for conventional wings. Phillips–Snyder put the lower edge
  around 4. Goates–Hunsaker describe AR ≈ 4.5 as marginal. Sweep, planform,
  Reynolds number and the quantity of interest matter. In NACA TN 1669
  (Fig. 5, straight NACA 0012 wings), FLOWPanel overpredicted the measured
  lift slopes by about 50%, 20% and 7% at AR 1.34, 2.61 and 5.16. This
  used the report's 0.105/deg section slope, rectangular tips of matching
  span and area, the default angle closure and 160 strips per semispan.
  Doubling from 80 strips changed slopes by at most 0.24%. On the same
  rectangles, OpenVSP 3.45.4 / VSPAERO 7.2.2 gave slope errors of +14.6%,
  +3.8% and +1.0% on the flat vortex lattice (80 panels per semispan × 24
  chordwise). The previous square-tip thick panels gave +22.5%, +10.6%
  and +8.1% at the three measured ARs. The maintainer's rounded,
  tip- and edge-clustered thick panels gave +24.0%, +11.6% and +8.7%
  using the same nominal reference dimensions. The cap adds 0.79% to
  the projected area at AR 5.16. Both VSPAERO curves use integrated
  inviscid pressure lift. At AR 14, FLOWPanel, the flat lattice and the
  rounded thick panels predict 0.08941, 0.08986 and 0.09750/deg.
  The [OpenVSP/VSPAERO skill](../openvsp-vspaero/SKILL.md) describes
  the saved mesh and the independent checks. The highest experimental AR here
  is 5.16. VSPAERO uses its own inviscid section response. The tests cover
  isolated lift slope. Assess drag, moments, stall, and installed downwash
  separately. Reproduction: `studies/20261130-aspect-ratio/` in the
  alvarez2027-liftingline project. See Goodman–Brewer and Polhamus in
  `references.md`.
- Strip theory with 2D polars: no spanwise boundary-layer transport, so the
  tip stall and nose-up pitch break of swept wings are under-predicted
  (A50K27: C_m ≈ −0.10 vs +0.03 measured at 14°, shared by AeroSandbox).
- Rigid wake along the freestream; no wake roll-up; incompressible; polars at
  fixed Reynolds unless `GeneralAirfoil` carries Re.
- Weber wing: outboard loading over-predicted by up to ~7% at 8.4°, shared by
  VSPAERO (not a lifting-line artifact). Integrated C_D at small C_D (0.005)
  is off by ~1/3, in either direction, for every method.
- Post-stall levels are dictated by the extended (Viterna) polars:
  post-stall results show robustness, not accuracy, until validated against
  deep-stall data.

## 3. Non-uniqueness past stall (read before debugging any post-stall result)

Strip-theory limit: R_i(α) = α − β_i + κ_i c_ℓ(α), slope 1 + κ_i dc_ℓ/dα.
Past c_ℓ,max the slope changes sign once dc_ℓ/dα < −1/κ_i: the residual folds
and has an attached root, a stalled root, and an unstable middle root. A lift
value alone cannot tell α1 from α2; drag can (c_d differs ~10× between them).
In the coupled problem the Jacobian I + K diag(dc_ℓ/dα) loses rank first
through **spanwise-alternating (grid-scale) modes**, whose self-influence
scales as c/Δy: on an AR-5 wing with 40 elements per semi-span at
dc_ℓ/dα < −0.004/deg, i.e., right past stall (the smooth mode needs −0.3/deg).
Consequences without regularization:

- Sawtooth loadings: neighbors alternate attached (~10°) / stalled (30–60°).
- Answer depends on the initial guess (cold vs. warm start ΔC_L up to 0.08
  Weber, 0.35 A50K27) and gets *worse* with mesh refinement (C_L at 50° on
  Weber: 0.57 at 20 elements, 0.69 at 40).
- Roots can be **unstable**: check eigenvalues of ∂R/∂α at the solution
  (stable if all real parts > 0, i.e., a perturbation decays under
  dα/dτ = −R). Unstable roots found by the analysis polyalgorithm drifted tens
  of degrees after a 1e-4° perturbation.
- Remaining cold–warm differences with regularization sit at the wing-level
  stall folds (Weber ±13°, A50K27 −8° and 14°): that is the physical
  hysteresis of the smooth mode, not an artifact.

Physically, multiple branches are stall hysteresis and stall cells (Gross
et al. 2015: cells span several chords), so grid-scale cells are spurious.

## 4. Spanwise regularization (default: smooth tip blend)

    LiftingLine(...; corewidth=:auto, glauertmodes=12, tipblend=(0.90, 0.97))

V_ind = G_ε Γ + (G0 − G_ε) F Γ, with G_ε the Lamb–Oseen cored kernels
(K = 1 − exp(−r²/ε²), capsule distance; Branlard 2017 Eqs. 31.32, 31.42),
F = P + W(I − P), P the projection onto the first M Glauert modes sin(kθ),
η = cos θ the normalized arc length, W a C² smoother step in |η| from 0.90 to
0.97. Smooth loadings see the exact kernel; grid-scale remainders see the cored
one; near the tips the exact kernel is blended back. F and both kernels are
folded into `Geff`: no unknowns, no cost per residual.

- For a kink in spanwise loading or circulation Γ near |2y/b| ≈ 0.90,
  check the start of the regularization tip blend first. To test it, shift
  `tipblend` and rebuild the lifting line with the same mesh, polars and
  operating point. On the inverted JF6020 tail, shifting the interval from
  `(0.90, 0.97)` to `(0.80, 0.87)` moved the kink to ≈0.80.
- `corewidth = 0` → no regularization (old behavior). `tipblend = nothing` →
  core + Glauert modes: the most unique in deep stall, but overloads the last
  element (+0.37 c_ℓ on Weber) and can trigger **premature tip stall in
  attached flow** (a 10°-swept, 4°-dihedral wing lost 14% C_L at 6°).
- `corewidth = :auto` (default) = `corewidthfactor` (0.25) × mean chord
  (weighted by bound-vortex length), stored in `ll.corewidth[]` (a `Ref`) and
  **recomputed by `remorph!`**, so ε follows chord changes in an optimization
  and its dependence on the chord is differentiated too (AD vs FD 9 digits).
  A number fixes ε (`corewidthfactor` is then 0 and `remorph!` leaves it).
- Keep elements narrower than ~ε/2 (≈ c/8); ε = 0.1c was not enough.
- Known residual issue: in deep stall (|α| ≳ 35°) the region where the exact
  kernel returns can fold again (one-element spike at the attached tip;
  A50K27 spikes at ±40–45°). Tutorial success (`analysis_solver`, tol 1e-9):
  Weber 100% of 208 AOAs, A50K27 94% of 202.
- Tried and rejected (details, equations and numbers on the docs page; code on
  branch `llregularization-study`): Gaussian Γ filter (tip plateau + plunge;
  removed from the code), spanwise-varying widths (kink where the width
  changes), target-dependent filters, local-linear/quadratic smoothers
  (one-sided tip fit amplifies the sawtooth), more Glauert modes, cosine
  spacing, state-dependent blend (stall-front sawtooth returns) and
  neighbourhood blend (spurious stalled-tip roots in attached flow via
  state–regularization feedback). Lesson: any blend that depends on the
  solution creates new roots; keep the operator state-independent.

## 5. Dragging line (`sigmafactor`, `sigmaexponent`)

`run_liftingline` disables this term. The low-level `LiftingLine` constructor
uses `sigmafactor=1.0, sigmaexponent=1.0`. Set `sigmafactor=0.0` explicitly
when constructing a wing for a comparison without the dragging line.

**Idea.** A line of sources driven by sectional drag, by analogy with BEM,
where both the normal and the tangential loads drive induction. Lift alone
cannot tell the attached root from the stalled one; drag can (c_d differs ~10×
between them and grows monotonically past stall). In the inflow-angle
formulation c_d(α_i) is free, so the source strength adds no unknowns:

    σ_i = c_d(α_i) ‖V∞Λ,i‖ / (2 |cos φ_i|)               (m/s)
    Δu_i = −k_σ (1/2)(σ_i^n_σ / 2) â_i                    (nonlinearsolver.jl, calc_residuals!)

Only the self-induced velocity is modeled (σ/2 is the velocity of a planar
source sheet on itself): O(N), `Geff` unchanged, no mutual influence between
elements.

**Effect on numerical stability.** In the strip-theory limit, k_σ < 0 adds
μ_i = |k_σ| n_σ σ^(n_σ−1)/8 · (‖V∞Λ‖/‖V‖) sin α · dc_d/dα ≥ 0 to the Jacobian
diagonal (sin α and dc_d/dα share their sign on both stall sides). It grows
exactly where κ dc_ℓ/dα turns negative, so it can restore monotonicity of each
section's residual and select one branch; with n_σ > 1 it is negligible in
attached flow. Observed on Weber (k_σ = −1, n_σ = 4, joints aligned with the
freestream, no regularization): every requested AOA converged and the
point-to-point scatter beyond |α| ≈ 30° disappeared.

**What is wrong with it today:**

1. **It biases deep-stall loads low.** The mechanism that stabilizes is a
   feedback: Δu along â lowers the effective angle as c_d grows, so the
   solution settles where the dragging-line velocity balances the inflow.
   This *caps* the sectional drag rather than just selecting a branch. Weber at
   40° and 49.7 m/s: C_D = 0.097 with the dragging line vs 0.48 without (0.42
   with the smooth blend; the paper's sweep with aligned joints gave 0.15).
   Lift also changes past stall (C_L 0.47 → 0.57 at 20°).
2. **It is dimensionally inconsistent, so the results depend on U∞.** σ has
   units of velocity, so σ^n_σ/4 is m/s only for n_σ = 1; relative to U∞ the
   effect scales as U∞^(n_σ−1) (U∞³ for n_σ = 4). Weber at 40°, k_σ = −1,
   n_σ = 4 (2026-11-27, `optimization_solver`, no regularization):

   | U∞ (m/s) | 12.4 | 24.85 | 49.7 | 99.4 | off |
   |---|---|---|---|---|---|
   | C_D | 0.252 | 0.159 | 0.097 | 0.068 | 0.476 |
   | C_L | 0.621 | 0.569 | 0.591 | 0.655 | 0.669 |

   At 20°, C_D goes 0.129 → 0.049 over the same speeds (0.153 off). At 4.2°
   it has no effect at any speed. The same holds with the smooth blend. So
   (k_σ, n_σ) tuned at one speed do not carry over to another, and a speed
   (or any input that scales σ) becomes an unphysical control on stall.
3. **It acts only on the diagonal.** The grid-scale coupling, whose
   self-influence grows as c/Δy under mesh refinement, is untouched; a
   per-section term of fixed size has to grow with refinement to keep up,
   which means even more bias. Regularization removes that coupling instead,
   without the drag bias. That is why the regularization, not the dragging
   line, is the default (and why the tutorials no longer show the dragging
   line).

**Future work (suggested):**

- Make it dimensionally consistent: normalize the source strength by the
  local inflow, e.g. Δu_i = −k_σ ‖V∞Λ,i‖ f(σ_i/‖V∞Λ,i‖) â_i with a
  dimensionless f (f(s) = s^n_σ/4 or a smooth switch on c_d), so that the
  effect depends on c_d and φ only.
- Model the physical source sheet: mutual influence through a source
  influence matrix (like `Geff`, precomputed once; the regularized/cored
  kernels apply), and check whether the physical strength (k_σ = 1, n_σ = 1)
  alone changes the root structure, before adding amplification.
- Separate the two roles: a stabilization term that vanishes at the converged
  solution (e.g. used only as a preconditioner, a homotopy/continuation
  parameter, or pseudo-time damping) would select the branch without biasing
  the loads. Physical source effects (blockage, wake displacement of stalled
  sections) should be a separate, validated model.
- Calibrate against deep-stall data (wings with measured post-stall polars)
  and check mesh convergence and AD behavior, with and without the
  regularization, before turning it on anywhere by default.
- Measure the combined effect with the smooth blend on the A50K27 deep-stall
  spikes (±40–45°), where regularization alone still folds.

## 5b. Ground effect

`ground_distance` in `run_liftingline` (or `set_ground!`) adds a mirror image
of every horseshoe across a ground plane. `run_liftingline` sets the ground
normal to `direction(; alpha=alpha+90)`, i.e., the ground is **parallel to the
freestream of that call**. `run_polarsweep` keeps the ground of the `ll` it is
given, so in a polar sweep the ground stays at the attitude of the AOA used to
build it while the freestream (and the wake) rotates: that models a wing
pitching relative to a tilted ground, and close to the ground the wake legs
cross toward the ground plane (AR-8 wing, h/c = 0.25, 8°: C_D = 0.024 with the
ground parallel to the freestream vs 0.008 with the ground fixed at 1°). Decide
which one you mean before running ground-effect polars.

Image functions exist in two places and must agree: `U_boundvortex` /
`U_semiinfinite_vortex` with ground arguments in `src/FLOWPanel_elements.jl`
(exact kernel; used by the unregularized `Geff` and by `Uind!`, which also
computes forces when `use_Uind_for_force = true`) and `_mirror_point` /
`_mirror_direction` in `regularization.jl` (regularized `Geff`).

**Open question, revisit before the next ground-effect study (raised
2026-11-27, undecided):** `examples/liftingline_groundeffect.jl` builds the
wing with `run_liftingline` at α = 1° and then runs `run_polarsweep` on that
`ll`, so the whole polar uses a ground fixed at the 1° attitude while the
freestream and the wake rotate (C_D 0.008 vs 0.024 with the ground parallel to
the freestream at h/c = 0.25, 8°). Which is intended depends on the study: a
wing pitching in ground effect (ground parallel to the freestream: call
`set_ground!(ll, h; normal=...)` at each AOA, or loop `run_liftingline`) or a
fixed ground attitude. Ask the maintainer which one, make the example state it
explicitly, and check how close the wake legs come to the ground plane when
the ground is not parallel to the freestream.

**Bug fixed 2026-11-27.** From 0247b59 ("Implement ground plane",
2026-01-27) to 2026-11-27, the semi-infinite image computed d·n as
`d1*n1 + d2*n2* + d3*n3` (= d1 n1 + d2 n2 d3 n3), which tilted the image of the
trailing wake by about 2α. Effect on an AR-8 rectangular wing (NACA 64₁-A612,
h/c = 1 to 0.25, α = 1° to 12°): C_L under-predicted by up to 2.5% and C_D by
up to 4% (ground parallel), and C_D by up to 15% at h/c = 0.25 with the ground
fixed at 1° (sweep). Errors at α = 1° were below 0.1% in C_L and 0.3% in C_D.
Ground-effect results computed in that window without regularization, or with
`use_Uind_for_force = true`, are affected (they over-state the drag reduction
in ground effect). Regression test: "Semi-infinite vortex ground image" in
`test/runtests_semiinfiniteelements.jl`. After the fix, regularized and
unregularized ground-effect solutions agree (C_L within 1e-4).

## 6. `run_liftingline`, the cache and `remorph!` (easy to break)

For routine single-surface loads, call `run_liftingline` and read the returned
forces, moments and coefficients. Set `use_Uind_for_force` on that call.
The maintainer treats repeated low-level force recovery as an advanced use.
In v2.1.0, mixing physical and effective recovery on a solved wing could
reuse the last velocity stored in `ll.Us` (§11). Use the returned loads or
explicitly restore the intended velocity when working directly on that release.

`run_liftingline(; ..., cache=Dict())` is the optimization entry point. It
keeps one `LiftingLine` **per number type** in `cache["ll"][NumType]`
(Float64, each Dual tag, Complex), built on the first call with that type and
then **morphed in place** on every later call. Per call:

1. Fetch or construct `ll` (construction builds `Geff`). Constructor-only
   settings (whether `corewidth` is `:auto` or a fixed number,
   `corewidthfactor`, `glauertmodes`, `tipblend`, `sigmafactor`,
   `sigmaexponent`, element polars) are **frozen after the first call**:
   changing them later in the kwargs has no effect on a cached `ll`.
2. `set_ground!(ll, h; recalculate_Geff = !remorph)`.
3. `remorph!(ll; geometry..., deltasb, deltajoint, reset_solution)`:
   regrids, recomputes horseshoes, chords, frames, the `:auto` core size
   (before the matrices are rebuilt), effective horseshoes, then
   `jointerize!` → `calc_Geff!(add_surface=true, add_wake=false)` (for the
   regularized path this also recomputes `Freg`, `Geffnowake`,
   `Geffcorenowake`), then `calc_Dinfs!` → `calc_Geff!(add_surface=false,
   add_wake=true)` which adds the wake and recombines G_ε + (G0 − G_ε)F.
   Between those two calls `Geff` holds the surface only: never read it there.
4. `modify_liftingline!(ll)` (user hook, after morphing).
5. `solve(ll, Uinfs; ...)`: `align_joints_with_Uinfs!` (persists on the cached
   `ll` afterwards), `calc_Dinfs!` (wake + recombination for the new
   freestream), nonlinear solve, Γ and velocities.

Rules when adding anything precomputed from geometry (a matrix, a projection,
a width): rebuild it on the `add_surface=true` path (or in `remorph!`), not
only in the constructor; make sure the wake-only path recombines it; type it
by the number type `R`; and **verify by comparing `run_liftingline` (second
call, morphed cached wing) against a fresh `LiftingLine` built directly at the
same geometry** — they must agree to round-off. Also compare two different
geometries in sequence through one cache, so a stale quantity shows up.

## 7. Nonlinear solvers

Presets in `nonlinearsolver.jl`, both with ForwardDiff Jacobians. Neither is
best everywhere. The timings and root statistics below were measured with
v2.1.0, before the geometric strip-area change in §11.

| | `optimization_solver` | `analysis_solver` |
|---|---|---|
| Polyalgorithm | `FastShortcutNonlinearPolyalg`: Broyden, Klement, Newton, trust region ×2, LM (prefers SimpleNonlinearSolve) | `FastShortcutNLLSPolyalg`: Gauss–Newton, LM, trust region, GN + line search, trust region (Bastin), LM + geodesic |
| ±50° tutorial sweeps (2026-11-27, smooth blend) | Weber 9 s, A50K27 22 s, 100% converged | Weber 12 s, A50K27 2–3 min, 100% / 94–96% |
| Attached and mild stall | identical (Weber C_L within 1e-11 below 13°) | identical |
| Just past C_L,max (wing-level fold) | stable roots | can stop at **unstable** roots (Weber 14, 15.5, 17.5°; ΔC_L ≤ 0.008) |
| Deep stall, smooth blend (|α| ≳ 30°) | often jumps to other roots with one element ~140° off its neighbors (reversed/far polar branch): scattered polars; 4 unstable roots on Weber 0–50° | smooth spanwise α, stable roots, smooth polars |
| Deep stall, no regularization | stable but initial-guess-dependent roots | frequently **unstable** sawtooth roots (paper study) |
| Dual numbers through the solve | yes | no (use ImplicitAD) |

Current choice: `run_liftingline` defaults to `optimization_solver` (AD); the
Weber and A50K27 tutorials use `analysis_solver` for their deep-stall polars.
How it was measured (repeat it after changing the regularization or the
solvers): warm-started sweep 0→50° with `run_liftingline`, then at each
converged state build `f! = generate_f_residual(ll, Uinfs, tuple)`, take
`ForwardDiff.jacobian` at `ll.aoas`, and record min Re(eig) and the largest jump
of α between neighboring elements. The paper's study (Γ filter era) found the
optimization solver better past stall because the analysis solver's roots
were unstable; that conclusion does **not** carry over to deep stall with the
smooth tip blend. The root cause is that the blend restores the exact kernel
at the tips, where the far branches of the ±180° polar can fold again.

Lessons (2026-11-27):

- **Judge a solver by the roots it returns, not by its convergence rate.**
  Both converged at ~100%; the difference was only visible in the polars'
  smoothness, the largest neighbor-to-neighbor jump in α, and the Jacobian
  eigenvalues. Report all three when comparing solvers or regularizations.
- **Conclusions about solvers depend on the model.** Without regularization
  the least-squares solver was the problem (unstable sawtooth roots); with
  the smooth blend in deep stall, the quasi-Newton-first solver is. Re-check
  after changing the regularization, the polars (±180° extension), or the mesh.
- Likely mechanism (not verified): Broyden/Klement take large quasi-Newton
  steps from the warm start that can carry a single element across a fold
  onto a far branch of the ±180° polar, where it is also a root; the
  least-squares methods make small, monotone steps in ‖R‖ and stay on the
  branch they start near. That same caution is what lets them stop at an
  unstable root at the wing-level fold, where ‖R‖ is flat.
- **Force evaluation interacts with the solver choice** (2026-11-27, after
  `Uind!` was regularized). The deep-stall root jumps of `optimization_solver`
  sit at |2y/b| ≈ 0.93–1.0, inside the tip blend where the exact kernel is
  restored. `Uind!` (physical horseshoes) responds to them more strongly than
  the effective horseshoes, so `use_Uind_for_force = true` makes the polars 3–7×
  rougher in C_L (Weber 0.25 vs 0.07; A50K27 0.19 vs 0.03). With
  `analysis_solver`, both options are smooth (about 0.003). The options differ
  by ≤ 0.008 in C_L and ≤ 0.009 in C_D below 10°, and by up to 0.03 in deep stall.
  Table and figure: tutorial section "Choice of Nonlinear Solver".
- Convergence rate and run time of `analysis_solver` vary between runs on
  A50K27 (94–96% converged, 124–196 s). Keep analysis-solver studies within a
  few minutes.
- Published comparison: tutorial *Lifting Line > Weber Wing > AOA Sweep*,
  section "Choice of Nonlinear Solver"
  (`docs/src/assets/images/ll-solvers-comparison.png`, made by switching the
  `solver` line of the two examples and overlaying the `run_polarsweep`
  results). The docstrings of both presets hold the same evidence: keep them
  in sync when it changes.

Future work: make deep stall unique with the smooth blend (e.g. the tip
treatment, or limiting how far elements can leave the stalled branch), or
combine solvers (optimization solver first, then accept only if stable and
spanwise-smooth, else fall back to the analysis solver), and then decide on one
solver for the tutorials.

Typical settings: `abstol` 1e-9 to 1e-13 (degrees), `maxiters` 800. In sweeps,
warm-start from the last converged point and march outward from 0°; re-solve
from a cold start (geometric angle) to test uniqueness. `run_polarsweep`
defaults to `SimpleDFSane`: pass the solver explicitly.

## 8. Derivatives

- ForwardDiff through the optimization solver is exercised in the package.
  The abstract describes an implicit adjoint. At v2.1.0 the lifting-line solve
  calls NonlinearSolve directly. An explicit FLOWPanel lifting-line ImplicitAD
  wrapper is a TODO in `liftingline.jl`. The panel linear-solver wrapper is a
  different path. Verify reverse-mode or adjoint claims separately.
- `stability_derivatives=true` seeds α and β as one Dual with two partials and
  returns C_Lα, C_mα, C_lβ, C_nβ, ... from a single solve.
- The stability-derivative regression compares ForwardDiff with central
  differences on the default regularized wing. On the unregularized wing,
  complex step with `SimpleDFSane()` reproduced all twelve derivatives to
  8e-13/deg at steps 1e-7 and `eps()^2`. The optimization solver gave
  agreement within 8e-11/deg with a real zero initial guess and a 1e-6 degree
  step. With its default initial guess and `eps()^2` the incidence-derivative
  error reached 6.23e-4/deg despite a success code. Check derivatives across
  step sizes and against ForwardDiff when changing the solver or geometry.
- Derivatives of the *solution* exist only on one smooth branch: at stall
  folds or when the solver jumps between roots, gradients are meaningless.
  An optimizer probing post-stall designs needs the regularization.

## 9. Validation cases

- **Weber & Brebner 1958** (45° swept, AR 5, RAE 101, Re 1.7e6): spanwise c_ℓ,
  c_d at 2.1–8.4°, linear range only. Unregularized C_L error +1.1/+3.3/+7.4/
  +6.4% at 2.1/4.2/6.3/8.4° (VSPAERO 6–13%). MachUpX stops at 11°,
  AeroSandbox at ±15°.
- **NACA RM A50K27** (36.3° sweep, taper 0.5, AR 10, NACA 64₁-612, NeuralFoil
  polar): C_L, C_D, C_m through mild stall to 14°. C_L,max ≈ 0.91 predicted
  vs ~1.0 measured, rising.
- Tests compare against stored references (`test/runtests_liftingline.jl`);
  defaults changes require regenerating those references and the tutorial
  figures.

## 10. Checklist for lifting-line changes

1. Attached flow unchanged (C_L, spanwise c_ℓ incl. the outboard 10%) or the
   change is intended and quantified.
2. Full ±50° sweeps on Weber and A50K27, warm and cold, with success rate,
   max cold–warm ΔC_L, and smoothness of polars; check root stability at a few
   post-stall points.
3. AD vs. central FD (attached and post stall), and a `run_liftingline`
   cached-vs-fresh comparison (§6).
4. Cost: setup per AOA, residual and Jacobian time, allocations.
5. Update examples, tutorials (via generators), tests and the docs page if a
   default changes.

## 11. Separated lifting surfaces and closure review (2026-11-27)

Goates & Hunsaker 2023, Sec. IV.A, explicitly distinguishes continuous lifting
lines. Targets on the same line see their own straightened source geometry.
Targets on another line see the original source. Contiguous halves and a
wing/winglet modeled as a continuous line must share that self construction.
Build each wake and each Glauert projection locally. For a rectangular cross
block with source j the operator is Gε + (G0 − Gε)Fⱼ. The receiver supplies
only the evaluation points and projection frame. FLOWPanel uses its physical
`Uind!` geometry for these blocks, including the wake from the physical
trailing-edge nodes. Joint adjustment currently acts on the effective copies.

On `ll-multisurface`, use `MultiLiftingLine([wing,tail],["wing","tail"])`,
`solve`, `calc_forcesmoments`, `calc_forcemoment_coefficients`, `Uind!`,
`run_polarsweep`, and `save`. Children carry installed world-frame geometry.
Their placement persists on `remorph!` and can be updated there. Access children with `get_body` and
use a common reference center and area for integrated loads. The conventional
span-based roll/yaw coefficients are the returned chord-based values times
cref/bref. Use dimensional loads when comparing different conventions.

The default angle-only closure estimates speed from Eq. (7) in the abstract.
Mutual induction can have a component parallel to the projected freestream.
The opt-in `closure=:full_speed` simultaneously solves for each section's
angle and speed ratio, then evaluates the vortex lifting law at the total
projected speed using the geometric strip area. Both closures use a rigid
wake. Neither models a viscous velocity deficit. A downstream separation
test along the wake centerline does not approach isolated tail inflow when
the wake is semi-infinite. Use lateral/vertical separation for that test.

Findings reproduced at v2.1.0:

- With the polar fixed, similarity requires equal coefficients when all
  lengths scale together. At 4.2°, AR 5 and 80 uniform strips, C_L was
  0.31269070 for spans 5, 2.5 and 1 m, 0.30342400 at 0.5 m and 0.25978350
  at 0.25 m. In v2.1.0 the angle closure smoothed projected width in the
  circulation law while forces used geometric width. Below δ = 0.01 m
  the released width in the residual was
  δ/2 + w²/(2δ), tending to 5 mm as the geometric width w tends to zero.
  In an isolated v2.1.0 area-only trial the 0.25 m and 2.5 m wings both
  gave C_L = 0.312690697 at 4.2° and 0.860822673 at 22° on the 80-strip
  uniform grid. Both closures now use the same geometric area, c |Δℓ·ŝ|,
  in circulation, source strength and force recovery. With 240 wing and 120
  tail strips per semispan in the rectangular tutorial, fivefold scaling at
  fixed polar changed angle-mode tail C_L by 1.9e-15 (formerly 0.03143).
  The optional dragging
  line has a separate smoothed chord denominator in angle mode. Study scripts
  and results are in `single-defects/strip-area.md` under the review directory below.
- Re-evaluating Weber forces with false → true → false gave C_D
  0.00665187 → 0.00551686 → 0.00551686 because the postprocessor overwrote
  solved velocities. On the development branch both force modes use a scratch
  velocity. Zero force projections formerly gave NaN through 0/0. Signed
  projection directly on each axis is differentiable at zero.
- At v2.1.0 the optional polar-state hook updated after the residual consumed
  the settings. A section with cℓ = 0.075α + 0.01u and u = α changed R(4°)
  by 1.62690° depending on whether the preceding evaluation was at 4° or 6°.
  This concerns the custom `elements_settings` callback. The development
  branch updates the settings at the current state before the polar lookup.
- **Question for the next sideslip study (2026-11-27).** Should the *short*
  wake joints follow the local crossflow in this configuration? Compare
  `align_joints_with_Uinfs=false` and `true` at zero and opposite sideslip
  angles, holding the far-wake prescription fixed. Inspect both joints and
  compare lateral loads and derivatives. In v2.1.0 the enabled path used
  only U_x ℓ_x when projecting U perpendicular to the unit bound direction ℓ.
  For ℓ = (1,1,0)/√2 and U = (30,5,3) m/s, U − (U·ℓ)ℓ is
  (12.5,−12.5,3) m/s. The released joint missed this direction by 11.15°.
  The development branch uses the full dot product. This geometry check
  leaves the physically preferable joint alignment in sideslip open.
- With rectangular RAE 101 surfaces (spans 2.5/1.2 m, chords 0.5/0.2 m,
  quarter-chords 1.5 m apart), 30 m/s, 4.2° and 8°, two tail heights and two
  meshes, the two closures differed by at most 0.00087 in tail C_L. Maximum
  difference from MachUpX in tail C_L was 0.00096 (angle) and 0.000084
  (full speed). Both codes use strip theory and a rigid wake. These numbers
  are a code comparison; experimental validation is separate.
- In NACA TR 651, Fig. 19(a), the measured off-wake downwash is 2.4°, 2.7°
  and 3.0° at x/(b/2) = 1.5 and approximate z/(b/2) = +0.43, +0.32 and +0.21.
  At the matched wing C_L = 0.64, the 80-strip full-speed model gave 2.156°,
  2.396° and 2.631°. The pitch probe accuracy is about ±0.25°. This used a
  surrogate 2π-per-radian section slope and a rigid wake. The experiment
  measured the field behind the isolated rectangular wing.

The attached-flow rectangular wing–tail tutorial compares installed-minus-isolated
component lift at 4.2°. FLOWPanel gave +0.001563/−0.120634 (wing/tail),
MachUpX +0.001563/−0.120659, and VSPAERO +0.001954/−0.114419 using its
refined reference grid. NACA TR 256 supplied 24 installed biplane component
coefficients at gap/chord 1.2. The full-speed RMS error was 0.0561 after fitting
the section lift law to isolated-wing data. At gap/chord 1.0 in NACA TN 269,
the upper wing at 4° lost 0.00875 C_L per degree of lower-wing incidence
in the measurements and 0.00367 in FLOWPanel. A long-stagger aft-tail
component-balance comparison remains open.

Physical validation candidate: Shah (Auburn 2023) Figs. 6.6–6.7 at Re=100,000,
positive gap, low incidence, separate balances. The reported AR is based on
the wall-mounted **semispan**. Stagger is front TE to rear LE at zero
incidence; both models pivot at mid-chord. Compare cross derivatives of the
two lifts with respect to the two incidences. For Jibe2 match original and
flow5 geometries separately (tip chord modified); the flat wake intersects
the elevator around 0–2° in the reported T6 runs. Review scripts and data:
`~/Dropbox/WhisperAero/Projects/alvarez2027-liftingline/studies/20261127-multisurface-review/`.
