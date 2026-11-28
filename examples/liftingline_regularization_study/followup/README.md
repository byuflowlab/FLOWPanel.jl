# Follow-up checks (2026-11-27)

These scripts back the solver, force-evaluation, dragging-line, ground-effect and `corewidth`
findings recorded in `.agents/skills/lifting-line/SKILL.md` and in the tutorial section "Choice of
Nonlinear Solver". **Run them against FLOWPanel ≥ v2.1.0 (`master`)**, not against the `src/` of
this branch, which predates the native regularization. Run from this folder.

| Script | What it checks | Finding |
|---|---|---|
| `run_solver_force_comparison.sh` + `uf_plot.py` | Both tutorials with `analysis_solver`/`optimization_solver` × `use_Uind_for_force` true/false; polars and deep-stall roughness | `optimization_solver` jumps between roots in deep stall (tip-blend region); `use_Uind_for_force=true` amplifies that 3–7× in C_L; `analysis_solver` smooth |
| `stability_deep.jl` | Warm-started Weber sweep 0→50° with both solvers; min Re(eig) of ∂R/∂α and largest neighbor jump in α | analysis: unstable at 14–17.5°, smooth/stable in deep stall; optimization: stable near stall, ~140° jumps and 4 unstable roots in deep stall |
| `noise_check.jl data/sweep-weber-corr0.25-bl90-97-n40.csv` | Native vs. prototype (study) sweep, force evaluation true/false | Native reproduces the study's roots; the study also jumped between roots |
| `uind_diag.jl` | Location of root jumps; forces with `selfUind!`, regularized `Uind!`, exact `Uind!` | Jumps at \|2y/b\| ≈ 0.93–1.0; physical horseshoes amplify them even when regularized |
| `dragline_speed.jl` | Dragging line (k_σ = −1, n_σ = 4) at U∞ = 12–99 m/s | Effect scales as U∞³ (dimensionally inconsistent); caps deep-stall drag |
| `ground_bug.jl buggy\|fixed` | AR-8 wing in ground effect, ground parallel vs. fixed at 1° | Mirror typo (fixed in v2.1.0) under-predicted C_L ≤ 2.5%, C_D ≤ 4–15% |
| `morph_corewidth.jl` | `run_liftingline` morphed cache vs. fresh wing; AD vs FD of C_L w.r.t. chord scale | Identical to round-off after `corewidth = :auto` follows geometry; AD = FD to 9 digits |

`data/` holds the outputs used in the docs (`uf_*.csv`), the ground-effect check (`ground_*.csv`,
`ground_buggy.csv` computed before the fix), and the prototype study sweep used by `noise_check.jl`.
