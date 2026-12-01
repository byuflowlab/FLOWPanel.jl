# FLOWPanel.jl

Three-dimensional panel method and nonlinear lifting-line solver for low-speed
aerodynamics, written in Julia. Open source (MIT), jointly developed by Whisper
Aero and the BYU FLOW Lab. Documentation: https://flow.byu.edu/FLOWPanel.jl/dev/

This file is the shared instruction set for coding agents (Codex reads
`AGENTS.md`; Claude Code reads `CLAUDE.md`, which imports this file). Skills live
in `.agents/skills/` (`.claude/skills` is a symlink to it), in the common
`SKILL.md` format, so both agents see the same ones.

## Vision

Everything in FLOWPanel is meant to run **inside a gradient-based optimization
loop**. Two requirements follow, and every change is judged against them:

1. **Fast.** Low allocation, type stable, threaded where it pays, precomputed
   and cached where the geometry does not change, in-place `!` functions with
   preallocated buffers in hot loops.
2. **Differentiable and robust.** Every function from geometry to forces must
   accept dual numbers (ForwardDiff, ReverseDiff) and complex numbers (complex
   step), be smooth in its inputs, and return a converged, unique answer for
   *any* input an optimizer may send (line searches, off-design constraints,
   post-stall points), not only for well-behaved analysis sweeps.

A feature that is accurate but breaks AD, allocates in the inner loop, or fails
past stall is not finished.

## What is in the package

| Model | Where | What it solves |
|---|---|---|
| **Panel method** | `src/FLOWPanel_*.jl` | Potential flow around arbitrary 3D bodies by boundary elements. Non-lifting bodies (constant source or doublet panels), lifting bodies (vortex rings with a rigid wake shed from trailing edges), multiple bodies. Inviscid, incompressible. |
| **Lifting line** | `src/liftingline/` | Nonlinear lifting line with 2D polars (viscous drag, stall): inflow-angle formulation, effective horseshoes (Reid / Goates–Hunsaker), spanwise regularization, dragging line, polyalgorithm nonlinear solver, AD and adjoint derivatives. Main focus of current development. |
| **FMM solver** (experimental) | `src/FLOWPanel_fmm.jl`, `src/fmm/` | Matrix-free panel solve through FastMultipole.jl, loaded only when FastMultipole is in the environment. |

Panel-method linear solvers: backslash, LU (`solve_ludiv!`, reusable
factorization), GMRES (Krylov.jl), least squares for watertight vortex-ring
meshes (`RigidWakeBody{VortexRing, 2}`), CPU threads, GPU arrays
(`GPUArray=CUDA.CuArray{Float32}`). Geometry: lofts, bodies of revolution,
space transformations (GeometricTools.jl), and imported meshes (OpenVSP,
Gmsh, Meshes.jl).

## Skills to load

- `lifting-line`: formulation, assumptions, limitations, numerics past stall
  (non-uniqueness, regularization, dragging line, solvers), the
  `remorph!`/cache sequence, and the papers it builds on. **Load before touching
  anything under `src/liftingline/` or interpreting a lifting-line result.**
- `automatic-differentiation`: how to write Julia code that ForwardDiff,
  ReverseDiff, ImplicitAD and the complex step can differentiate (smoothness,
  generic types, `abs`, `norm`, conjugate transpose, solvers). Load before
  writing or changing any numerical code.
- `panel-method`: the panel-method formulations, elements, bodies and linear
  solvers in FLOWPanel, and what to watch for.
- `fast-multipole`: the FMM algorithm and its settings, and the state of the
  experimental FMM solver here.
- `openvsp-vspaero` covers external solver runs, wing mesh refinement and
  coefficient comparisons using OpenVSP and VSPAERO.

## Environment and commands

- Julia ≥ 1.10 (README); currently run with 1.12.
- Tests: `julia --project -e 'using Pkg; Pkg.test()'`, or one file directly,
  e.g. `julia test/runtests_liftingline.jl` (the lifting-line files are the
  relevant ones for most work; `runtests_liftingline_optimization.jl` checks
  AD against finite differences and complex step and takes a few minutes).
- Examples: `examples/*.jl` are the scripts behind the tutorials. The tutorial
  pages `docs/src/examples/*.md` are **generated** from
  `docs/src/generate_examples_*.jl`, which splice in the example code: edit the
  generator, then regenerate; do not edit the `.md` by hand.
- Doc figures live in `docs/src/assets/images/` (`docs/resources/images` is a
  symlink to it); examples write there when `save_outputs = true`.
- Visualization: VTK output through `save(...)`, opened with ParaView.
- Plotting in examples uses PythonPlot (loaded on demand through Requires).

## Conventions

- Follow the surrounding style: file header blocks, `# ---- SECTION ----`
  separators, docstrings on public functions with the equation they implement,
  `# NOTE:` for non-obvious choices, aligned keyword arguments with a comment
  on each (see `run_liftingline`).
- Element types and number types are parameters (`LiftingLine{R}`,
  `AbstractBody{E, N}`); struct fields that can depend on design variables
  must be typed by the number type parameter `R`, never `Float64`.
- Keep kernels in-place (`f!(out, ...)`) with an allocating wrapper; avoid
  temporaries in loops (no slicing without `view`, no `[a; b]` concatenation,
  no global variables in hot code). Check `@allocated` and `@code_warntype`
  on new hot paths.
- New numerics come with a test that compares to an exact or reference result
  and, for anything that feeds forces, an AD-vs-finite-difference check.
- Defaults matter: tutorials, examples and tests use the recommended settings,
  so a new option either becomes the default everywhere (with updated
  references and figures) or stays opt-in and documented.

## Working with the maintainer

- Modeling decisions (formulation, defaults, what to keep or remove) belong to
  the maintainer: lay out options with evidence (plots, numbers, costs) and
  ask. Implementation details are yours.
- Report results with numbers and how they were produced; say what was not
  verified; retract a wrong claim explicitly.
- Commit or push only when asked; work on a branch, never on `master`.
- Studies and throwaway scripts go outside the package (or on a study
  branch, as `llregularization-study` does), not in `src/` or `examples/`.
