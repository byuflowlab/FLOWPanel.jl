---
name: automatic-differentiation
description: How to write Julia code that ForwardDiff, ReverseDiff, ImplicitAD and the complex step can differentiate correctly and fast — generic number types, smoothness (abs, max, branches, sqrt at zero), complex-step pitfalls (abs, norm, dot, adjoint ' conjugation, atan, comparisons), differentiating through nonlinear solvers, caches per number type, and how to verify derivatives. Use before writing or changing any numerical code in FLOWPanel, and when a derivative disagrees with finite differences.
---

# Automatic differentiation in FLOWPanel

FLOWPanel is meant to run inside gradient-based optimization, so every path from
inputs (geometry, angles, freestream) to outputs (forces, moments) must
propagate derivatives. This file accumulates what has worked and what broke.
**Add to it** when you learn something new (with the date and the symptom).

## 1. Methods and when to use each

| Method | How | Use for | Caveats |
|---|---|---|---|
| ForwardDiff (dual numbers) | `ForwardDiff.Dual` carries partials through every operation | Few inputs (≲ 20–50), Jacobians inside Newton solvers, stability derivatives | Cost ∝ number of partials; every type must be generic |
| ReverseDiff (tape) | Records operations on `TrackedReal`s, plays them back | Many inputs, few outputs | Mutation of preallocated `Float64` arrays breaks it; taping through solver iterations is slow; compiled tapes assume fixed control flow |
| ImplicitAD | Wraps a solve so AD never sees its iterations; applies the implicit function theorem at the converged state | Any nonlinear or linear solve inside an optimization (adjoint in reverse mode) | Needs the residual function; the solution must be converged and the Jacobian ∂R/∂y nonsingular |
| Complex step | f(x + ih), derivative = imag(f)/h with h ~ 1e-30 | **Verification** of derivatives to machine precision, no subtractive cancellation | Breaks silently on any non-analytic operation (see §3) |
| Finite differences | central, step sweep | Reference when nothing else works | Step-size error; noisy through iterative solvers unless tolerance ≪ step |

ImplicitAD (Ning & McDonnell 2023): dy/dx = −(∂R/∂y)⁻¹ ∂R/∂x, partials by AD;
one linear solve per input direction (forward) or per output (reverse). It lets
any solver, including non-AD-compatible ones, be used inside the optimizer, and
its cost does not depend on the number of solver iterations.

## 2. Generic number types (the usual cause of `MethodError`s)

- Never hard-code `Float64` in a type that can hold design-dependent values.
  Parametrize: `struct LiftingLine{R<:Number, ...}` with fields `::R`,
  `::Vector{R}`, `::Array{R,3}`. Symptom of a miss:
  `MethodError: no method matching Float64(::ForwardDiff.Dual{...})` when a
  Dual is assigned into a `Float64` field or array (2026-11: `corewidth::Float64`
  broke ForwardDiff through the regularization; fixed with `corewidth::R`).
- Buffers: `similar(x)`, `zeros(eltype(x), n)`, `zero(T)`, `one(T)`, or a
  promoted type `T = promote_type(eltype(a), eltype(b))`; not `zeros(n)`.
- Caches: key preallocated objects by number type (as `run_liftingline` does
  with `cache["ll"][NumType]`), because each Dual tag, each chunk size and
  `Complex{Float64}` is a different type.
- Constants that are truly constant (integers, mode counts, flags,
  tolerances) can stay `Int`/`Float64`.
- Literals: `2*x`, `x/2` are fine; `Float64(x)` or `convert(Float64, x)` on a
  variable is a bug.
- Use `ForwardDiff.value` (or `real` for complex) only for decisions that
  should not be differentiated (choosing a branch, a tolerance, an index),
  never for values that feed the output.

## 3. Complex step: non-analytic functions drop the imaginary part

The complex step works only if every operation is the analytic continuation of
its real version. Julia's defaults for complex numbers are *mathematically*
correct for complex analysis but **not** analytic continuations:

| Operation | Problem | Use instead |
|---|---|---|
| `abs(z)` | modulus √(x²+h²): real, imaginary part lost | `x < 0 ? -x : x` (with real-part comparison, below), or `sqrt(x^2)` if x ≠ 0 |
| `norm(v)` | √(Σ abs2): real | `sqrt(v[1]^2 + v[2]^2 + v[3]^2)` or `sqrt(sum(v .^ 2))` |
| `abs2(z)`, `conj(z)`, `real`, `imag`, `angle` | not analytic | avoid on perturbed values |
| `dot(a, b)` | conjugates the first argument | `sum(a .* b)` or `transpose(a) * b` |
| `A'` (adjoint) | **conjugate** transpose | `transpose(A)` or `permutedims(A)` |
| `atan(y, x)` | not defined for `Complex` | FLOWPanel overloads `Base.atan(::Complex, ::Complex)` (`optimization.jl`) |
| `<`, `>`, `max`, `min`, `clamp`, `sort` | not defined for `Complex` | FLOWPanel overloads `isless` to compare real parts; this covers `<` and `>` but not every function |
| `hypot`, `sign`, `floor`, `round` | non-analytic | avoid on perturbed values |

Examples from this code base: `calc_Freg!` used `abs(eta)` (→ `eta < 0 ? -eta : eta`),
`norm` of element lengths (→ `sqrt(sum of squares)`), and `B'` in the
projection (→ `transpose(B)`). Each one silently zeroed or corrupted the
complex-step derivative, with no error (2026-11).

Note: these rewrites are fine for ForwardDiff too, except at exactly zero (§4).

## 4. Smoothness

Gradient-based optimizers need C¹ functions (C² helps), and AD returns the
derivative of the branch taken, so kinks and jumps lead to wrong or useless
gradients without any warning.

- `abs`, `max`, `min`, `clamp`, `if x > a` on input-dependent values: use
  smooth versions (`FLOWMath.abs_smooth(x, δ)`, `ksmax`, `sigmoid_blend`)
  where the kink can be visited; e.g. `abs_smooth(cosd(φ), 0.01)` and the
  strip area in the lifting-line residual.
- `sqrt` at 0 (e.g. `norm` of a zero vector, distance from a point to
  itself) has an infinite derivative, so the partials come out NaN. Guard
  before the call (`r2 < tiny ? zero : sqrt(r2)`), and make sure the guarded
  value is constant or smooth there.
- Interpolation: use smooth splines (Akima via FLOWMath) rather than linear
  interpolation for anything an optimizer differentiates (polars, geometry).
- Piecewise blends: use a C² smoother step, x³(10 − 15x + 6x²), rather than
  linear ramps (the regularization's tip blend does).
- A blend or switch that depends on the *solution state* (not only the
  geometry) can create new roots and branch jumps. Keep operators
  state-independent where possible.

## 5. Through nonlinear solvers

- Differentiating through the iterations (dual numbers in the solver) works
  with solvers that accept them (NonlinearSolve's Simple* kernels, Broyden,
  Klement, Newton with ForwardDiff Jacobians). The derivative converges with
  the primal: tie the optimizer tolerance to the solver tolerance (~5e-5 has
  been used).
- Complex step through NonlinearSolve is **unreliable**: for complex inputs it
  falls back to approximate (finite-difference or other) Jacobians, and the
  imaginary part of the solution is then not converged even when the real part
  is. ReverseDiff `GradientConfig` also fails for complex inputs. In FLOWPanel
  the complex-step test uses the unregularized lifting line, where the solve is
  short enough to converge, and the reference for the regularized model is
  central finite differences (2026-11).
- Derivatives of a solution exist only on a smooth branch with a nonsingular
  Jacobian. At folds (stall), or when the solver lands on a different root
  for a perturbed input, every method gives nonsense. Regularize the model so
  roots are unique.
- Prefer ImplicitAD in optimization: it removes iteration noise and the cost
  of dual arithmetic through every iteration.

## 6. Performance with AD

- Dual arithmetic costs ~(1 + number of partials)× per operation; the chunk
  size caps the partials per pass. Seed only what you need (stability
  derivatives seed α and β as one Dual with two partials).
- Type instability is worse with Duals (allocations per operation). Check
  `@code_warntype` with Dual inputs, not only Float64.
- ReverseDiff: avoid scalar loops writing into arrays; ImplicitAD keeps the
  tape out of solver iterations.

## 7. Verifying derivatives (do this for every change that feeds outputs)

1. Central finite differences with a step sweep (e.g. 1e-4…1e-8 relative);
   pick the plateau. With an iterative solver, its tolerance must be far
   below the step times the derivative.
2. ForwardDiff vs FD: expect 6–8 matching digits (FLOWPanel lifting line:
   7–8, attached and post stall).
3. Complex step (h = 1e-30) where the path is analytic and the solver
   converges the imaginary part: should match ForwardDiff to ~1e-12.
4. Test attached and post-stall states, and a geometry input (chord, twist,
   sweep) as well as an operating input (α, β).
5. Test file: `test/runtests_liftingline_optimization.jl` (stability
   derivatives by ForwardDiff vs. central FD, complex step vs. ForwardDiff on
   the unregularized model, and max-L/D optimizations through SNOW/IPOPT).
   ReverseDiff and ImplicitAD are not covered by tests yet: add a check when
   you rely on them.
