---
name: fast-multipole
description: The fast multipole method (FMM) for panel and vortex kernels — the algorithm (P2M, M2M, M2L, L2L, L2P, P2P), the settings (expansion order p, leaf size ncrit, separation θ) and their speed/accuracy trade-offs, regularized kernels in the far field, matrix-free GMRES, how to tune and verify, and the state of FLOWPanel's experimental FastMultipole.jl solver (src/FLOWPanel_fmm.jl, src/fmm/). Use before working on the FMM solver, when a large panel problem is too slow or too big for a dense solve, or when an FMM result looks inaccurate.
---

# Fast multipole method

## 1. Why and when

A dense panel solve stores N² influence coefficients (8N² bytes: 30k panels ≈
7 GB) and costs O(N²) to assemble and O(N³) to factorize. The FMM evaluates
all N-body interactions (velocity or potential at every control point due to
every panel) in O(N) without storing the matrix, so the system is solved
matrix-free with a Krylov method (GMRES), one FMM evaluation per iteration.
Worth it when N is large (≳ 10⁴) or memory is the limit; below a few thousand
panels a dense LU usually wins, especially when its factorization is reused.

## 2. The algorithm

Sources and targets are grouped in an octree.

1. **P2M**: multipole expansion of each leaf's sources; **M2M**: translate up
   the tree.
2. **M2L**: multipoles of well-separated cells → local expansions of target
   cells; **L2L**: translate down; **L2P**: evaluate at the targets.
3. **P2P**: direct (exact) sums between nearby cells: the **near field**.

The error is set by the expansion order p and the separation criterion. A
Barnes–Hut treecode skips the local expansions (M2P directly), O(N log N).

**Near-field accuracy for panels.** Expansions represent point-like sources;
a panel close to a target must be integrated exactly (its analytic kernel),
so it has to be in the near field. Separation criteria based on the panel's
bounding radius take care of this, but small leaves can still push close pairs
into the far field.

**Regularized kernels** (cored vortices, Gaussian blobs): expansions represent
the singular kernel. Pairs closer than a few cores must be in the near field,
or a body crossing a cell boundary jumps between the two kernels (a
separation criterion of φ = 0.5 allowed a 26% velocity jump in a VPM code;
φ = 0.3 kept it under 1%).

## 3. Settings

| Setting | Effect | Guidance |
|---|---|---|
| `p` (expansion order) | accuracy; M2L cost ~p⁴ (or p³ with rotations) | 4–8 for low/mid fidelity, ≥ 10–12 for high; p = 10 has been 3–10× more accurate than 8 for 1–1.9× the cost |
| `ncrit` / leaf size | near/far balance | small leaves on CPU (~10–50); larger on GPU near fields (hundreds) |
| `θ` (multipole acceptance) | far-field acceptance; smaller θ → more near field and M2L | 0.4–0.6 |

Within a GMRES solve, the FMM error acts like an inexact mat-vec: the
attainable residual is limited by it, so match the GMRES tolerance to the FMM
accuracy (no point asking 1e-10 of a 1e-5 FMM).

## 4. Tuning and verifying

1. **Reference**: dense mat-vec (small N) or a tight FMM (θ = 0.3, p = 12) on
   the same state.
2. **Sweep** `ncrit` and `p` on a representative case; time the mat-vec and
   compare the error of velocity (and of the solved strengths and loads).
3. Pick the cheapest setting with acceptable load error; repeat for a new
   machine or resolution.
- Never compute a small difference of two FMM sums (e.g. a finite difference
  across two evaluations): it falls below the FMM error and becomes noise.
  Differentiate the kernel instead.
- A NaN position can make a tree build loop forever: guard inputs.
- Profile before tuning: tree builds, buffer allocation and the near field
  dominate as often as M2L.
- AD through an FMM is expensive (duals in every expansion). Prefer implicit
  differentiation of the linear solve (`ImplicitAD.implicit_linear`), where
  the adjoint system is solved with the same matrix-free operator.

## 5. State in FLOWPanel

- `src/FLOWPanel_fmm.jl` (wrapper module `FMM`, `solvefmm(body::AbstractBody{VortexRing},
  Uinfs, Das, Dbs, ...)`) and `src/fmm/` (panel types for FastMultipole,
  kernels, LU and Krylov (`IterativeSolver`, `FastLinearOperator`) solvers, VTK
  output). Loaded through Requires **only if FastMultipole is in the active
  environment**; FastMultipole is not a dependency in `Project.toml` (commented
  out with a pinned revision).
- Experimental: the work lives on branch `fastmultipole-mvp`. The README lists
  "no fast multipole method" as a current limitation. Check what the branch
  supports and run `test/test_fmm*.jl` before relying on it.
- The lifting line does not need an FMM: N is small (tens to hundreds of
  elements) and its dense `Geff` mat-vec is precomputed.

Reference implementation: FastMultipole.jl (byuflowlab). Settings vocabulary
above follows it (`p` = expansion order, `ncrit`/leaf size, `θ` = multipole
acceptance criterion).
