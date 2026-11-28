# Spanwise Regularization

This page summarizes a study of how to regularize the nonlinear lifting line
past stall: why it is needed, the six methods we compared, their equations, and
their measured trade-offs in accuracy, robustness, and cost. **FLOWPanel keeps
two of them**: the *smooth tip blend* (the default) and *core + Glauert modes*.
All six, together with the scripts that produce every number and figure below,
are kept on the
[`llregularization-study`](https://github.com/byuflowlab/FLOWPanel.jl/tree/llregularization-study/examples/liftingline_regularization_study)
branch.

```julia
ll = pnl.LiftingLine(airfoil_distribution; ...,
                        corewidth = :auto,          # Core size (m); :auto = 0.25 × mean chord; 0 = no regularization
                        glauertmodes = 12,          # Glauert modes kept with the exact kernel
                        tipblend = (0.90, 0.97),    # Smooth tip blend (default); `nothing` = core + Glauert modes
                    )
```

The same keyword arguments are available in `run_liftingline`.

## Why regularize

The lifting line solves for the effective (swept) angle of attack
``\alpha_i`` of each stripwise element. In the strip-theory limit, the residual
of element ``i`` is ``R_i = \alpha_i - \beta_i + \kappa_i c_\ell(\alpha_i)``,
whose slope

```math
\frac{\partial R_i}{\partial \alpha_i} = 1 + \kappa_i \frac{\mathrm{d} c_\ell}{\mathrm{d}\alpha}
```

changes sign once the post-stall lift slope satisfies
``\mathrm{d}c_\ell/\mathrm{d}\alpha < -1/\kappa_i``: the residual folds over
and admits several roots (an attached, a stalled, and an unstable
intermediate one). In the coupled problem, the discrete Jacobian
``\mathbf{I} + \mathbf{K}\,\mathrm{diag}(\mathrm{d}c_\ell/\mathrm{d}\alpha)``
first loses rank through its **spanwise-alternating (grid-scale) modes**, whose
self-influence scales as ``c/\Delta y``. On an aspect-ratio-5 wing with 40
elements per semi-span this happens as soon as
``\mathrm{d}c_\ell/\mathrm{d}\alpha < -0.004``/deg, i.e., immediately past
``c_{\ell,\max}``, whereas the smooth mode needs ``-0.3``/deg. The result is the
characteristic post-stall *sawtooth*: neighboring elements alternate between
the attached (``\alpha \approx 10^\circ``) and stalled (``30``–``60^\circ``)
branches, the solution depends on the initial guess, and refining the mesh
makes it worse (deep-stall loads change with the number of elements).

Such grid-scale stall cells are not physical: the lifting line carries no
information on scales smaller than a fraction of the chord. Regularization
removes the grid-scale part of the coupling between sections while keeping the
loading at physical scales.

A related lesson concerns the nonlinear solver: without regularization, the
least-squares members of the *analysis* polyalgorithm frequently converge to
unstable roots (Jacobian eigenvalues with negative real part; a 1e-4 deg
perturbation relaxed in pseudo-time drifts tens of degrees to a different
root), whereas the *optimization* polyalgorithm returns stable roots. With
the Γ filter, both polyalgorithms converged to the same stable roots. With the
smooth tip blend, they agree in attached flow and mild stall, but in deep stall
(``|\alpha| \gtrsim 30^\circ``) the optimization polyalgorithm often lands on
other roots, with single elements far from their neighbors, while the analysis
polyalgorithm returns smooth, stable ones (at a higher cost); just past
``C_{L,\max}`` it is the analysis polyalgorithm that can stop at unstable
roots (see the docstrings of `optimization_solver` and `analysis_solver`).

## Methods

All methods modify only the self-induced velocity
``\mathbf{V}_i = \mathbf{V}_{\infty,i} + \sum_j \Gamma_j \mathbf{g}_{ij}``, where
``\mathbf{g}_{ij}`` is the influence of the effective horseshoe ``j`` on control
point ``i`` (precomputed as `Geff`). Below, ``G_0`` is the exact (singular)
influence matrix and ``\varepsilon = 0.25c`` unless stated otherwise.

### 1. No regularization

```math
\mathbf{V}_{\mathrm{ind}} = G_0\, \boldsymbol{\Gamma}
```

Exact in attached flow; sawtooth, non-unique and mesh-dependent past stall.
In FLOWPanel: `corewidth = 0`.

### 2. Gaussian filter of the circulation (removed)

The circulation is filtered along the span before it induces velocity (as in
the filtered lifting line of Martínez-Tossas & Meneveau):

```math
\mathbf{V}_{\mathrm{ind}} = G_0 F \boldsymbol{\Gamma}, \qquad
F_{jk} = \frac{e^{-(y_j-y_k)^2/\varepsilon^2}\,\Delta y_k}{\sum_m e^{-(y_j-y_m)^2/\varepsilon^2}\,\Delta y_m}
```

A Gaussian attenuates a spanwise mode of wavenumber ``k`` by
``e^{-k^2\varepsilon^2/4}``, so the alternating mode (``k = \pi/\Delta y``) is
removed once ``\varepsilon \gtrsim 1.7\Delta y``, and ``\varepsilon`` rather
than the mesh sets the smallest stall cell. It is robust, but a row-normalized
Gaussian is a *local-constant* smoother, biased by about
``(\varepsilon^2/4)\Gamma''`` wherever the circulation curves, which is
severe near the tips: the loading plateaus over ``2y/b \approx 0.85``–``0.97``
and then plunges at the last element. Varying ``\varepsilon`` along the span to
reduce this introduces a kink in the loading where the width starts to change.

### 3. Cored kernel + Glauert smooth-mode correction (kept: `tipblend = nothing`)

The induced velocity is computed with core-regularized kernels for the
grid-scale part of the circulation only:

```math
\mathbf{V}_{\mathrm{ind}} = G_\varepsilon \boldsymbol{\Gamma} + (G_0 - G_\varepsilon) P \boldsymbol{\Gamma}
= G_0 (P\boldsymbol{\Gamma}) + G_\varepsilon (\boldsymbol{\Gamma} - P\boldsymbol{\Gamma})
```

* ``G_\varepsilon`` uses Lamb–Oseen cored kernels for every vortex segment and
  semi-infinite filament (Branlard 2017, Eqs. 31.32, 31.42, 41.98): the
  singular Biot–Savart velocity is multiplied by
  ``K(r) = 1 - e^{-r^2/\varepsilon^2}``, the velocity of a Gaussian-filtered
  line vortex, where ``r`` is the distance to the filament, or to its closest
  end point when the target projects outside of it (Hoydonck's "capsule").
* ``P`` is the weighted least-squares projection of the circulation onto the
  first ``M`` Glauert modes ``\sin(k\theta)``, with ``\eta = \cos\theta`` the
  normalized arc length along the lifting line (``2y/b`` without dihedral).
  These modes vanish at the tips with the square-root behavior of the
  circulation, so smooth loadings are captured exactly while every finer mode,
  including the sawtooth, falls in the remainder ``\boldsymbol{\Gamma} - P\boldsymbol{\Gamma}``.

The smooth part of the loading thus sees the exact lifting-line kernel
(classical Glauert theory), and the remainder sees the cored kernel. This is the
analog of the subfilter correction of the filtered lifting line. A cored kernel
alone (``G_\varepsilon \boldsymbol{\Gamma}``) is the most robust option of all
(unique to machine precision with ``\varepsilon = 0.5c``) but under-predicts
the downwash of the smooth wake, overpredicting ``C_L`` by 7–10 points.

Weakness: every Glauert mode vanishes at the tip, so the outermost element is
not represented by the projection and sees mostly the cored kernel, i.e., too
little downwash. Its ``c_\ell`` is overloaded (+0.37 at ``4.2^\circ`` on the
Weber wing). On some wings this overload triggers **premature tip stall in
attached flow**: on a 10°-swept wing with 4° of dihedral (the default wing of
`run_liftingline` with modified sweep and dihedral), ``C_L`` at ``6^\circ`` is
14% low and the lift slope at ``4.2^\circ`` is 24% low. Use it only when
deep-stall robustness matters more than tip accuracy.

### 4. Smooth tip blend (kept: default)

Core + Glauert modes with the exact kernel smoothly blended back near the tips:

```math
\mathbf{V}_{\mathrm{ind}} = G_\varepsilon \boldsymbol{\Gamma} + (G_0 - G_\varepsilon) F \boldsymbol{\Gamma}, \qquad
F = P + W (I - P), \qquad W = \mathrm{diag}(w_j)
```

with ``w_j = s\big((|\eta_j| - \eta_0)/(\eta_1 - \eta_0)\big)``, ``s(x)`` the
``C^2`` smoother step (``0`` for ``x \le 0``, ``1`` for ``x \ge 1``,
``x^3(10 - 15x + 6x^2)`` in between), and ``(\eta_0, \eta_1) = (0.90, 0.97)``.

Attached-flow loading is essentially exact up to the tip (deviation from the
unregularized solution ``\le 0.009`` in ``c_\ell``, ``C_L`` within 0.4
percentage points), and robustness through stall is preserved. In deep stall
(``|\alpha| \gtrsim 35^\circ``), the region where the exact kernel is restored
can fold again: the solution shows a one-element spike where the attached tip
meets the stalled inboard wing, and the integrated loads show spikes on the
A50K27 wing between ``\pm 40^\circ`` and ``\pm 45^\circ``. A hard switch
instead of the smooth blend (exact kernel for all elements beyond a fixed
``|2y/b|``) behaves the same, with the spike pinned at the switch location.

### 5. State-dependent blend (study branch only)

The blend weight depends on each section's state instead of its position:

```math
w_j = s\!\left(\frac{\mathrm{d}c_\ell/\mathrm{d}\alpha\,(\alpha_j) - s_{\mathrm{lo}}}{s_{\mathrm{hi}} - s_{\mathrm{lo}}}\right),
\qquad s_{\mathrm{lo}} = 0.03/\mathrm{deg},\quad s_{\mathrm{hi}} = 0.07/\mathrm{deg}
```

(the lift slope is evaluated by central differences of the polar), so attached
sections see the exact kernel everywhere, tip included, and stalled sections
are regularized. The operator now depends on the solution and must be applied
inside the residual, at about 3× the cost per evaluation. Attached flow is
exact, but past stall a sawtooth reappears at the stall front: every other
element sits on the attached branch, keeps the exact kernel, and so restores
the coupling its stalled neighbors need to fold.

### 6. Neighbourhood-weighted state blend (study branch only)

The per-element weights ``v_k`` of method 5 are combined over a neighbourhood
so that an attached element next to stalled ones is also regularized:

```math
w_i = \prod_k \left[1 - e^{-(y_i - y_k)^2/\varepsilon_n^2}\,(1 - v_k)\right], \qquad \varepsilon_n = 0.25c
```

This removes the stall-front sawtooth, but the feedback between the state and
the regularization creates **spurious roots in attached flow**: a stalled tip
element regularizes its neighborhood, which overloads the tip, which keeps the
element stalled. Cold and warm starts then differ by about 0.01 in ``C_L``
below ``10^\circ``, and the Weber polars show drag spikes and a high-drag branch
past stall.

### Other variants that did not work

| Variant | Outcome |
|---------|---------|
| Γ filter with odd reflection about the tips | Removes tip-vortex leakage but reduces Γ̃ everywhere near the tip; ``C_L`` errors of 9–12% |
| Γ filter with width tapered toward the tip (``\varepsilon_i = \min(\varepsilon_0, \max(\beta d_i, \kappa \Delta y_i))``) | Accurate tip, but a kink where the taper starts; deep-stall non-uniqueness at the tip |
| Target-dependent Γ filter (each target filters only nearby sources) | Same tip error as the plain filter: the error is local, not far-field |
| Local-linear / local-quadratic (Gaussian-weighted least squares) Γ smoothers, also in the Glauert coordinate | Exact attached loading, but the one-sided fit at the tip amplifies (weights > 1, negative lobes), leaving 10–30% of the sawtooth: spurious roots and 10× slower solves |
| More Glauert modes (``M = 20``–``30``) | Smaller last-element error, larger errors and sawtooth at ``2y/b = 0.95``–``0.99`` |
| Cosine (uniform-in-``\theta``) spacing | Tiny tip elements make every scheme worse, including no regularization |
| Exact kernel for the tip element(s) only | Fixes the last element, moves the error inboard |

## Results

Weber 45° swept wing (AR 5, RAE 101) and NACA RM A50K27 flying wing, 40
elements per semi-span, optimization polyalgorithm, tolerance 1e-9, sweeps from
``0^\circ`` to ``\pm 50^\circ`` in ``0.5^\circ`` steps with each point also
re-solved from a cold start (``\alpha_i`` = geometric angle).

| Method | Weber ``C_L`` error at ``4.2^\circ`` | Outboard ``c_\ell`` error vs. no regularization | Max. cold–warm ``\Delta C_L`` past stall (Weber / A50K27) | Status |
|--------|------|------|------|------|
| No regularization | 3.3% | — | 0.077 / 0.35 | `corewidth = 0` |
| Γ filter | 2.0% | plateau + plunge (0.095 at ``2y/b < 0.99``) | 0.014 / 0.018 | removed |
| Core + 12 Glauert modes | 4.2% | last element +0.37 | **0.012 / 0.008** | `tipblend = nothing` |
| Smooth tip blend | 3.7% | **≤ 0.009** | 0.038 / 0.106 | **default** |
| State blend | 3.3% | 0 | 0.058 / 0.012 | branch only |
| Neighbourhood blend | 3.3% (non-unique) | 0 (spurious roots from cold starts) | 0.023 / 0.014 | branch only |

Cost (Weber, 80 elements, single thread; evaluation counts are deterministic,
timings are best-of-three medians):

| Method | Setup per AOA | One residual | One Jacobian | Residual evals: ``4.2^\circ`` cold / ``30^\circ`` warm |
|--------|------|------|------|------|
| No regularization | 5.7 ms | 38 µs | 0.54 ms | 55 / 351 |
| Γ filter | 6.2 ms | 39 µs | 0.53 ms | 31 / 189 |
| Core + 12 Glauert modes | 4.2 ms | ~40 µs | 0.59 ms | 21 / 182 |
| Smooth tip blend | 5.5 ms | 44 µs | 0.53 ms | 50 / 298 |
| State blend | 3.7 ms | 115 µs | 0.93 ms | 55 / 586 |
| Neighbourhood blend | 3.5 ms | 101 µs | 1.35 ms | 55 / 182 |

Methods 1–4 fold the regularization into the precomputed `Geff` and cost the
same per iteration; setup (assembling the exact and cored matrices) happens once
per geometry and angle of attack. All residuals are differentiable: the
regularized operator is linear in ``\Gamma`` and smooth in the geometry (the
capsule distance is ``C^1``), and AD derivatives through FLOWPanel match finite
differences to 7–8 digits, attached and post stall. Derivatives of the
*solution* exist only where the Jacobian is nonsingular and the solver stays on
one branch, which fails for every method at the wing-level stall folds and
wherever the solution jumps between roots; methods 5 and 6 add such jumps.

```@raw html
<center>
    <br><b>Spanwise loading (Weber wing)</b><br>
    <img src="../../assets/images/ll-regularization-loading-weber.png" alt="Pic here" style="width: 100%;"/>
    <br><br><b>Polars (Weber wing)</b><br>
    <img src="../../assets/images/ll-regularization-polars-weber.png" alt="Pic here" style="width: 100%;"/>
    <br><br><b>Polars (A50K27 wing)</b><br>
    <img src="../../assets/images/ll-regularization-polars-a50k27.png" alt="Pic here" style="width: 100%;"/>
    <br><br><b>Tip fixes tried for core + Glauert modes</b><br>
    <img src="../../assets/images/ll-regularization-tipfixes.png" alt="Pic here" style="width: 100%;"/>
</center>
```

In the A50K27 results of the study, ``\varepsilon = 0.25\,c_{\mathrm{ref}}``
with ``c_{\mathrm{ref}} = 0.2472`` m; `corewidth = :auto` uses 0.25 × the mean
geometric chord instead.

## Recommendations

* Use the default smooth tip blend for analysis and optimization in attached
  flow and through stall.
* For deep-stall sweeps where uniqueness matters more than tip loading, use
  `tipblend = nothing` (core + Glauert modes), and check the tip region.
* Keep elements narrower than about ``\varepsilon/2 \approx c/8``; coarser
  meshes leave grid-scale modes that the core cannot suppress.
* Use the optimization polyalgorithm inside optimization loops and the
  analysis polyalgorithm for analysis sweeps into deep stall; check the
  stability of a post-stall solution (eigenvalues of ``\partial\mathbf{R}/\partial\boldsymbol{\alpha}``)
  if in doubt.
* Complex-step derivatives through the nonlinear solve are unreliable unless the
  solver uses exact Jacobians: NonlinearSolve falls back to approximate
  Jacobians for complex inputs, and the imaginary part of the solution is then
  not converged. Use ForwardDiff (or ImplicitAD) instead.

## References

* Branlard, E., *Wind Turbine Aerodynamics and Vorticity-Based Methods*, Springer, 2017 (regularized vortex filaments, Sect. 31.3 and 41.8.5).
* Martínez-Tossas, L. A., and Meneveau, C., "Filtered Lifting Line Theory and Application to the Actuator Line Model," *Journal of Fluid Mechanics*, 2019.
* Glauert, H., *The Elements of Aerofoil and Airscrew Theory*, Cambridge University Press, 1926.
* Gross, A., Fasel, H. F., and Gaster, M., "Criterion for Spanwise Spacing of Stall Cells," *AIAA Journal*, 2015.
