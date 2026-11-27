# Lifting-line spanwise regularization study

Prototype implementations and scripts behind the regularization comparison in
the FLOWPanel docs ("Lifting Line → Spanwise Regularization"). This branch keeps
**all** methods that were studied, including the two that were not adopted in
the main code:

| Scheme key           | Method                                                         | In main code |
|----------------------|----------------------------------------------------------------|--------------|
| `none`               | No regularization                                              | yes (`corewidth = 0`) |
| `uniform`            | Gaussian filter of Γ (local-constant smoother), width 0.25c     | removed |
| `corr0.25-g12`       | Cored kernel (ε = 0.25c) + 12-mode Glauert smooth-part correction | yes (`tipblend = nothing`) |
| `corr0.25-bl90-97`   | Same + smooth tip blend between 2y/b = 0.90 and 0.97          | yes (default) |
| `state-b`            | Same, with a per-element, lift-slope-dependent blend           | **only here** |
| `nbr0.25`            | Same, with a neighbourhood-weighted (ε_n = 0.25c) state blend  | **only here** |

`common.jl` implements every scheme on top of FLOWPanel at the commit of this
branch by overriding `calc_Geff!` (precomputed schemes) and `calc_residuals!`
(state-dependent schemes); it also contains many exploratory variants
(local-polynomial filters, tip zones, other mode counts, cosine meshes, ...)
that are documented in the docs page.

## Running

```bash
./run_all.sh          # all results + figures (about 15-30 min on a workstation)
```

Individual pieces:

```bash
julia linear.jl none corr0.25-bl90-97          # attached-flow accuracy (Weber)
julia dists.jl weber state-b                   # post-stall spanwise distributions
julia sweep.jl a50k27 nbr0.25 40               # +/-50 deg sweep, 40 elements/semi-span
MESH=cosine julia sweep.jl weber none 40       # same with cosine spacing
julia validate.jl                              # check the custom kernel against FLOWPanel's
python3 plot_final.py                          # loading + polar comparison figures
```

Outputs go to `out/`.
