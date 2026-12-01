# Papers behind FLOWPanel's lifting line

What each one contributed to the formulation, so you know where to look.

## Lifting-line theory and its modern numerical form

- **Prandtl, L.** (1918). Tragflügeltheorie. *Nachr. Ges. Wiss. Göttingen,
  Math.-Phys. Kl.*, 451–477. The original theory.
- **Glauert, H.** (1926). *The Elements of Aerofoil and Airscrew Theory*.
  Cambridge Univ. Press. Fourier (sin kθ) series of the circulation: the
  Glauert modes used by the spanwise regularization.
- **Weissinger, J.** (1947). The Lift Distribution of Swept-Back Wings. NACA
  TM 1120. Control point at 3/4 chord (lifting-surface approximation). FLOWPanel
  does *not* do this; its control points are on the bound vortex.
- **Phillips, W. F., and Snyder, D. O.** (2000). Modern Adaptation of Prandtl's
  Classic Lifting-Line Theory. *J. Aircraft* 37(4), 662–670,
  doi:10.2514/2.2649. Horseshoe vortices plus the 3D vortex lifting law at each
  section: arbitrary planforms and multiple surfaces.
- **Reid, J. T.** (2020). *A General Approach to Lifting-Line Theory, Applied to
  Wings with Sweep*. PhD thesis, Utah State Univ. The effective lifting line,
  locally straightened about each section, which removes the swept-wing
  singularity. Also jointed horseshoes.
- **Goates, C. D., and Hunsaker, D. F.** (2021). Practical Implementation of a
  General Numerical Lifting-Line Method. AIAA SciTech 2021.
- **Goates, C. D., and Hunsaker, D. F.** (2023). Modern Implementation and
  Evaluation of Lifting-Line Theory for Complex Geometries. *J. Aircraft*
  60(2), 490–508, doi:10.2514/1.C036748. Effective horseshoes for arbitrary
  sweep, dihedral and twist; swept-section frame; sweep correction of polars;
  vortex lifting law (their Eq. 41). Implemented in MachUpX
  (github.com/usuaero/MachUpX).

## Nonlinear section data and post-stall lifting line

- **Sivells, J. C., and Neely, R. H.** (1947). Method for Calculating Wing
  Characteristics by Lifting-Line Theory Using Nonlinear Section Lift Data.
  NACA TN 1269.
- **Anderson, J. D., Corda, S., and Van Wie, D. M.** (1980). Numerical Lifting
  Line Theory Applied to Drooped Leading-Edge Wings Below and Above Stall.
  *J. Aircraft* 17(12), 898–904. Heavy damping needed above stall.
- **Owens, D. B.** (1998). Weissinger's Model of the Nonlinear Lifting-Line
  Method for Aircraft Design. 36th AIAA Aerospace Sciences Meeting.
- **Mukherjee, R., Gopalarathnam, A., and Kim, S. W.** (2003). An Iterative
  Decambering Approach for Post-Stall Prediction of Wing Characteristics Using
  Known Section Data. 41st AIAA Aerospace Sciences Meeting. Multiple solutions at high α that depend
  on initial conditions.
- **Gallay, S., and Laurendeau, É.** (2015). Nonlinear Generalized Lifting-Line
  Coupling Algorithms for Pre/Poststall Flows. *AIAA J.* 53(7), 1784–1792,
  doi:10.2514/1.J053530. Γ- vs α-based coupling; artificial viscosity.
- **Chreim, J. R., et al.** (2023). Verification & Validation of Lifting Line
  α- and Γ-Formulations for 3-D Planforms under Viscous Flows. *Aeronaut. J.*
  127(1314), 1473–1490, doi:10.1017/aer.2023.9. The Γ and α comparisons also
  change the control-point and force placement. Read the tested formulations
  together when interpreting their behavior on swept quarter-chord lines.
- **Gross, A., Fasel, H. F., and Gaster, M.** (2015). Criterion for Spanwise
  Spacing of Stall Cells. *AIAA J.* 53(1), 272–275. Stall cells span several
  chords: grid-scale cells are spurious.
- **Viterna, L. A., and Janetzke, D. C.** (1982). Theoretical and Experimental
  Power from Large Horizontal-Axis Wind Turbines. NASA TM-82944,
  doi:10.2172/6763041. Extrapolation of polars to ±180°.

## Inflow-angle formulation: BEM and the filtered lifting line

- **Ning, S. A.** (2014). A Simple Solution Method for the Blade Element
  Momentum Equations with Guaranteed Convergence. *Wind Energy* 17(9),
  1327–1345, doi:10.1002/we.1636. Writing BEM in terms of the local inflow
  angle gives one bracketed residual per section with guaranteed convergence.
  This inspired the inflow-angle unknowns, and the idea that drag (tangential
  load) should drive induction too, which led to the dragging line.
- **Ning, A.** (2021). Using Blade Element Momentum Methods with Gradient-Based
  Design Optimization. *Struct. Multidiscip. Optim.* 64, 991–1014,
  doi:10.1007/s00158-021-02883-6. Why an analysis inside an optimizer must
  converge reliably and smoothly for any input.
- **Martínez-Tossas, L. A., and Meneveau, C.** (2019). Filtered Lifting Line
  Theory and Application to the Actuator Line Model. *J. Fluid Mech.* 863,
  269–292, doi:10.1017/jfm.2018.994. Gaussian-filtered vorticity and the
  subfilter correction: the analog of the regularization's G_ε + (G0 − G_ε)F.
- **Martínez-Tossas, L. A., Allaerts, D., Branlard, E., and Churchfield, M. J.**
  (2025). A Solution Method for the Filtered Lifting Line Theory. *J. Fluids
  Eng.* 147(1), 011502, doi:10.1115/1.4066296. Filtered lifting line solved in
  terms of the local flow angle (their Algorithm 1), by analogy with Ning's BEM.
  This is the direct source of FLOWPanel's inflow-angle formulation, which
  generalizes it to swept and dihedral wings through effective horseshoes.

## Regularized vortex kernels

- **Branlard, E.** (2017). *Wind Turbine Aerodynamics and Vorticity-Based
  Methods*. Springer. Regularized vortex segments and semi-infinite filaments
  (Eqs. 31.32, 31.42), Lamb–Oseen / Gaussian cores (41.98), and the
  "capsule" distance of van Hoydonck for finite segments.

## Solvers, AD and validation

- **Goodman, A., and Brewer, J. D.** (1948). [NACA TN 1669](https://ntrs.nasa.gov/citations/19930082295).
  Isolated NACA 0012 wings at AR 1.34, 2.61 and 5.16 and sweep angles
  0°, 45° and 60°. Fig. 2 gives the planforms, Fig. 5 the measured lift
  slopes, and Table I the Reynolds numbers. The authors used 0.105/deg as
  the representative section slope for their Weissinger calculations.
- **Polhamus, E. C.** (1949). [NACA TN 1862](https://ntrs.nasa.gov/citations/19930082534).
  Eqs. (1)–(4) and Fig. 1 compare classical lifting line, finite-chord
  corrections, and Krienes' lifting-surface results for elliptic wings.
- **Pal, A., et al.** (2025). NonlinearSolve.jl: High-Performance and Robust
  Solvers for Systems of Nonlinear Equations in Julia. *ACM TOMS*. The
  polyalgorithms.
- **Ning, A., and McDonnell, T.** (2023). Automating Steady and Unsteady
  Adjoints: Efficiently Utilizing Implicit and Algorithmic Differentiation.
  arXiv:2306.15243. ImplicitAD.jl.
- **Martins, J. R. R. A., and Hwang, J. T.** (2013). Review and Unification of
  Methods for Computing Derivatives of Multidisciplinary Computational Models.
  *AIAA J.* 51(11), 2582–2599, doi:10.2514/1.J052184.
- **Revels, J., Lubin, M., and Papamarkou, T.** (2016). Forward-Mode Automatic
  Differentiation in Julia. arXiv:1607.07892.
- **Weber, J., and Brebner, G. G.** (1958). Low-Speed Tests on 45-deg Swept-Back
  Wings, Part I. ARC R&M 2882. Weber validation case.
- **NACA RM A50K27** (1951). Flying-wing model with 36° sweepback and NACA
  64₁-612 sections. A50K27 validation case.
- **Sharpe, P. D.** (2021). AeroSandbox (MIT MS thesis) and NeuralFoil:
  comparison code and the A50K27 section polar.

## Multi-surface validation

- **Shah, S. H. R.** (2023). [Aerodynamics of Wings in Tandem at Low Reynolds Numbers](https://auetd.auburn.edu/handle/10415/9101).
  Figs. 2.12–2.14 and 6.6–6.7 give balance uncertainty, isolated behavior
  and two-way changes in lift with incidence, stagger and gap.
- **Silverstein, A., Katzoff, S. and Bullivant, W. K.** (1939).
  [Downwash and Wake Behind Plain and Flapped Airfoils](https://ntrs.nasa.gov/citations/19930091726), NACA TR 651.
  Independent measurements of the downwash angle and wake characteristics at
  downstream stations. The companion TR 648 presents design charts.
- **Scherrer, M.** (2008), [Jibe2 model aerodynamic prediction workshop](https://sailplane-matscherrer.blogspot.com/2008/01/model-aerodynamic-prediction-workshop.html);
  [flow5 model comparisons](https://flow5.tech/docs/flow5_doc/Validation/Jibe2.html) (2020).
  Full-airframe benchmark with propeller off, balance loads, and comparisons
  with fuselage, viscous and wake modeling variants.
