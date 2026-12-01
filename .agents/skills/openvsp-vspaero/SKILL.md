---
name: openvsp-vspaero
description: Run OpenVSP and VSPAERO for aerodynamic comparisons, reproduce a saved wing mesh, and verify thick panel or flat vortex lattice results against FLOWPanel.
---

# OpenVSP and VSPAERO

## Run a saved geometry

On the maintainer's Linux workstation, OpenVSP 3.45.4 and VSPAERO 7.2.2 live in `/opt/OpenVSP`. The matching bindings import as `vsp` in `/usr/bin/python3` with `/opt/OpenVSP/python/openvsp/openvsp` on the Python path. Use `VSPCheckSetup()`, `VSPRenew()`, `SetVSPAEROPath()`, `ReadVSPFile()` and `Update()`. Work on a copy in a separate directory. Native output files use the model basename.

For a single wing in this release, call `SetAnalysisInputDefaults` separately for `VSPAEROComputeGeometry` and `VSPAEROSweep`. Set the geometry sets explicitly on **both** analyses. A thick exterior uses `GeomSet=SET_ALL`, `ThinGeomSet=SET_NONE`. Reverse those sets to solve the camber surface as a vortex lattice. Inspect `.vkey` for the per-surface thick flag and the solver log for the body count and geometry extents.

Select common reference area, span, chord and flow conditions before comparing coefficients. The AR 5.16 GUI demonstration initially used `Sref=100` and angles 0°, 5°, 10°. A later fixed-wake GUI run used the same reference area and a single 4° point. The aspect-ratio study uses the nominal wing planform area and a centered difference of the pressure lift `CLi` from the native `.polar` at ±0.25°. These runs require separate input decks. Check the achieved GMRES reduction for each incidence and save the deck, log and raw polar alongside the geometry.

For a steady fixed wake in OpenVSP 3.45.4, set `FixedWakeFlag=1` on `VSPAEROSweep`. OpenVSP then writes `WakeIters = 0` in the native deck even if `WakeNumIter` in the saved model still reads 5. Inspect the **executed** `.vspaero` deck. VSPAERO 7.2.2 reports `Setting WakeIters to: 0` and `Wake Iter: 1 / 1` throughout the circulation solve at each angle. The GMRES iterations solve for the surface strengths. At zero sideslip, this steady wing setup initializes the wake along the freestream for each incidence and freezes its geometry during the solve. The logged `WakeAngle_` consequently changes sign in its vertical component across ±0.25°. [OpenVSP input-deck writer](https://github.com/OpenVSP/OpenVSP/blob/OpenVSP_3.45.4/src/geom_core/VSPAEROMgr.cpp#L1460-L1467)

For a steady relaxed-wake comparison, clear `FixedWakeFlag` and set `WakeNumIter`, or change only `WakeIters` in a copy of the matched native deck. Check the numbered outer iterations at each incidence and compare the final two lift slopes in `.history`. The GMRES reduction shown for each surface solve is separate from wake convergence. At the same input convergence factor of 0.0001, this release requested a five-decade inner reduction with five wake iterations, versus seven with the fixed wake. Use `.adb` trailing-vortex coordinates to verify deformation when the load difference is small.

For a rerun from an inspected mesh and a matched deck, place `wing.vspgeom`, `wing.vkey` and `wing.vspaero` together in a working directory. Run `/opt/OpenVSP/vspaero -omp 4 wing > solver.log 2>&1` there. The last argument is the basename. Read the named `AoA` and `CLi` columns under the `Beta` header in `wing.polar`. With multiple bodies, use consistent component reference areas when converting loads. Check the selected column and the reference quantities in the deck before comparing them with FLOWPanel.

## Reproduce the maintainer's rounded NACA 0012 wing

The source model is `NACA0012-AR5.16-mesh-review-mod.vsp3` in `~/Dropbox/WhisperAero/Projects/alvarez2027-liftingline/studies/20261130-aspect-ratio/`. Read the saved model and change the physical dimensions of `XSec_1` when sweeping aspect ratio. This preserves its section and cap controls.

| OpenVSP group and parameter | Earlier thick grid | Maintainer's grid |
|---|---:|---:|
| Shape · Tess_W | 37 | 105 |
| WingGeom · LECluster, TECluster | 0.25, 0.25 | 0.10, 0.10 |
| XSec_1 · SectTess_U | 61 | 61 |
| XSec_1 · InCluster, OutCluster | 1, 1 | 1, 0.25 |
| EndCap · CapUMinOption, CapUMaxOption | flat, flat | none, round |
| EndCap · CapUMaxLength, CapUMaxStrength | 1, 0.5 | 0.5, 1 |
| EndCap · CapUMinTess | 3 | 7 |

There are 60 main-wing strips per semispan in both cases. The smaller outboard clustering factor concentrates strips near the tip. The new mesh has 52 chordwise panels per face, up from 18. Rounding the outer cap changes the geometry as well as its discretization. At nominal AR 5.16 the OpenVSP design span is 1.298448 m and the new bounding-box span is 1.313553 m. Record which span and area define the comparison. A panel-count refinement at fixed clustering and cap shape tests a different change.

On a wing in this OpenVSP version, the parameter named `CapUMinTess` controls tessellation on both ends. The maintainer used seven tessellation points for the six intervals on the round outer cap. [OpenVSP wing tessellation implementation](https://github.com/OpenVSP/OpenVSP/blob/OpenVSP_3.45.4/src/geom_core/WingGeom.cpp#L2261-L2285)

The regenerated AR 5.16 solver mesh was byte-identical to the maintainer's saved `.vspgeom`. Root-section node coordinates gave first and last chordwise intervals of 0.036 and 0.532 mm (previously 1.823 and 4.188 mm). Along the main trailing edge the first and last spanwise intervals measured 11.043 and 2.796 mm (previously 10.820 and 10.820 mm). The new full exterior has 13,706 nodes and 13,728 faces, including the cap.

All 20 rounded-wing slopes increased by 0.37–1.29% relative to the earlier square-tip results on the same nominal references. At AR 5.16 the projected area increased by 0.789%. The refined slope is 0.07482/degree on nominal area and 0.07423/degree on meshed projected area. For this zero-sideslip symmetric wing, the half-mesh result agreed with full-wing checks within 0.022% at AR 5.16 and 14. Use the study's `slope_comparison.csv` for the individual cases.

## Inspect the mesh that will be solved

Check the native `.vspgeom` for `# FACE ERROR` and `# WAKE ERROR`, including after a successful `ExecAnalysis`. With the same refined controls, OpenVSP 3.45.4 wrote 8 or 16 zero-node faces on the smaller-chord AR 5.5–14 study wings when exported in metres. Exporting a geometrically similar model in ten times larger length units recovered the same closed shell topology as AR 5.16. For these single-grid v3 files, divide only the XYZ node block by ten before using the original dimensional deck. Check wing bounds, reference dimensions, unique face vertices and opposite directed edges on each interior edge. The study's `run_refined_surface.py` implements the export and rerun. Treat this workaround as specific to the tested file format and geometries.

For an interactive review on this Linux desktop, launch the editable `.vsp3` copy with the local `vsp` executable. A transient `systemd-run --user --collect --service-type=exec` service kept the GUI independent of the terminal on this workstation. Verify the model title and rendered geometry when handing it to the maintainer.
