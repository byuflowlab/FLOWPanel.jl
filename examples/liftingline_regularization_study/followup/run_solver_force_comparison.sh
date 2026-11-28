#!/bin/bash
# Solver × force-evaluation comparison of the Weber and A50K27 tutorials
# (2 solvers × `use_Uind_for_force` true/false × 2 wings), as published in the
# tutorial section "Choice of Nonlinear Solver".
#
# USAGE: bash run_solver_force_comparison.sh /path/to/FLOWPanel   (checkout of master, ≥ v2.1.0)
# Writes data/uf_<wing>_<solver>_<true|false>.csv; then run `python3 uf_plot.py`.
# Runtime: ~1 min each with optimization_solver, ~2 min for A50K27 with analysis_solver.
set -e
REPO=${1:?"path to a FLOWPanel checkout (master, >= v2.1.0)"}
mkdir -p data
for w in weber a50k27; do
  for s in analysis optimization; do
    for u in true false; do
      f=uf_${w}_${s}_${u}.jl
      sed -e "s/^save_outputs *= *true/save_outputs = false/" \
          -e "s/^solver *= *pnl\.\(analysis\|optimization\)_solver/solver = pnl.${s}_solver/" \
          -e "s/^use_Uind_for_force *= *\(true\|false\)/use_Uind_for_force = $u/" \
          "$REPO/examples/liftingline_$w.jl" > $f
      printf '\nimport CSV\nCSV.write("data/uf_%s_%s_%s.csv", wingpolar)\n' $w $s $u >> $f
      MPLBACKEND=Agg julia --threads=4 $f > log_${f%.jl}.txt 2>&1
      echo "$f: $(grep -h 'uccess rate' log_${f%.jl}.txt | tr '\n' ' ')"
    done
  done
done
