#!/bin/bash
# Regenerate every result and figure of the lifting-line regularization study.
# Run from this folder. Requires Julia (FLOWPanel at the commit of this branch)
# and Python 3 with numpy and matplotlib. Uses one Julia process per case.
set -e
cd "$(dirname "$0")"
mkdir -p out
SCHEMES="none uniform corr0.25-g12 corr0.25-bl90-97 state-b nbr0.25"

# Attached-flow accuracy and spanwise loading at the Weber experimental angles
julia --threads=2 linear.jl $SCHEMES

# Post-stall spanwise distributions (Weber, 16/20/30/40 deg)
for s in $SCHEMES; do julia --threads=2 dists.jl weber $s > out/dsum-$s.txt & done; wait

# Full +/-50 deg sweeps with cold-start re-solves and Jacobian eigenvalues (both wings)
for w in weber a50k27; do for s in $SCHEMES; do
    julia --threads=2 sweep.jl $w $s 40 | tail -1 >> out/summary.txt &
done; done; wait

# Cost benchmark (single thread)
julia --threads=1 bench.jl > out/bench.txt

# Figures
python3 plot_final.py
