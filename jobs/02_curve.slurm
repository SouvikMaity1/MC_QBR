#!/bin/bash
#SBATCH -J zpe_curve
#SBATCH -p dgx_all
#SBATCH -N 1
#SBATCH --ntasks=8
#SBATCH -t 01:00:00
#SBATCH -o curve_%j.out
# Step 2: shared isolated-H2 reference curve at the chosen ECUT (edit ECUT in env.sh first).
source ../env.sh
cd "$PKG" && CURVE_DIR="$PKG/shared" python setup/make_curve.py
