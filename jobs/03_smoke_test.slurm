#!/bin/bash
#SBATCH -J zpe_smoke
#SBATCH -p dgx_all
#SBATCH -N 1
#SBATCH --ntasks=8
#SBATCH -t 02:00:00
#SBATCH -o smoke_%j.out
# Step 3: 40-step test of both methods in socket mode, then file mode for comparison.
# Checks: runs finish, energy is conserved, and reports the wall time per step.
source ../env.sh
cd "$PKG"
COMMON="--backend qe --nmol $NMOL --steps 40 --seed 99 --ecut $ECUT --pseudo $PSEUDO --pseudo_dir $PSEUDO_DIR
        --pw_command $PW --nproc $NPROC --curve_file $PKG/shared/h2_curve_qe.npy --ckpt_every 0"
for mode in socket file; do
  python zpe_mcband.py $COMMON --mpi_command "$MPI" --qe_mode $mode --compare --outdir smoke_$mode
done
