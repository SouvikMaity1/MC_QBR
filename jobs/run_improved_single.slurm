#!/bin/bash
#SBATCH -J qe_mcqbr
#SBATCH -p dgx_all
#SBATCH -N 1
#SBATCH --ntasks=8
#SBATCH -t 24:00:00
#SBATCH -o improved_%j.out
# ============================================================================================
# ONE run of the "improved software": Quantum ESPRESSO + MC-QBR.
# You do NOT start pw.x yourself. zpe_mcband.py starts pw.x (with $MPI and $NPROC ranks),
# sends it the atomic positions every step, receives the forces, moves the atoms (velocity
# Verlet) and applies the MC-QBR band reflections and quantum jumps in between.
#
# usage (from jobs/):   sbatch run_improved_single.slurm [seed] [isotope] [steps]
#   e.g.                sbatch run_improved_single.slurm 1 H 20000
# Prerequisites: steps 0-2 of the README (env.sh edited, pseudopotential, shared/h2_curve_qe.npy).
# Same run WITHOUT the correction (traditional, for comparison): change --method mcband to qct.
# ============================================================================================
source ../env.sh
cd "$PKG"
SEED=${1:-1}; ISO=${2:-H}; STEPS=${3:-20000}
python zpe_mcband.py \
    --backend qe --qe_mode socket \
    --method mcband \
    --isotope $ISO --seed $SEED --nmol $NMOL \
    --steps $STEPS --dt_fs 0.25 --record_every 1 --traj_every 20 \
    --ckpt_every 200 --restart 1 \
    --ecut $ECUT --pseudo $PSEUDO --pseudo_dir $PSEUDO_DIR \
    --pw_command $PW --mpi_command "$MPI" --nproc $NPROC \
    --curve_file $PKG/shared/h2_curve_qe.npy \
    --outdir runs/mcband_${ISO}_${SEED}
