#!/bin/bash
# ============================================================================================
# EDIT THIS FILE ONCE for your cluster. Every job script sources it.
# (Copy the module lines from your working QE job script, e.g. the one you use for NiSi.)
# ============================================================================================
# module purge
# module load quantum-espresso/7.x          # <-- your QE 7.0 / 7.5 module or build
# module load python/3.x                    # <-- python with numpy, scipy, matplotlib, ase>=3.23
# source ~/venvs/zpe/bin/activate           # <-- or a conda/venv environment

export PKG=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)   # this package's folder
export PW="pw.x"                            # full path if pw.x is not on PATH (e.g. ~/q-e-qe-7.5/bin/pw.x)
export MPI="mpirun -np {nproc}"             # or "srun -n {nproc}"; {nproc} is filled in by the driver
export NPROC=${SLURM_NTASKS:-4}             # MPI ranks for pw.x
export PSEUDO_DIR="$PKG/pseudo"
export PSEUDO="H.pbe-rrkjus_psl.1.0.0.UPF"  # SSSP-efficiency hydrogen (see README step 0)
export ECUT=60                              # set from step 1 (convergence test)
export NMOL=32                              # molecules in the production cell
export OMP_NUM_THREADS=1
