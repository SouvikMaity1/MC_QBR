#!/bin/bash
#SBATCH -J zpe_conv
#SBATCH -p dgx_all
#SBATCH -N 1
#SBATCH --ntasks=8
#SBATCH -t 04:00:00
#SBATCH -o conv_%j.out
# Step 1: cutoff convergence (isolated H2 bond scans + dense-cell forces). Submit from jobs/.
source ../env.sh
cd "$PKG/setup"
python make_convergence_inputs.py --pseudo "$PSEUDO" --pseudo_dir "$PSEUDO_DIR" --nmol $NMOL
cd conv
for f in *.in; do
  [ -f "${f%.in}.out" ] && grep -q "JOB DONE" "${f%.in}.out" && continue
  ${MPI/\{nproc\}/$NPROC} $PW -in "$f" > "${f%.in}.out"
done
cd .. && python parse_convergence.py | tee convergence_report.txt
