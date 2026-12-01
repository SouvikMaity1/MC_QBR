#!/bin/bash
#SBATCH -J zpe_pimd
#SBATCH -p dgx_all
#SBATCH -N 1
#SBATCH --ntasks=16
#SBATCH -t 72:00:00
#SBATCH -o pimd_%j.out
# Step 5: PIMD reference (i-PI server + several pw.x clients sharing the beads).
# usage: sbatch run_pimd.slurm <seed> <isotope>      (submit from pimd/)
# Restart after a time limit: i-PI writes RESTART in the run folder; rerun with "i-pi RESTART".
source ../env.sh
SEED=${1:-1}; ISO=${2:-H}; NCLIENT=4; NPC=$(( NPROC / NCLIENT ))
python make_pimd_inputs.py --seed $SEED --isotope $ISO
cd pimd_${ISO}_${SEED}
if [ -f RESTART ]; then i-pi RESTART > ipi.log 2>&1 & else i-pi input.xml > ipi.log 2>&1 & fi
sleep 20
for c in $(seq 1 $NCLIENT); do
  mkdir -p client_$c; ( cd client_$c && cp ../pw_ipi.in . && \
    ${MPI/\{nproc\}/$NPC} $PW --ipi pimd_${ISO}_${SEED}:UNIX -in pw_ipi.in > pw.out 2>&1 ) &
done
wait
