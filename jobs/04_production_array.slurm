#!/bin/bash
#SBATCH -J zpe_prod
#SBATCH -p dgx_all
#SBATCH -N 1
#SBATCH --ntasks=8
#SBATCH -t 48:00:00
#SBATCH --array=0-31
#SBATCH -o prod_%A_%a.out
# Step 4: production. 32 tasks = 2 methods x 2 isotopes x 8 seeds, 5 ps each (20000 steps of 0.25 fs).
# Every task restarts from its own checkpoint, so simply resubmit this script if the time limit hits.
source ../env.sh
cd "$PKG"
METHODS=(qct mcband); ISOS=(H D)
i=$SLURM_ARRAY_TASK_ID
m=${METHODS[$(( i % 2 ))]}; iso=${ISOS[$(( (i / 2) % 2 ))]}; seed=$(( i / 4 + 1 ))
python zpe_mcband.py --backend qe --qe_mode socket --method $m --isotope $iso --seed $seed \
    --nmol $NMOL --steps 20000 --dt_fs 0.25 --record_every 1 --traj_every 20 --ckpt_every 200 --restart 1 \
    --ecut $ECUT --pseudo $PSEUDO --pseudo_dir $PSEUDO_DIR --pw_command $PW --mpi_command "$MPI" \
    --nproc $NPROC --curve_file $PKG/shared/h2_curve_qe.npy --outdir runs/${m}_${iso}_${seed}
