# MC-QBR cluster package: Phase 0 and Phase 1 (H2 / D2 final runs)

Everything runs on your cluster with your Quantum ESPRESSO 7.x. Submit every job **from the `jobs/` folder**.

```
MC-QBR/
  env.sh                      <- edit once: modules, pw.x path, MPI launcher, cutoff
  zpe_mcband.py               <- the driver (v3: socket mode, H/D, checkpoints, trajectories)
  pseudo/                     <- put the H pseudopotential here (step 0)
  setup/                      <- convergence inputs, parser, reference curve
  jobs/                       <- SLURM scripts, numbered in run order
  morse_tests/                <- cheap convergence scan of the method's own parameters
  pimd/                       <- path-integral reference (i-PI + pw.x)
  analysis/                   <- one script that turns all runs into the final tables
```

## Step 0. Environment (once, ~30 min)
1. Copy the folder to the cluster: `scp -r MC-QBR <user>@<cluster>:~/`
2. Python environment with: `numpy scipy matplotlib pandas "ase>=3.23" ipi`
   (`python -m venv ~/venvs/zpe && source ~/venvs/zpe/bin/activate && pip install numpy scipy matplotlib pandas "ase>=3.23" ipi`)
3. Pseudopotential: download the **hydrogen file of the SSSP-efficiency PBE library** (Materials Cloud, "SSSP")
   into `pseudo/`. At the time of writing it is `H.pbe-rrkjus_psl.1.0.0.UPF`; if the name differs, set `PSEUDO` in `env.sh`.
4. Edit `env.sh`: the `module load` / `source` lines (copy them from a QE job that already works for you),
   the `pw.x` path (e.g. `~/q-e-qe-7.5/bin/pw.x`) and the MPI launcher (`mpirun -np {nproc}` or `srun -n {nproc}`).
5. Check: `source env.sh && $PW -h | head -3 && python -c "import ase, ipi; print(ase.__version__)"`

## Step 1. Cutoff convergence (~1-4 h)
`sbatch 01_convergence.slurm` -> `setup/convergence_report.txt`.
Pick the lowest `ecut` with frequency within 5 cm^-1 of the highest cutoff and dense-cell forces within 0.01 eV/A.
Write it into `ECUT=` in `env.sh`. Expect r_e ~ 0.75 A, omega ~ 4300 cm^-1 (PBE).

## Step 1b. Morse parameter scan (cheap; any node, ~1-2 h on 8 cores)
`python morse_tests/run_morse_scan.py --ncpu 8` -> table of `<Evib> - quantum` and the v=1 population error
for each value of delta, window, time step and jump rate. Converged = rows agree within error bars.

## Step 2. Shared reference curve (~30 min)
`sbatch 02_curve.slurm` -> `shared/h2_curve_qe.npy`, plus r_e, ZPE and fundamental printed in the log.

## Step 3. Smoke test (~1-2 h) — do not skip
`sbatch 03_smoke_test.slurm` runs 40 steps of both methods in **socket** mode and then in **file** mode.
Check in `smoke_*.out`: both modes finish, total energy stays within a few meV, and note the seconds per step.
Socket mode (pw.x kept alive) is new and untested on your QE build; if it fails, use file mode:
change `--qe_mode socket` to `--qe_mode file` in `04_production_array.slurm`.

## Running the improved software (QE + MC-QBR) by itself
`sbatch run_improved_single.slurm 1 H 20000` runs ONE trajectory (seed 1, H2, 20 000 steps).
You never start pw.x yourself: `zpe_mcband.py` launches it, sends positions, receives forces, and applies
MC-QBR between steps. For quick checks use few steps, e.g. `sbatch run_improved_single.slurm 1 H 40`.
The production array in step 4 is simply 32 of these runs (both methods, both isotopes, 8 seeds).

## Step 4. Production (the long runs)
`sbatch 04_production_array.slurm` -> 32 tasks = {classical, MC-QBR} x {H2, D2} x 8 seeds, 5 ps each
(20 000 steps of 0.25 fs, 32 molecules), outputs in `runs/<method>_<isotope>_<seed>/`.
Each task checkpoints every 200 steps; **if the time limit stops it, just `sbatch` the same script again** —
every task resumes where it stopped (resumed runs are bit-identical to uninterrupted ones).
Wall time ~ 20 000 x (seconds per step from step 3); adjust `#SBATCH -t` or resubmit.

## Step 5. PIMD reference (the quantum answer; long)
Set the temperature to the mean T_trans of the production runs (printed by step 6), then for each seed/isotope:
`cd ../pimd && sbatch run_pimd.slurm 1 H` (and `2 H`, `1 D`, ...). Starts from the same geometry as production
seed N. 16 beads, NVT, i-PI with 4 pw.x clients. Restart after a time limit: resubmit (it picks up `RESTART`).
This is roughly 16x the cost of one production run; 2-4 seeds per isotope are enough for the reference.

## Step 6. Analysis
`cd analysis && python aggregate_runs.py --runs ../runs --pimd ../pimd` -> table (mean +/- standard error over seeds):
vibrational energy vs ZPE, spread, % below / above ZPE, T_trans, T_rot, bond-length mean and width,
energy drift, and the PIMD reference (bond length; quantum kinetic energy per atom). Saved as `ensemble_summary.json`.

## What to send back
`setup/convergence_report.txt`, the morse scan table, the `smoke_*.out` logs, and `analysis/ensemble_summary.json`
(plus any `*.out` that shows an error). Raw trajectories can stay on the cluster.

## Not in this package yet (next phases)
J-dependent levels (for the v=1 excess), LP-ZPE for the side-by-side comparison, and the X-H generalization
for brucite and the water dimer.
