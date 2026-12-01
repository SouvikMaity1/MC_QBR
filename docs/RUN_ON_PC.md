# Running MC-QBR on your own PC (Python only)

## 1. Install (once)
Python 3.9 or newer, then:

    pip install numpy matplotlib scipy h5py

- numpy and matplotlib are required.
- scipy is only needed for the QE backend.
- h5py is optional: it puts the master data file in one .h5 file (without it: a folder of .npy files).
- Quantum ESPRESSO is **not** needed for the Morse backend.

## 2. Quick test (about 1 minute, 200 H2)

    python zpe_mcband.py --backend morse --compare --nmol 200 --steps 20000 --temp 3000 --outdir test_run

## 2b. 50 000 molecules (the default in version 4)

    python zpe_mcband.py --backend morse --compare --nmol 50000 --steps 60000 --temp 1000 --acc_every 5000 --outdir run_50k

About 60 ms per step on one core, so roughly 1 h per method (2 h with --compare).
Memory: a few hundred MB (only averages, histograms and 500 molecules are stored).

## 2c. Acceptance ratio and figures
- printed in every progress line ("jump acc = ...") while running
- full table every N steps: add `--acc_every N`
- after a run: `python zpe_mcband.py --show_acceptance run_50k`
- remake the figures: `python zpe_mcband.py --plot run_50k`
  -> overview.png, phase_space.png, molecule_traces.png

`--compare` runs both methods from the same starting state:
- traditional MD (`qct`)
- your method (`mcband`)

## 2d. Master data file (written automatically by every run)
- `master_morse_<method>.h5`: one frame every `--master_every` steps (default 500) with, for every molecule:
  positions, velocities, forces (per atom), bond length r, radial momentum p_r, level v,
  kinetic energy (total, translation, rotation, vibration), bond potential energy, E_vib,
  period-averaged E_vib; plus total kinetic, potential and total energy of the system.
- `system_morse_<method>.csv`: one line every recorded step with the system totals
  (kinetic, potential, total energy; temperatures; leakage; populations; reflections; acceptance).
  Opens in Excel or Origin.
- Options: `--master_every N` (frames), `--master_nmol K` (only the first K molecules; 0 = all),
  `--master_xyz 1` (also an extended-XYZ text trajectory for OVITO / VMD; only for small runs).
- Size for 50 000 molecules: about 5.5 MB per frame, about 0.7 GB per method with the defaults.
- See what is inside: `python zpe_mcband.py --show_master run_50k/master_morse_mcband.h5`
- Load in Python:

      import zpe_mcband as Z
      d = Z.load_master("run_50k/master_morse_mcband.h5")
      d["Evib"][frame, molecule]; d["positions"][frame, atom, xyz]; d["meta"]["ZPE_eV"]

## 3. Production-quality run (1000 H2, 4 ps; about 10-20 min on a laptop)

    python zpe_mcband.py --backend morse --compare --nmol 1000 --steps 40000 --temp 3000 --seed 1 --outdir T3000_seed1

Repeat with `--seed 2`, `--seed 3`, ... and average the results (mean +/- standard error).
For 1000 K, use `--temp 1000`.

## 4. Output (in the --outdir folder)

| file | content |
|---|---|
| `morse_comparison.png` | 4 panels: <E_vib> vs ZPE; % below ZPE; total-energy conservation; level populations vs Boltzmann |
| `morse_summary.json` | all numbers: <E_vib>, quantum value, % below ZPE, T_trans, T_rot, energy drift, populations, reflection and jump counts |
| `morse_qct.npz`, `morse_mcband.npz` | full time series (load with numpy) |
| `*_timeseries.csv` | the same data as CSV (if pandas is installed) |

The terminal prints the same summary.

## 5. Main options

| option | default | meaning |
|---|---|---|
| `--method` | mcband | `qct` = plain MD, `mcband` = MC-QBR (ignored with `--compare`) |
| `--nmol` | 200 | number of H2 molecules |
| `--steps` | 60000 | MD steps |
| `--dt_fs` | 0.1 | time step (fs) |
| `--temp` | 1000 | temperature (K) |
| `--isotope` | H | `H` or `D` (D2: ZPE / sqrt(2)) |
| `--delta` | 0.020 | band width above each quantum level (eV) |
| `--win_periods` | 1.0 | trigger averaging window, in vibrational periods |
| `--p_hop` | 0.02 | probability per molecule per step of trying a v -> v+-1 jump |
| `--nlev` | 3 | number of quantum levels (v = 0..nlev-1) |
| `--seed` | 1 | random seed |
| `--restart` / `--ckpt_every` | 0 / 200 | checkpoint and continue a stopped run |

## 6. Where the method is in the code

| part | function / lines |
|---|---|
| quantum levels (sinc-DVR) | `quantum_levels` |
| initial conditions in the bands | `initial_conditions` |
| velocity-Verlet MD loop | `run` |
| splitting a molecule into translation / rotation / vibration | `Molecules.decompose`, `Molecules.energies` |
| ZPE wall check and random reflection | `MCBand.step` (part 2) and `MCBand._move` |
| Monte-Carlo jumps v -> v+-1 | `MCBand.step` (part 1) |
| energy-conserving collision bath (Morse only) | `collisions` |

## 7. With Quantum ESPRESSO (optional, needs pw.x on the PC)
1. Make the reference curve with `setup/make_curve.py`.
2. Run:

       python zpe_mcband.py --backend qe --qe_mode file --compare --nmol 8 --steps 400 --pseudo_dir ./pseudo --pseudo H.pbe-rrkjus_psl.1.0.0.UPF --curve_file shared/h2_curve_qe.npy --nproc 4

Each step is one pw.x calculation, so this is slow on a PC (seconds per step).
