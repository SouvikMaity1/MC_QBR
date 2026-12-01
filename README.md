# MC-QBR: Monte-Carlo quantized-band reflection for zero-point-energy leakage in MD and AIMD

Classical and ab initio molecular dynamics treat nuclei classically, so a bond can lose energy below its
quantum zero-point energy (ZPE). The leaked energy then heats translation and rotation. **MC-QBR** keeps each bond's
vibrational energy inside a quantized band of phase space, between its exact quantum level E_v and E_v + δ:

- a molecule that leaves its band is **randomly reflected** back into it: random sign of the vibrational momentum,
  random rotation about the bond, and energy exchanged with a partner molecule;
- molecules change level through **Monte-Carlo jumps** v → v ± 1 that obey detailed balance, giving quantum Boltzmann
  populations;
- every correction conserves the **total energy** (booked in velocity Verlet's shadow Hamiltonian) and the **total
  linear momentum**. Positions, and therefore forces, are never changed.

Because only momenta are touched between time steps, any force engine can be used unchanged. Two are provided: an
analytic Morse H₂ model, and **Quantum ESPRESSO** (`pw.x`, plane-wave DFT).

![Phase space of the H2 bond: traditional MD vs MC-QBR](docs/figures/fig_phase_space.png)

## Results so far

| System | Method | Mean E_vib − quantum value | Molecules > 10 meV below ZPE |
| --- | --- | --- | --- |
| Morse H₂, 1000 molecules, 1000 K, 3 seeds | Traditional MD | −119 meV | 80% |
| | MC-QBR | +8 meV | 9% |
| Morse H₂, 2000 molecules, 3000 K, 3 seeds | Traditional MD | −65 ± 2 meV | 59% |
| | MC-QBR | +12.5 ± 0.1 meV | 11% |
| QE (PBE), 8 H₂, 250 fs, 4 seeds | Traditional MD | spread 88 meV | 43% |
| | MC-QBR | spread 13 meV | 6% |

At 3000 K the MC-QBR level populations are 0.867 / 0.116 / 0.017, against quantum Boltzmann values of 0.872 / 0.112 / 0.016.
Total-energy drift stays below 0.04 meV per molecule over 4 ps.

The full methodology, all figures and the open problems are in [`docs/MC-QBR_Methodology.pdf`](docs/MC-QBR_Methodology.pdf).

**Status:** work in progress. The full trajectory comparison against native QE MD, larger QE ensembles, D₂ and a
path-integral (PIMD) reference are prepared (`jobs/`, `pimd/`) but not yet run. Two known open issues: v = 1 is
over-populated by 3–6% relative to Boltzmann, and the level ladder ignores rotation (J = 0).

## Quick start (any PC, no Quantum ESPRESSO needed)

```bash
pip install -r requirements.txt
python zpe_mcband.py --backend morse --compare --nmol 2000 --steps 40000 --temp 3000 --outdir run_3000K
```

`--compare` runs traditional MD and MC-QBR from the same starting state. The output folder contains:

- figures: `overview.png`, `phase_space.png`, `molecule_traces.png`;
- `morse_summary.json` and the acceptance report;
- a master data file per method: `master_*.h5`, with positions, velocities, forces and all energies of every
  molecule, and `system_*.csv`, with the system totals at every recorded step.

| Command | What it does |
| --- | --- |
| `--acc_every N` | print the Metropolis acceptance table every N steps |
| `--show_acceptance <folder>` | acceptance ratios of a finished run |
| `--plot <folder>` | redraw the figures of a finished run |
| `--show_master <file.h5>` | list the contents of a master data file |
| `--isotope D` | D₂ instead of H₂ |
| `--restart 1` | continue a stopped run from its checkpoint |

More options are described in [`docs/RUN_ON_PC.md`](docs/RUN_ON_PC.md).

## With Quantum ESPRESSO (cluster)

The Python driver integrates the equations of motion, calls `pw.x` for energies and forces at every step, and applies
MC-QBR between steps. QE is not modified. Edit `env.sh`, then follow the numbered SLURM jobs in `jobs/`:

1. cutoff convergence;
2. reference curve;
3. smoke test;
4. production (32 runs: both methods × H₂ and D₂ × 8 seeds);
5. PIMD reference in `pimd/`;
6. analysis in `analysis/`.

Step by step: [`docs/RUN_ON_CLUSTER.md`](docs/RUN_ON_CLUSTER.md).
`examples/native_qe_md_seed1.in` is a plain `pw.x` MD input for the traditional-software comparison.

## Repository layout

| Path | Content |
| --- | --- |
| `zpe_mcband.py` | the method and the MD driver (Morse and QE backends), one commented file |
| `env.sh`, `jobs/`, `setup/` | cluster setup and SLURM jobs for the QE runs |
| `pimd/` | i-PI + `pw.x` path-integral reference |
| `morse_tests/` | parameter scan of the method (band width, window, time step, jump rate) |
| `analysis/` | ensemble statistics and the three-track comparison (native QE, QE via driver, QE + MC-QBR) |
| `docs/` | methodology (PDF and LaTeX source), figures, run guides |
| `tools/snprintf_shim.c` | workaround for a crashing Ubuntu QE 6.7 package (`LD_PRELOAD`), only if needed |

## Author

Souvik Maity

## License

GNU General Public License v3.0 (GPL-3.0); see [`LICENSE`](LICENSE). You may use, modify and redistribute the code, and derived
work that you distribute must be released under the same license.
