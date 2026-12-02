# MC-QBR: Monte-Carlo quantized-band reflection for zero-point-energy leakage in MD and AIMD

> **Work in progress.** MC-QBR is a proposed method: one possible option for treating zero-point-energy leakage in
> molecular dynamics, not a finished or validated tool. The code here is a very simplified version of the method, and
> we are actively working on improving it. The results below are preliminary, the comparison with
> path-integral (PIMD) reference calculations has not been done yet, and the method and code may still change.
> Comments, tests and criticism are welcome: see [Suggestions and contact](#suggestions-and-contact).

**What it tries to do.** MC-QBR aims to keep every bond's vibrational energy at or above its quantum zero-point energy
during molecular dynamics, while conserving total energy and momentum exactly and leaving the force engine untouched.

Classical and ab initio molecular dynamics (MD, AIMD) treat nuclei as classical particles. A classical bond may hold
any energy, including less than its quantum zero-point energy (ZPE). Over a trajectory, energy drains out of stiff
bonds into translation and rotation: bonds that should stay "quantum cold" fall below their ZPE, and the rest of the
system heats up. This is **ZPE leakage**. It distorts temperatures, bond-length distributions, reaction barriers and
isotope effects, and a better functional or basis set does not remove it.

Path-integral MD (PIMD) treats nuclear quantum effects properly but costs 16 to 64 times a classical run. Several
cheaper ZPE corrections have been proposed, each with its own compromises. MC-QBR explores one more option: a
Monte-Carlo correction applied on top of an ordinary MD run, at little extra cost. Whether it is accurate enough for
real applications is exactly what the ongoing work has to show.

![Phase space of the H2 bond: traditional MD vs MC-QBR](docs/figures/fig_phase_space.png)

*Phase space (bond length r, radial momentum p_r) of H₂ bonds at 3000 K. Left: in traditional MD many bonds sit
inside the ZPE contour (solid line), i.e. below their zero-point energy. Right: MC-QBR keeps them in the band between
E₀ and E₀ + δ.*

## How it works

Each bond's phase space is divided into **quantized bands**: a molecule in level v lives between its exact quantum
level E_v (from a 1D Schrödinger equation on the bond potential) and E_v + δ. For v = 0 the lower wall is the ZPE.
After every normal MD step, the method:

1. **splits** each molecule's motion exactly into translation, rotation and vibration, and measures the vibrational
   energy from the bottom of the rotating molecule's effective potential;
2. **averages** that energy over one vibrational period, so the normal oscillation of a bond never triggers a correction;
3. lets molecules **jump** between levels v → v ± 1 by Monte-Carlo moves that obey detailed balance, so level
   populations follow quantum Boltzmann statistics;
4. **randomly reflects** any molecule whose averaged energy has left its band: a random sign of the vibrational
   momentum (not a mirror p → −p), a random rotation about the bond, and energy exchanged with a pool made of its own
   rotation and its relative motion with a partner molecule.

Every correction conserves the **total energy**, booked in velocity Verlet's shadow Hamiltonian so that thousands of
corrections cause no drift, and the **total linear momentum**. Only momenta change, never positions, so the forces the
engine returned stay valid. Any force engine can therefore be used unchanged. Two are included: an analytic Morse H₂
model, and **Quantum ESPRESSO** (`pw.x`, plane-wave DFT), which is driven from Python without modification.

![One time step of MC-QBR](docs/figures/step_diagram.png)

## Results so far (preliminary)

These come from short runs, mostly with a model (Morse) potential, and a small Quantum ESPRESSO test. They show that
the method behaves as intended; they are not yet a validation against exact quantum results.

| System | Method | Mean E_vib − quantum value | Molecules > 10 meV below ZPE |
| --- | --- | --- | --- |
| Morse H₂, 1000 molecules, 1000 K, 3 seeds | Traditional MD | −119 meV | 80% |
| | MC-QBR | +8 meV | 9% |
| Morse H₂, 2000 molecules, 3000 K, 3 seeds | Traditional MD | −65 ± 2 meV | 59% |
| | MC-QBR | +12.5 ± 0.1 meV | 11% |
| QE (PBE), 8 H₂, 250 fs, 4 seeds | Traditional MD | spread 88 meV | 43% |
| | MC-QBR | spread 13 meV | 6% |

- At 3000 K the MC-QBR level populations are 0.867 / 0.116 / 0.017, against quantum Boltzmann values of
  0.872 / 0.112 / 0.016.
- Total-energy drift stays below 0.04 meV per molecule over 4 ps.
- MC-QBR's mean sits about δ/2 = 10 meV above the quantum value by construction (molecules fill the band uniformly).
- The 9–11% "below ZPE" left with MC-QBR is an upper bound: the statistic samples the energy more coarsely than the
  correction does.

![Morse H2 at 1000 K: leakage and heating](docs/figures/fig_morse_1000K.png)

*At 1000 K, traditional MD drains the bonds (a), leaves 80% of them below the ZPE (b), and heats translation from
1000 K to about 1600 K in 2 ps (c). MC-QBR keeps all three steady.*

![Quantum ESPRESSO ensemble](docs/figures/fig_qe_ensemble.png)

*With Quantum ESPRESSO forces, the mean vibrational energy is similar for both methods (a), but traditional MD spreads
the bonds far below and above the ZPE while MC-QBR holds them in the band (b). Total energy shows no drift (c).*

The full methodology (equations, the reflection move line by line, validation and open problems) is in
[`docs/MC-QBR_Methodology.pdf`](docs/MC-QBR_Methodology.pdf), with its LaTeX source in `docs/methodology/`.

## Status

Work in progress. This repository shares a very simplified version of the method, at an early stage, as one
possible way of handling ZPE leakage, so that it can be tested and discussed. We are working on improving it, and it
is not ready for production simulations.

- **Done:** the method, the Morse and QE backends, energy and momentum conservation, checkpoint/restart (bit-identical),
  the master data file, and the results above.
- **Prepared, not yet run:** the full trajectory comparison against native QE MD, larger QE ensembles, D₂, and a
  path-integral (PIMD) reference (`jobs/`, `pimd/`).
- **Known open issues:** v = 1 is over-populated by 3–6% relative to Boltzmann; the level ladder ignores rotation
  (J = 0) and uses isolated-molecule levels.

## Requirements

- Python 3.9 or newer with `numpy` and `matplotlib` (`pip install -r requirements.txt`)
- optional: `h5py` (master data file as one `.h5`), `scipy` (QE backend), `ase` (QE socket mode)
- for the ab initio runs: Quantum ESPRESSO (`pw.x`); for the PIMD reference: i-PI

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
| `--nmol N` | number of molecules (default 50 000) |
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
| `examples/` | native `pw.x` MD input for the comparison run |
| `tools/snprintf_shim.c` | workaround for a crashing Ubuntu QE 6.7 package (`LD_PRELOAD`), only if needed |

## Abbreviations

AIMD: ab initio molecular dynamics · DFT: density functional theory · DVR: discrete variable representation ·
MC-QBR: Monte-Carlo quantized-band reflection · MD: molecular dynamics · PBE: Perdew–Burke–Ernzerhof functional ·
PIMD: path-integral molecular dynamics · QE: Quantum ESPRESSO · qct: quasi-classical trajectory (traditional MD in
the code) · ZPE: zero-point energy. The full list is in the methodology PDF.

## Citing

There is no publication yet. If you use this code, please cite the repository:

> Souvik Maity, Gourhari Jana and Amit Kumar Paul, *MC-QBR: Monte-Carlo quantized-band reflection for zero-point-energy leakage in MD and AIMD*,
> https://github.com/SouvikMaity1/MC_QBR (2026).

## Authors

- **Souvik Maity**
- **Dr. Gourhari Jana**, Bose Institute, Kolkata, India ([Gourhari](https://github.com/Gourhari) on GitHub)
- **Dr. Amit Kumar Paul**, Associate Professor, Department of Chemical Sciences, Bose Institute, Kolkata, India
  ([faculty page](https://jcbose.ac.in/faculty-details/amit-kumar-paul))

## Acknowledgements

I gratefully acknowledge [**Dr. Amit Kumar Paul**](https://jcbose.ac.in/faculty-details/amit-kumar-paul),
Associate Professor, Department of Chemical Sciences, Bose Institute, Unified Academic Campus, EN-80, Sector V,
Bidhan Nagar, Kolkata 700091, India. This work was started under his guidance while I was a project student at
Bose Institute.

## Suggestions and contact

This is a simplified, early version of the method, and suggestions are very welcome. If you have any suggestion,
question or criticism, please contact us:

- email Souvik Maity at [maitysouvik28@gmail.com](mailto:maitysouvik28@gmail.com);
- or open an [issue](https://github.com/SouvikMaity1/MC_QBR/issues) in this repository.

## License

GNU General Public License v3.0 (GPL-3.0); see [`LICENSE`](LICENSE). You may use, modify and redistribute the code, and derived
work that you distribute must be released under the same license.
