#!/usr/bin/env python3
"""Step 1: cutoff convergence inputs for pw.x.
 (a) isolated H2 bond scan at several cutoffs -> r_e and harmonic frequency vs ecut
 (b) the dense production cell (same seed geometry) at several cutoffs -> force convergence
usage: python make_convergence_inputs.py --pseudo H.pbe-rrkjus_psl.1.0.0.UPF --pseudo_dir ../pseudo
"""
import argparse, os, subprocess, sys

ap = argparse.ArgumentParser()
ap.add_argument("--pseudo", default="H.pbe-rrkjus_psl.1.0.0.UPF")
ap.add_argument("--pseudo_dir", default="../pseudo")
ap.add_argument("--ecuts", default="40,50,60,70,80,100")
ap.add_argument("--dual", type=float, default=8.0, help="ecutrho / ecutwfc (8 for ultrasoft/PAW, 4 for norm-conserving)")
ap.add_argument("--nmol", type=int, default=32)
ap.add_argument("--box_iso", type=float, default=10.0, help="box for the isolated molecule (A)")
a = ap.parse_args()
pd = os.path.abspath(a.pseudo_dir)
ecuts = [float(e) for e in a.ecuts.split(",")]
os.makedirs("conv", exist_ok=True)


def write(name, L, atoms, ecut):
    pos = "\n".join(f"H {x:.8f} {y:.8f} {z:.8f}" for x, y, z in atoms)
    open(f"conv/{name}.in", "w").write(f"""&control
  calculation='scf', prefix='{name}', outdir='./tmp_{name}', pseudo_dir='{pd}', tprnfor=.true.
/
&system
  ibrav=1, A={L}, nat={len(atoms)}, ntyp=1, ecutwfc={ecut}, ecutrho={a.dual * ecut}
/
&electrons
  conv_thr=1e-10
/
ATOMIC_SPECIES
H 1.00784 {a.pseudo}
ATOMIC_POSITIONS angstrom
{pos}
K_POINTS gamma
""")


# (a) isolated H2: 7 bond lengths around r_e at each cutoff
rs = [0.68, 0.70, 0.725, 0.75, 0.775, 0.80, 0.82]
for e in ecuts:
    for r in rs:
        write(f"iso_e{int(e)}_r{r:.3f}", a.box_iso, [(0, 0, 0), (0, 0, r)], e)

# (b) dense cell: geometry of seed 1, exactly as the production runs start
here = os.path.dirname(os.path.abspath(__file__))
subprocess.run([sys.executable, os.path.join(here, "..", "zpe_mcband.py"), "--backend", "qe",
                "--nmol", str(a.nmol), "--seed", "1", "--write_init_xyz", "conv/cell_seed1.xyz"], check=True)
lines = open("conv/cell_seed1.xyz").read().split("\n")
L = float(lines[1].split()[2])
atoms = [tuple(map(float, l.split()[1:4])) for l in lines[2:] if l.strip()]
for e in ecuts:
    write(f"cell_e{int(e)}", L, atoms, e)
print(f"wrote {len(ecuts) * len(rs)} isolated-H2 inputs and {len(ecuts)} dense-cell inputs in conv/ (cell {L:.3f} A)")
