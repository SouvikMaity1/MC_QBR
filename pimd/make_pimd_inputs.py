#!/usr/bin/env python3
"""Step 5: PIMD reference with i-PI + pw.x, started from the SAME geometry as production seed N.
Writes: init.xyz (i-PI format), pw_ipi.in (pw.x client input), input.xml (i-PI).
usage: python make_pimd_inputs.py --seed 1 --isotope H --nbeads 16 --temp 1000 --steps 20000"""
import argparse, os, subprocess, sys

ap = argparse.ArgumentParser()
ap.add_argument("--seed", type=int, default=1); ap.add_argument("--isotope", default="H")
ap.add_argument("--nbeads", type=int, default=16); ap.add_argument("--temp", type=float, default=1000.0)
ap.add_argument("--steps", type=int, default=20000); ap.add_argument("--dt_fs", type=float, default=0.25)
ap.add_argument("--nmol", type=int, default=int(os.environ.get("NMOL", 32)))
ap.add_argument("--ecut", type=float, default=float(os.environ.get("ECUT", 60)))
ap.add_argument("--pseudo", default=os.environ.get("PSEUDO", "H.pbe-rrkjus_psl.1.0.0.UPF"))
ap.add_argument("--pseudo_dir", default=os.environ.get("PSEUDO_DIR", "../pseudo"))
a = ap.parse_args()
tag = f"pimd_{a.isotope}_{a.seed}"; os.makedirs(tag, exist_ok=True)
here = os.path.dirname(os.path.abspath(__file__))
subprocess.run([sys.executable, os.path.join(here, "..", "zpe_mcband.py"), "--backend", "qe", "--nmol", str(a.nmol),
                "--seed", str(a.seed), "--isotope", a.isotope, "--write_init_xyz", f"{tag}/init.xyz"], check=True)
lines = open(f"{tag}/init.xyz").read().split("\n"); L = float(lines[1].split()[2])
atoms = [l.split()[1:4] for l in lines[2:] if l.strip()]
mass = {"H": 1.00784, "D": 2.01410}[a.isotope]
pos = "\n".join(f"H {x} {y} {z}" for x, y, z in atoms)
open(f"{tag}/pw_ipi.in", "w").write(f"""&control
  calculation='scf', prefix='ipi', outdir='./tmp_ipi', pseudo_dir='{os.path.abspath(a.pseudo_dir)}', tprnfor=.true.
/
&system
  ibrav=1, A={L}, nat={len(atoms)}, ntyp=1, ecutwfc={a.ecut}, ecutrho={8 * a.ecut}
/
&electrons
  conv_thr=1e-10
/
ATOMIC_SPECIES
H {mass:.5f} {a.pseudo}
ATOMIC_POSITIONS angstrom
{pos}
K_POINTS gamma
""")
# i-PI: PIMD in the NVT ensemble with a PILE thermostat. Element label 'D' gives i-PI the deuterium mass.
elem = "D" if a.isotope == "D" else "H"
xyz = open(f"{tag}/init.xyz").read().replace("\nH ", f"\n{elem} ")
open(f"{tag}/init.xyz", "w").write(xyz)
open(f"{tag}/input.xml", "w").write(f"""<simulation verbosity='medium'>
  <output prefix='{tag}'>
    <properties stride='4' filename='out'> [ step, time{{femtosecond}}, conserved{{electronvolt}},
      temperature{{kelvin}}, kinetic_cv{{electronvolt}}, potential{{electronvolt}} ] </properties>
    <trajectory filename='pos' stride='20' format='xyz' cell_units='angstrom'> positions{{angstrom}} </trajectory>
    <trajectory filename='xc' stride='20' format='xyz' cell_units='angstrom'> x_centroid{{angstrom}} </trajectory>
    <checkpoint stride='200'/>
  </output>
  <total_steps> {a.steps} </total_steps>
  <prng><seed> {1000 + a.seed} </seed></prng>
  <ffsocket name='qe' mode='unix' pbc='true'>
    <address> {tag} </address>
  </ffsocket>
  <system>
    <initialize nbeads='{a.nbeads}'>
      <file mode='xyz'> init.xyz </file>
      <velocities mode='thermal' units='kelvin'> {a.temp} </velocities>
    </initialize>
    <forces><force forcefield='qe'/></forces>
    <ensemble><temperature units='kelvin'> {a.temp} </temperature></ensemble>
    <motion mode='dynamics'>
      <dynamics mode='nvt'>
        <timestep units='femtosecond'> {a.dt_fs} </timestep>
        <thermostat mode='pile_g'>
          <tau units='femtosecond'> 100 </tau>
        </thermostat>
      </dynamics>
    </motion>
  </system>
</simulation>
""")
print(f"wrote {tag}/: init.xyz, pw_ipi.in, input.xml  ({a.nbeads} beads, {len(atoms)} atoms, box {L:.3f} A)")
