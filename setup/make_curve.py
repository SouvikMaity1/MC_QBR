#!/usr/bin/env python3
"""Step 2: isolated-H2 reference curve V(r) at the production settings, computed ONCE and shared
by every production run (--curve_file). 23 single points, 0.48-1.25 A."""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import zpe_mcband as Z
cfg = dict(Z.DEFAULTS, backend="qe", qe_mode="file", method="curve", seed=0,
           outdir=os.environ.get("CURVE_DIR", "shared"), pw_command=os.environ["PW"],
           mpi_command=os.environ["MPI"], nproc=int(os.environ["NPROC"]),
           pseudo_dir=os.environ["PSEUDO_DIR"], pseudo=os.environ["PSEUDO"], ecut=float(os.environ["ECUT"]))
os.makedirs(cfg["outdir"], exist_ok=True)
cfg["curve_file"] = os.path.join(cfg["outdir"], "h2_curve_qe.npy")
pes = Z.QEPES(cfg)
lev = Z.quantum_levels(pes, 3)
print(f"curve written to {cfg['curve_file']}; r_e = {pes.re:.4f} A; levels (eV) = {lev.round(4)}; "
      f"ZPE = {lev[0]:.4f} eV; fundamental = {(lev[1]-lev[0])*8065.54:.0f} cm^-1")
