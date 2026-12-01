#!/usr/bin/env python3
"""Step 1: read the convergence outputs (conv/*.out) and report, per cutoff:
r_e, harmonic frequency of isolated H2, and the max force error in the dense cell
relative to the highest cutoff. Pick the lowest cutoff with
|d omega| < 5 cm^-1 and max |dF| < 0.01 eV/A."""
import glob, re
import numpy as np

RY, BOHR = 13.605693122994, 0.529177210903
mu = 1.00784 / 2; T_UNIT = 10.1805; HBAR = 0.6582119569 / T_UNIT


def read(f):
    t = open(f).read()
    E = re.findall(r"!\s+total energy\s+=\s+(\S+)", t)
    F = re.findall(r"atom\s+\d+ type\s+\d+\s+force =\s+(\S+)\s+(\S+)\s+(\S+)", t)
    if not E:
        return None, None
    nat = int(re.search(r"number of atoms/cell\s+=\s+(\d+)", t).group(1))
    return float(E[-1]) * RY, np.array(F[:nat], float) * RY / BOHR


ecuts = sorted({int(re.search(r"_e(\d+)", f).group(1)) for f in glob.glob("conv/iso_e*_r*.out")})
cellF = {}
for e in ecuts:
    E, F = read(f"conv/cell_e{e}.out")
    if F is not None:
        cellF[e] = F
ref = cellF.get(max(cellF)) if cellF else None
print(f"{'ecut (Ry)':>9} {'r_e (A)':>8} {'omega (cm-1)':>13} {'max|dF| cell (eV/A)':>20}")
for e in ecuts:
    pts = []
    for f in glob.glob(f"conv/iso_e{e}_r*.out"):
        r = float(re.search(r"_r([\d.]+)\.out", f).group(1)); E, _ = read(f)
        if E is not None:
            pts.append((r, E))
    pts.sort()
    if len(pts) < 5:
        print(f"{e:>9}   incomplete ({len(pts)} points)"); continue
    r, E = np.array(pts).T
    p = np.polyfit(r, E, 4); rr = np.linspace(r.min(), r.max(), 20001); re_ = rr[np.argmin(np.polyval(p, rr))]
    k = np.polyval(np.polyder(p, 2), re_); w = HBAR * np.sqrt(k / mu) * 8065.54
    dF = np.abs(cellF[e] - ref).max() if (ref is not None and e in cellF) else float("nan")
    print(f"{e:>9} {re_:8.4f} {w:13.1f} {dF:20.4f}")
print("\nchoose the lowest ecut with |d omega| < 5 cm^-1 (vs the highest ecut) and max|dF| < 0.01 eV/A;\n"
      "PBE reference values for H2: r_e ~ 0.75 A, omega ~ 4300 cm^-1")
