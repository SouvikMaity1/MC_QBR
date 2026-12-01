#!/usr/bin/env python3
"""Step 6: collect every production run (runs/<method>_<isotope>_<seed>/) and the PIMD reference
(pimd/pimd_<isotope>_<seed>/) into one table: mean +/- standard error over seeds.
usage: python aggregate_runs.py --runs ../runs --pimd ../pimd"""
import argparse, glob, json, os, re
import numpy as np

KB = 8.617333262e-5
ap = argparse.ArgumentParser(); ap.add_argument("--runs", default="../runs"); ap.add_argument("--pimd", default="../pimd")
ap.add_argument("--burn_fs", type=float, default=1000.0, help="discard this much of each run (equilibration)")
a = ap.parse_args()


def bonds(traj, box):
    """O(N) bond lengths: atoms 2i and 2i+1 form molecule i (minimum image)."""
    d = traj[:, 0::2] - traj[:, 1::2]
    if box > 0:
        d -= box * np.round(d / box)
    return np.linalg.norm(d, axis=-1).ravel()


rows = {}
for d in sorted(glob.glob(os.path.join(a.runs, "*_*_*"))):
    m, iso, seed = os.path.basename(d).split("_")
    js = glob.glob(os.path.join(d, "*_summary.json")); npz = glob.glob(os.path.join(d, f"*_{m}.npz"))
    if not js or not npz:
        print(f"skip {d} (not finished)"); continue
    z = np.load(npz[0]); t = z["t"]; keep = t >= a.burn_fs
    zpe = float(z["levels"][0]); Em = z["Evib_mol"][keep]
    W = 31 if iso == "H" else 44
    avg = np.array([Em[max(0, k - W + 1):k + 1].mean(0) for k in range(len(Em))])
    r = dict(dE=(avg.mean() - zpe) * 1e3, spread=avg.std() * 1e3,
             below10=100 * np.mean(avg < zpe - 0.010), above50=100 * np.mean(avg > zpe + 0.050),
             T_trans=2 * z["Etrans"][keep].mean() / (3 * KB), T_rot=z["Erot"][keep].mean() / KB,
             drift_meV=(z["Etot"][-100:].mean() - z["Etot"][:100].mean()) * 1e3)
    if "traj" in z.files:
        tr = z["traj"]; ft = np.linspace(0, t[-1], len(tr))              # frame times
        b = bonds(tr[ft >= a.burn_fs], float(z["box"]))
        r.update(r_mean=b.mean(), r_std=b.std())
    rows.setdefault((m, iso), []).append(r)

for d in sorted(glob.glob(os.path.join(a.pimd, "pimd_*_*"))):
    iso = d.split("_")[-2]
    outs = glob.glob(os.path.join(d, "*.out"))
    beads = sorted(glob.glob(os.path.join(d, "*.pos_*.xyz")))
    if not outs or not beads:
        continue
    o = np.loadtxt(outs[0]); o = o[o[:, 1] >= a.burn_fs]
    natom = None; b_all = []
    for f in beads:
        L = open(f).read().split("\n"); natom = int(L[0]); box = float(L[1].split()[2])
        fr = [np.array([l.split()[1:4] for l in L[i + 2:i + 2 + natom]], float)
              for i in range(0, len(L) - 1, natom + 2) if L[i].strip()]
        fr = np.array(fr)[int(len(fr) * a.burn_fs / max(o[-1, 1], 1)):]
        b_all.append(bonds(fr, box))
    b = np.concatenate(b_all)
    rows.setdefault(("pimd", iso), []).append(dict(KEcv_atom=o[:, 4].mean() / natom, r_mean=b.mean(), r_std=b.std(),
                                                    T=o[:, 3].mean()))

print(f"\n{'method':>8} {'iso':>3} {'n':>2} | {'<Evib>-ZPE':>12} {'spread':>11} {'<10meV':>9} {'>50meV':>9} | "
      f"{'T_trans':>8} {'T_rot':>7} | {'r_mean (A)':>14} {'r_std (A)':>14} | {'drift meV':>9}")
for (m, iso), R in sorted(rows.items()):
    n = len(R)
    def f(k, fmt):
        v = np.array([x[k] for x in R if k in x])
        if len(v) == 0:
            return "-".rjust(len(fmt.format(0.0)) + 8)
        se = v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else float("nan")
        return (fmt.format(v.mean()) + "+/-" + fmt.format(se).strip()).rjust(len(fmt.format(0.0)) + 8)
    print(f"{m:>8} {iso:>3} {n:>2} | {f('dE','{:6.1f}')} {f('spread','{:5.1f}')} {f('below10','{:4.1f}')} "
          f"{f('above50','{:4.1f}')} | {f('T_trans','{:6.0f}')} {f('T_rot','{:5.0f}')} | {f('r_mean','{:.4f}')} "
          f"{f('r_std','{:.4f}')} | {f('drift_meV','{:5.2f}')}")
json.dump({f"{k[0]}_{k[1]}": v for k, v in rows.items()}, open("ensemble_summary.json", "w"), indent=1, default=float)
print("\nwritten ensemble_summary.json. Compare MC-QBR and classical r_mean/r_std with PIMD (quantum reference);\n"
      "PIMD kinetic_cv per atom (in the JSON) is the quantum kinetic energy of H/D.")
