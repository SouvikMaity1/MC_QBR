#!/usr/bin/env python3
"""Step 1b (cheap, any machine or one CPU node): convergence of MC-QBR in its own parameters on the
Morse model at ~3000 K. Varies one parameter at a time around the default; 4 seeds each.
usage: python run_morse_scan.py --ncpu 8"""
import argparse, itertools, json, os, subprocess, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np

ap = argparse.ArgumentParser(); ap.add_argument("--ncpu", type=int, default=4); ap.add_argument("--steps", type=int, default=100000)
a = ap.parse_args()
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "zpe_mcband.py")
SCAN = {"delta": [0.010, 0.020, 0.040], "win_periods": [0.5, 1.0, 2.0],
        "dt_fs": [0.05, 0.10, 0.20], "p_hop": [0.005, 0.02, 0.05]}
jobs = [(k, v, s) for k, vals in SCAN.items() for v in vals for s in (11, 12, 13, 14)]


def one(job):
    k, v, s = job; out = f"scan/{k}_{v}_{s}"
    steps = int(a.steps * 0.1 / v) if k == "dt_fs" else a.steps            # same simulated time
    if not os.path.exists(f"{out}/morse_summary.json"):
        subprocess.run([sys.executable, D, "--backend", "morse", "--method", "mcband", "--temp", "3500",
                        "--seed", str(s), "--steps", str(steps), f"--{k}", str(v), "--outdir", out],
                       stdout=subprocess.DEVNULL, check=True)
    r = json.load(open(f"{out}/morse_summary.json"))["results"]["mcband"]
    return k, v, r["Evib_mean"] - r["Evib_quantum"], np.array(r["pops"]) - np.array(r["pops_boltzmann"]), r["Etot_rel_drift"]


with ProcessPoolExecutor(a.ncpu) as ex:
    res = list(ex.map(one, jobs))
print(f"{'parameter':>12} {'value':>7} {'<Evib>-quantum (meV)':>22} {'dP(v=1) x1000':>15} {'max |drift|':>12}")
for k, vals in SCAN.items():
    for v in vals:
        R = [x for x in res if x[0] == k and x[1] == v]
        dE = np.array([x[2] for x in R]) * 1e3; dp = np.array([x[3][1] for x in R]) * 1e3
        print(f"{k:>12} {v:>7} {dE.mean():10.1f} +/- {dE.std(ddof=1)/2:4.1f}   {dp.mean():7.1f} +/- {dp.std(ddof=1)/2:3.1f}"
              f" {max(abs(x[4]) for x in R):12.1e}")
print("\nconverged = results inside the error bars across each row; <Evib>-quantum includes the band offset delta/2")
