"""Three-track comparison: (1) standalone code (Morse), (2) traditional QE (native pw.x MD and the same
dynamics through the Python driver), (3) improved software (QE + MC-QBR). Writes results.json + figures."""
import argparse, glob, json, os, re, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import zpe_mcband as Z
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

KB = Z.KB; Z.set_isotope("H")
_ap = argparse.ArgumentParser(description="Compare native QE MD, QE via the driver, and QE + MC-QBR")
_ap.add_argument("--qe_dir", default="qe", help="folder with md_native_seed*.out, runs/<method>_H_<seed>/ and curve.npy")
_ap.add_argument("--native_x0", default="native_test/X0.npy", help="initial positions used for the native run")
_ap.add_argument("--morse_dir", default="morse", help="folder with T<temp>_<method>_<seed>/ Morse runs")
_ap.add_argument("--out", default=".", help="where results.json and the figure are written")
_args = _ap.parse_args()
QE = os.path.abspath(_args.qe_dir); MO = os.path.abspath(_args.morse_dir); OUTD = os.path.abspath(_args.out)
BURN = 150.0                       # fs discarded before statistics (second half of 300 fs)
W = 31                             # one vibrational period at dt = 0.25 fs
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False})
C = dict(native="#7f7f7f", qct="#f47230", mcband="#257de0")
LAB = dict(native="Traditional: native QE MD", qct="Traditional: QE via driver", mcband="Improved: QE + MC-QBR")

# ---------------------------------------------------------------- QE reference curve as the driver uses it
cfg = dict(Z.DEFAULTS, backend="qe", method="analysis", seed=0, outdir="/tmp/an", curve_file=f"{QE}/curve.npy", nmol=16)
cfg["box"] = float((cfg["density_a3"] * 16) ** (1 / 3)); cfg["dt"] = 0.25 / Z.T_UNIT
pes = Z.QEPES(cfg); mol = Z.Molecules(pes, cfg); lev = Z.quantum_levels(pes, 3); ZPE = float(lev[0])


def native(seed):
    """Parse native pw.x MD: positions every step -> velocities by central differences -> mode energies."""
    f = f"{QE}/md_native_seed{seed}.out"
    if not os.path.exists(f):
        return None
    t = open(f).read(); nat = 32
    blocks = re.findall(r"ATOMIC_POSITIONS \(angstrom\)\n((?:H\s+\S+\s+\S+\s+\S+.*\n){%d})" % nat, t)
    X = np.array([[l.split()[1:4] for l in b.strip().split("\n")] for b in blocks], float)
    X0 = np.load(_args.native_x0); X = np.concatenate([X0[None], X])   # step 0 = input
    const = np.array(re.findall(r"Ekin \+ Etot \(const\)\s+=\s+(\S+)", t), float) * Z.RY
    L = cfg["box"]; dt = 0.25 / Z.T_UNIT
    d = np.diff(X, axis=0); d -= L * np.round(d / L)                 # unwrap periodic jumps
    Xu = np.concatenate([X[:1], X[:1] + np.cumsum(d, 0)])
    V = (Xu[2:] - Xu[:-2]) / (2 * dt); Xc = Xu[1:-1]                   # central differences
    P = V * Z.m_H
    Ev = np.array([mol.energies(Xc[k], P[k])[2] for k in range(len(P))])
    Et = np.array([mol.energies(Xc[k], P[k])[0] for k in range(len(P))])
    Er = np.array([mol.energies(Xc[k], P[k])[1] for k in range(len(P))])
    tt = 0.25 * np.arange(1, len(P) + 1)
    return dict(t=tt, Evib_mol=Ev, Etrans=Et.mean(1), Erot=Er.mean(1), Etot_t=0.25 * np.arange(1, len(const) + 1),
                Etot=const, traj=Xu[::4], tr_t=0.25 * np.arange(len(Xu))[::4])


def driver(method, seed):
    f = f"{QE}/runs/{method}_H_{seed}/qe_{method}.npz"
    if not os.path.exists(f):
        return None
    z = np.load(f)
    return dict(t=z["t"], Evib_mol=z["Evib_mol"], Etrans=z["Etrans"], Erot=z["Erot"], Etot_t=z["t"], Etot=z["Etot"],
                traj=z["traj"], tr_t=np.linspace(0, z["t"][-1], len(z["traj"])),
                stats=json.load(open(f"{QE}/runs/{method}_H_{seed}/qe_summary.json"))["results"][method]["stats"])


def metrics(r):
    k = r["t"] >= BURN; Em = r["Evib_mol"]
    avg = np.array([Em[max(0, i - W + 1):i + 1].mean(0) for i in range(len(Em))])[k]
    d = r["traj"][r["tr_t"] >= BURN]; b = d[:, 0::2] - d[:, 1::2]; b -= cfg["box"] * np.round(b / cfg["box"])
    bl = np.linalg.norm(b, axis=-1)
    e = r["Etot"]
    return dict(dE=(avg.mean() - ZPE) * 1e3, spread=avg.std() * 1e3, below10=100 * np.mean(avg < ZPE - 0.010),
                above50=100 * np.mean(avg > ZPE + 0.050), T_trans=2 * r["Etrans"][k].mean() / (3 * KB),
                T_rot=r["Erot"][k].mean() / KB, r_mean=bl.mean(), r_std=bl.std(),
                E_maxdev_meV=float(np.abs(e - e[0]).max() * 1e3),
                E_drift_meV=float((e[-40:].mean() - e[:40].mean()) * 1e3)), avg


def ms(vals):
    v = np.array(vals); return float(v.mean()), float(v.std(ddof=1) / np.sqrt(len(v))) if len(v) > 1 else float("nan")


out = dict(ZPE=ZPE, levels=lev.tolist(), qe={}, morse={})
runs = {"native": [native(s) for s in (1,)], "qct": [driver("qct", s) for s in (1, 2, 3)],
        "mcband": [driver("mcband", s) for s in (1, 2, 3)]}
runs = {k: [r for r in v if r is not None] for k, v in runs.items()}
avgs = {}
for k, R in runs.items():
    M = [metrics(r) for r in R]
    avgs[k] = [m[1] for m in M]
    out["qe"][k] = dict(n=len(R), per_run=[m[0] for m in M],
                        **{q: ms([m[0][q] for m in M]) for q in M[0][0]} if M else {})
    if k == "mcband":
        out["qe"][k]["reflections"] = [r["stats"]["reflections"] for r in R]
# track-2 validation: native vs driver, same seed and start
if runs["native"] and runs["qct"]:
    a, b = runs["native"][0], runs["qct"][0]
    n = min(len(a["traj"]), len(b["traj"]))
    dev = np.abs(a["traj"][:n] - b["traj"][:n]); dev = np.minimum(dev, cfg["box"] - dev).max(axis=(1, 2))
    out["qe"]["native_vs_driver_max_position_difference_A"] = dict(t_fs=a["tr_t"][:n][::25].tolist(), dev=dev[::25].tolist())

# ---------------------------------------------------------------- Morse (standalone code)
for T in (1000, 3000):
    for m in ("qct", "mcband"):
        S = [json.load(open(f))["results"][m] for f in sorted(glob.glob(f"{MO}/T{T}_{m}_*/morse_summary.json"))]
        if not S:
            continue
        out["morse"][f"T{T}_{m}"] = dict(
            n=len(S), Evib_minus_quantum_meV=ms([(s["Evib_mean"] - s["Evib_quantum"]) * 1e3 for s in S]),
            pct_below_ZPE=ms([s["pct_below_ZPE"] for s in S]), pops=np.mean([s["pops"] for s in S], 0).tolist(),
            pops_se=(np.std([s["pops"] for s in S], 0, ddof=1) / np.sqrt(len(S))).tolist() if len(S) > 1 else None,
            boltz=np.mean([s["pops_boltzmann"] for s in S], 0).tolist(),
            drift=float(np.max(np.abs([s["Etot_rel_drift"] for s in S]))), T_trans=ms([s["T_trans"] for s in S]))
json.dump(out, open(os.path.join(OUTD, "results.json"), "w"), indent=1, default=float)

# ---------------------------------------------------------------- figures
fig, ax = plt.subplots(1, 3, figsize=(11, 3.1))
for k, R in runs.items():
    for r in R:
        Em = r["Evib_mol"]; a_ = np.array([Em[max(0, i - W + 1):i + 1].mean(0) for i in range(len(Em))])
        ax[0].plot(r["t"], (a_.mean(1) - ZPE) * 1e3, color=C[k], lw=1.0, alpha=0.8, label=LAB[k] if r is R[0] else None)
        ax[2].plot(r["Etot_t"], (r["Etot"] - r["Etot"][0]) * 1e3, color=C[k], lw=0.6, alpha=0.8)
    if avgs.get(k):
        v = np.concatenate([x.ravel() for x in avgs[k]]) - ZPE
        ax[1].hist(v * 1e3, bins=np.linspace(-200, 200, 41), histtype="step", lw=1.4, color=C[k], density=True)
ax[0].axhline(0, color="k", lw=0.6); ax[0].set(xlabel="t (fs)", ylabel="<E_vib> - ZPE (meV)", title="(a) Mean vibrational energy")
ax[0].legend(fontsize=6.5)
ax[1].axvline(0, color="k", lw=0.6); ax[1].axvspan(0, 20, color=C["mcband"], alpha=0.12)
ax[1].set(xlabel="E_vib - ZPE (meV), period-averaged", ylabel="density (1/meV)", title="(b) Distribution, 150-300 fs")
ax[2].set(xlabel="t (fs)", ylabel="E_tot(t) - E_tot(0) (meV)", title="(c) Total energy (16 H2, ~500 eV)")
fig.tight_layout(); fig.savefig(os.path.join(OUTD, "fig_qe_three_tracks.png"), dpi=170)
print(json.dumps({k: {q: v for q, v in d.items() if q != "per_run"} for k, d in out["qe"].items()}, indent=1, default=float)[:3000])
print(json.dumps(out["morse"], indent=1)[:2500])
