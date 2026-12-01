#!/usr/bin/env python3
# =============================================================================================
# Copyright (C) 2026 Souvik Maity. Licensed under the GNU General Public License v3.0 (see LICENSE).
#  MC-QBR: MONTE-CARLO QUANTIZED-BAND REFLECTION FOR ZPE LEAKAGE IN MD / AIMD   (H2, D2)
#  version 5: vectorized for large systems (default 50 000 molecules), acceptance-ratio
#  printing, built-in visualisation, and a master data file of all trajectories.
# =============================================================================================
#
#  PROBLEM
#    In classical MD and in AIMD the vibrational energy of a bond can fall below its quantum
#    zero-point energy (ZPE leakage); the leaked energy heats translation and rotation.
#
#  METHOD (all moves conserve total energy and total linear momentum)
#    1. Phase space of each bond (r, p_r) is split into quantized BANDS. A molecule in level v
#       lives between the energy contours E_v and E_v + delta. E_v are the exact quantum levels
#       of the bond potential (1D Schroedinger equation, sinc-DVR). For v = 0 the lower wall is
#       the ZPE.
#    2. Initial conditions: v drawn from quantum Boltzmann statistics, (r, p_r) uniform in the band.
#    3. Walls: E_vib, averaged over one vibrational period and measured from the bottom of the
#       rotating molecule's effective potential, is compared with the band. If it is outside,
#       the molecule is RANDOMLY REFLECTED back into the band: random sign of p_r, random
#       rotation of its rotational momentum about the bond, energy exchanged with a pool
#       (own rotation + relative motion with a random partner), all scaled by one factor.
#    4. Quantum jumps v -> v+-1: Monte-Carlo moves with Metropolis acceptance
#         A = min(1, sqrt(K'/K) * |p_r| / |p_r'| * tau_v / tau_v')
#       -> detailed balance -> quantum Boltzmann level populations.
#    5. Bookkeeping in velocity-Verlet's shadow energy, so the moves cause no integrator drift.
#
#  BACKENDS
#    morse : analytic Morse H2 gas + energy-conserving collision bath (runs on any PC)
#    qe    : ab initio forces from Quantum ESPRESSO pw.x (periodic box)
#
#  COMMANDS
#    run both methods (traditional MD and MC-QBR), 50 000 H2, with plots:
#      python zpe_mcband.py --backend morse --compare --nmol 50000 --steps 60000 --temp 1000
#    print the Metropolis acceptance ratio every 1000 steps while running:
#      python zpe_mcband.py --backend morse --compare --acc_every 1000
#    print the acceptance ratios of a finished run:
#      python zpe_mcband.py --show_acceptance zpe_results
#    remake all figures of a finished run:
#      python zpe_mcband.py --plot zpe_results
#    MASTER DATA FILE (written automatically; one frame every --master_every steps):
#      zpe_results/master_morse_mcband.h5    positions, velocities, forces, all energies, every molecule
#      zpe_results/system_morse_mcband.csv   kinetic / potential / total energy etc. at every record
#      list its contents:  python zpe_mcband.py --show_master zpe_results/master_morse_mcband.h5
#
#  UNITS inside the code: eV, Angstrom, amu; time unit = 10.1805 fs
# =============================================================================================

import argparse, glob, json, os, pickle, re, subprocess, time
import numpy as np

# ---------------------------------------------------------------------------------------------
# PHYSICAL CONSTANTS AND MASSES
# ---------------------------------------------------------------------------------------------
T_UNIT = 10.1805                       # fs per internal time unit (eV, Angstrom, amu system)
KB = 8.617333262e-5                    # Boltzmann constant, eV/K
HBAR = 0.6582119569 / T_UNIT           # hbar in eV * internal time unit
RY, BOHR = 13.605693122994, 0.529177210903   # Rydberg in eV, Bohr in Angstrom (QE units)
m_H = 1.00784; mu = m_H / 2; M = 2 * m_H     # atom mass, bond reduced mass, molecule mass
MASS = {"H": 1.00784, "D": 2.01410}          # isotope masses (amu)
_trapz = getattr(np, "trapezoid", None) or np.trapz   # works with numpy 1.x and 2.x

# fixed histogram bins for the distribution of period-averaged E_vib - ZPE (eV), 2 meV wide
HIST_EDGES = np.arange(-0.300, 0.5001, 0.002)


def set_isotope(iso):
    """Set the atomic mass used everywhere (dynamics, quantum levels, periods, QE input)."""
    global m_H, mu, M
    m_H = MASS[iso]; mu = m_H / 2; M = 2 * m_H


# ---------------------------------------------------------------------------------------------
# ALL OPTIONS (each one can be changed on the command line: --name value)
# ---------------------------------------------------------------------------------------------
DEFAULTS = dict(
    backend="morse",       #      morse (any PC) or qe (Quantum ESPRESSO)
    method="mcband",       #      qct = traditional MD, mcband = MC-QBR (ignored with --compare)
    nmol=50000,            #      NUMBER OF MOLECULES (QE backend uses 8 unless --nmol is given)
    steps=60000,           #      MD steps
    dt_fs=0.1,             # fs   time step
    temp=1000.0,           # K    initial temperature
    seed=1,                #      random seed (same seed = same starting state for both methods)
    delta=0.020,           # eV   band width above each quantum level (upper wall = E_v + delta)
    p_hop=0.02,            #      probability per molecule per step of trying a jump v -> v+-1
    hop_vmax=0.05,         # eV   jumps are tried only near the well bottom (V(r) < hop_vmax)
    nlev=3,                #      number of quantum levels in the ladder (v = 0 .. nlev-1)
    win_periods=1.0,       #      averaging window of the wall trigger, in vibrational periods
    r_bound=2.0,           # A    r > r_bound = dissociated: left alone and not counted
    coll_freq=1 / 20.0,    # 1/fs collisions per molecule per fs (morse backend bath)
    coll_angle=30.0,       # deg  maximum scattering angle of a bath collision
    partner_tries=16,      #      random draws to find a wall partner with enough energy
    box=0.0,               # A    periodic box (qe backend); 0 = from density_a3
    density_a3=22.0,       # A^3  volume per molecule when box = 0
    isotope="H",           #      H or D
    qe_mode="socket",      #      socket (QE >= 7 via ASE) or file (one pw.x run per step)
    ckpt_every=1000,       #      steps between checkpoints (0 = off)
    traj_every=0,          #      save positions of the stored molecules every N steps (0 = off)
    restart=0,             #      1 = continue from the checkpoint in outdir
    store_nmol=500,        #      molecules whose E_vib(t) and (r, p_r)(t) are saved for plots
    record_every=10,       #      steps between recorded data points
    print_every=0,         #      steps between progress lines (0 = every 100 records)
    acc_every=0,           #      steps between full acceptance-ratio tables (0 = only at end)
    master_every=500,      #      steps between frames of the MASTER DATA FILE (0 = off)
    master_nmol=0,         #      molecules written to the master file (0 = all)
    master_xyz=0,          #      1 = also write the frames as extended-XYZ text (OVITO/VMD/ASE)
    ecut=60.0,             # Ry   QE wavefunction cutoff
    ecutrho=0.0,           # Ry   QE density cutoff; 0 = 8 x ecut
    curve_file="",         #      QE isolated-H2 curve (.npy) made once in setup
    nproc=1,               #      MPI processes for pw.x
    pw_command="pw.x",     #      path to pw.x
    mpi_command="mpirun -np {nproc}",   # MPI launcher (used if nproc > 1)
    pseudo_dir="./pseudo", pseudo="H.pbe-rrkjus_psl.1.0.0.UPF",
    preload="",            #      optional LD_PRELOAD (only for a broken Ubuntu QE 6.7 build)
    outdir="zpe_results",  #      output folder
)


# =============================================================================================
# POTENTIALS
# =============================================================================================
class MorsePES:
    """Analytic Morse H2 (De, a, re from spectroscopy). Molecules do not interact directly;
    energy exchange between molecules comes from the collision bath."""
    De, a, re = 4.7446, 1.9426, 0.7414     # eV, 1/A, A
    periodic = False

    def V(self, r):                         # bond potential, zero at the minimum
        e = np.exp(-self.a * (r - self.re)); return self.De * (1 - e)**2

    def dV(self, r):                        # first derivative dV/dr
        e = np.exp(-self.a * (r - self.re)); return 2 * self.De * self.a * (1 - e) * e

    def d2V(self, r):                       # second derivative (needed for shadow energy)
        e = np.exp(-self.a * (r - self.re)); return 2 * self.De * self.a**2 * e * (2 * e - 1)

    def energy_forces(self, X):
        """Total potential energy and forces on all atoms (atoms 2k, 2k+1 = molecule k)."""
        R = X.reshape(-1, 2, 3)                              # (molecule, atom, xyz)
        rv = R[:, 0] - R[:, 1]; r = np.linalg.norm(rv, axis=1)   # bond vectors and lengths
        f = -(self.dV(r) / r)[:, None] * rv                  # force on atom 0 of each molecule
        F = np.empty_like(R); F[:, 0] = f; F[:, 1] = -f      # Newton's third law
        return float(np.sum(self.V(r))), F.reshape(-1, 3)


class QEPES:
    """Quantum ESPRESSO pw.x, file mode: one SCF per MD step, restarted from the previous
    wavefunctions. The reference bond curve V(r) is the isolated H2 at the same level of theory."""
    periodic = True

    def __init__(self, cfg):
        self.c = cfg; self.first = True
        self.work = os.path.abspath(os.path.join(cfg["outdir"], f"qe_{cfg['method']}_{cfg['seed']}"))
        os.makedirs(self.work, exist_ok=True)
        from scipy.interpolate import CubicSpline
        # step 1: load the cached isolated-H2 curve or compute it once with pw.x
        cache = cfg["curve_file"] or os.path.join(cfg["outdir"], "h2_curve_qe.npy")
        if os.path.exists(cache):
            rs, E = np.load(cache)
        else:
            print("computing isolated-H2 reference curve with pw.x ...", flush=True)
            rs = np.linspace(0.48, 1.25, 23)
            E = np.array([self._pw(np.array([[0, 0, 0], [0, 0, r]]), 7.0, os.path.join(self.work, "curve"),
                                   restart=(k > 0))[0] for k, r in enumerate(rs)])
            np.save(cache, np.array([rs, E]))
        # step 2: spline it, find the minimum r_e, and shift V so that V(r_e) = 0
        c0 = CubicSpline(rs, E); rr = np.linspace(rs[0], rs[-1], 20001)
        self.re = rr[np.argmin(c0(rr))]
        self.spl = CubicSpline(rs, E - c0(self.re)); self.lo, self.hi = rs[0], rs[-1]

    def V(self, r):   return self.spl(np.clip(r, self.lo, self.hi))
    def dV(self, r):  return self.spl(np.clip(r, self.lo, self.hi), 1)
    def d2V(self, r): return self.spl(np.clip(r, self.lo, self.hi), 2)

    def _pw(self, X, L, wd, restart):
        """Write a pw.x input for positions X in a cubic box L, run it, return (E, F) in eV, eV/A."""
        os.makedirs(wd, exist_ok=True); c = self.c
        start = "  startingwfc='file', startingpot='file'\n" if restart else ""   # reuse last SCF
        pos = "\n".join(f"H {x:.10f} {y:.10f} {z:.10f}" for x, y, z in X)
        inp = (f"&control\n  calculation='scf', prefix='h2', outdir='{wd}/out', "
               f"pseudo_dir='{os.path.abspath(c['pseudo_dir'])}', tprnfor=.true.\n/\n"
               f"&system\n  ibrav=1, A={L}, nat={len(X)}, ntyp=1, ecutwfc={c['ecut']}, "
               f"ecutrho={c['ecutrho'] or 8 * c['ecut']}\n/\n"
               f"&electrons\n  conv_thr=1e-10, mixing_beta=0.5\n{start}/\n"
               f"ATOMIC_SPECIES\nH {m_H:.5f} {c['pseudo']}\nATOMIC_POSITIONS angstrom\n{pos}\nK_POINTS gamma\n")
        open(f"{wd}/pw.in", "w").write(inp)
        env = dict(os.environ, OMP_NUM_THREADS="1")
        if c["preload"]:
            env["LD_PRELOAD"] = c["preload"]
        cmd = c["pw_command"] if c["nproc"] == 1 else c["mpi_command"].format(nproc=c["nproc"]) + " " + c["pw_command"]
        run = subprocess.run(f"{cmd} -in {wd}/pw.in", shell=True, capture_output=True, text=True, env=env)
        out = run.stdout
        if "convergence has been achieved" not in out:                        # SCF failed
            open(f"{wd}/failed.out", "w").write(out + "\n--- stderr ---\n" + run.stderr)
            raise RuntimeError(f"pw.x failed, see {wd}/failed.out")
        E = float(re.findall(r"!\s+total energy\s+=\s+(\S+)", out)[-1]) * RY   # Ry -> eV
        F = np.array(re.findall(r"atom\s+\d+ type\s+\d+\s+force =\s+(\S+)\s+(\S+)\s+(\S+)", out)[:len(X)], float)
        return E, F * RY / BOHR                                                # Ry/bohr -> eV/A

    def energy_forces(self, X):
        E, F = self._pw(X, self.c["box"], self.work, restart=not self.first)
        self.first = False
        return E, F

    def close(self):
        pass


class QESocketPES(QEPES):
    """QE >= 7 driven through ASE's i-PI socket: pw.x stays alive between MD steps."""

    def __init__(self, cfg):
        super().__init__(cfg)
        self.sio = None

    def _start(self, X):
        from ase import Atoms
        from ase.calculators.espresso import Espresso, EspressoProfile
        c = self.c; n = len(X)
        cmd = c["pw_command"] if c["nproc"] == 1 else c["mpi_command"].format(nproc=c["nproc"]) + " " + c["pw_command"]
        prof = EspressoProfile(command=cmd, pseudo_dir=os.path.abspath(c["pseudo_dir"]))
        inp = {"control": {"calculation": "scf", "prefix": "h2", "outdir": os.path.join(self.work, "out"),
                           "tprnfor": True},
               "system": {"ecutwfc": c["ecut"], "ecutrho": c["ecutrho"] or 8 * c["ecut"]},
               "electrons": {"conv_thr": 1e-10, "mixing_beta": 0.5}}
        self.atoms = Atoms(f"H{n}", positions=X, cell=[c["box"]] * 3, pbc=True, masses=[m_H] * n)
        calc = Espresso(profile=prof, input_data=inp, pseudopotentials={"H": c["pseudo"]},
                        kpts=None, directory=os.path.join(self.work, "socket"))
        self.ctx = calc.socketio(unixsocket=f"zpe_{c['method']}_{c['seed']}_{os.getpid()}")
        self.sio = self.ctx.__enter__()
        self.atoms.calc = self.sio

    def energy_forces(self, X):
        if self.sio is None:
            self._start(X)
        self.atoms.positions = X
        return float(self.atoms.get_potential_energy()), np.array(self.atoms.get_forces())

    def close(self):
        if self.sio is not None:
            self.ctx.__exit__(None, None, None); self.sio = None


# =============================================================================================
# QUANTUM LEVELS OF THE BOND (this is where the ZPE comes from)
# =============================================================================================
def quantum_levels(pes, nlev):
    """Exact vibrational levels E_0 (= ZPE), E_1, ... of the bond potential (J = 0), from the
    Colbert-Miller sinc-DVR: kinetic matrix T on a uniform grid + diagonal potential."""
    r = np.linspace(0.40, 1.60, 700); dx = r[1] - r[0]; i = np.arange(len(r))
    d = i[:, None] - i[None, :]
    T = np.where(d == 0, np.pi**2 / 3, 2.0 * (-1.0)**d / np.maximum(d**2, 1)) * HBAR**2 / (2 * mu * dx**2)
    Vr = pes.V(r)
    if hasattr(pes, "lo"):                                   # outside the QE curve: high wall
        Vr = np.where((r >= pes.lo) & (r <= pes.hi), Vr, 30.0)
    return np.linalg.eigvalsh(T + np.diag(Vr))[:nlev]        # lowest nlev eigenvalues (eV)


def classical_period(pes, E):
    """Classical vibrational period at energy E (J = 0): tau = 2 * integral mu/|p_r| dr between
    the turning points; r = r1 + (r2 - r1) sin^2(theta) removes the endpoint singularities."""
    rr = np.linspace(0.30, 2.5, 200001); Vr = pes.V(rr)
    inside = np.where(Vr <= E)[0]; r1, r2 = rr[inside[0]], rr[inside[-1]]
    th = np.linspace(1e-6, np.pi / 2 - 1e-6, 20001); r = r1 + (r2 - r1) * np.sin(th)**2
    drdth = 2 * (r2 - r1) * np.sin(th) * np.cos(th)
    p = np.sqrt(np.clip(2 * mu * (E - pes.V(r)), 1e-30, None))
    return 2 * _trapz(mu / p * drdth, th)


# =============================================================================================
# SPLITTING EACH MOLECULE INTO TRANSLATION, ROTATION AND VIBRATION
# =============================================================================================
class Molecules:
    def __init__(self, pes, cfg):
        self.pes, self.cfg = pes, cfg

    def mic(self, v):
        """Minimum-image convention for bond vectors in a periodic box."""
        if not self.pes.periodic:
            return v
        L = self.cfg["box"]; return v - L * np.round(v / L)

    def decompose_pairs(self, Xm, Pm):
        """Xm, Pm: arrays (molecules, 2 atoms, 3). Returns per molecule:
        Pc   = centre-of-mass momentum, prel = relative momentum (p1 - p2)/2,
        r, u = bond length and unit vector, pr = radial (vibrational) momentum,
        pt   = momentum perpendicular to the bond (rotation)."""
        Pc = Pm[:, 0] + Pm[:, 1]; prel = 0.5 * (Pm[:, 0] - Pm[:, 1])
        rv = self.mic(Xm[:, 0] - Xm[:, 1]); r = np.linalg.norm(rv, axis=1); u = rv / r[:, None]
        pr = np.einsum("ij,ij->i", prel, u); pt = prel - pr[:, None] * u
        return Pc, prel, r, u, pr, pt

    def decompose(self, X, P):
        return self.decompose_pairs(X.reshape(-1, 2, 3), P.reshape(-1, 2, 3))

    def veff_min(self, L2):
        """Bottom of the centrifugal effective potential V(r) + L^2/(2 mu r^2), by Newton's method.
        E_vib is measured from here so that rotation is not counted as vibration."""
        p = self.pes; r = np.full_like(L2, p.re)
        for _ in range(8):
            f = p.dV(r) - L2 / (mu * r**3); fp = p.d2V(r) + 3 * L2 / (mu * r**4)
            r = np.clip(r - f / fp, 0.5, 1.5)
        return p.V(r) + L2 / (2 * mu * r**2)

    def energies_full(self, X, P):
        """Everything about every molecule (used for the master data file):
        bond length r, radial momentum p_r, kinetic energies (translation, rotation, vibration),
        bond potential energy V(r), and the vibrational energy E_vib."""
        Pc, prel, r, u, pr, pt = self.decompose(X, P)
        Et = np.sum(Pc**2, 1) / (2 * M)                        # kinetic: centre-of-mass motion
        Er = np.sum(pt**2, 1) / (2 * mu)                       # kinetic: rotation
        Kv = pr**2 / (2 * mu)                                  # kinetic: vibration (along the bond)
        Vb = self.pes.V(r)                                     # potential: bond, zero at r_e
        Evib = Kv + Vb + Er - self.veff_min(r**2 * np.sum(pt**2, 1))   # vibrational energy
        return dict(r=r, pr=pr, Et=Et, Er=Er, Kv=Kv, Vb=Vb, Ekin=Et + Er + Kv, Evib=Evib)

    def energies(self, X, P):
        """Per-molecule translational, rotational and vibrational energy, and bond length."""
        Pc, prel, r, u, pr, pt = self.decompose(X, P)
        Et = np.sum(Pc**2, 1) / (2 * M)                         # translation
        Er = np.sum(pt**2, 1) / (2 * mu)                        # rotation
        L2 = r**2 * np.sum(pt**2, 1)                            # angular momentum squared
        Evib = pr**2 / (2 * mu) + self.pes.V(r) + Er - self.veff_min(L2)   # vibration
        return Et, Er, Evib, r

    def shadow_kin(self, Xm, Pm):
        """Momentum part of velocity-Verlet's shadow energy, per molecule:
        P^2/2M + c_r p_r^2/2mu + c_t p_t^2/2mu, c_r = 1+dt^2 V''/(6mu), c_t = 1+dt^2 V'/(6mu r)."""
        Pc, prel, r, u, pr, pt = self.decompose_pairs(Xm, Pm); dt = self.cfg["dt"]; p = self.pes
        c_r = 1 + dt**2 * p.d2V(r) / (6 * mu); c_t = 1 + dt**2 * p.dV(r) / (6 * mu * r)
        return np.sum(Pc**2, 1) / (2 * M) + c_r * pr**2 / (2 * mu) + c_t * np.sum(pt**2, 1) / (2 * mu)


# ---------------------------------------------------------------------------------------------
# small vector helpers (all work on many molecules at once)
# ---------------------------------------------------------------------------------------------
def random_unit(rng, n):
    """n random unit vectors, uniform on the sphere."""
    v = rng.normal(size=(n, 3)); return v / np.linalg.norm(v, axis=1, keepdims=True)


def rotate_about(v, ax, ang):
    """Rodrigues rotation of vectors v (n,3) about unit axes ax (n,3) by angles ang (n)."""
    c, s = np.cos(ang)[:, None], np.sin(ang)[:, None]
    return v * c + np.cross(ax, v) * s + ax * np.sum(ax * v, 1, keepdims=True) * (1 - c)


def set_molecules(P, idx, Pc_new, prel_new):
    """Write new centre-of-mass and relative momenta back into the atomic momenta."""
    Pm = P.reshape(-1, 2, 3)
    Pm[idx, 0] = 0.5 * Pc_new + prel_new; Pm[idx, 1] = 0.5 * Pc_new - prel_new


def disjoint_pairs(i, j, n):
    """Keep only pairs (i, j) in which no molecule appears twice, so that all pairs can be
    updated at the same time. Dropped pairs are simply retried at the next step."""
    cnt = np.bincount(np.concatenate([i, j]), minlength=n)
    return (cnt[i] == 1) & (cnt[j] == 1)


# =============================================================================================
# THE MC-QBR METHOD
# =============================================================================================
class MCBand:
    def __init__(self, mol, levels, vq, cfg, rng):
        self.mol, self.lev, self.vq, self.c, self.rng = mol, levels, vq, cfg, rng
        # vibrational period of each band; the phase-space area of band v is delta * tau_v, so the
        # Metropolis acceptance needs the ratio tau_v / tau_v' for equal quantum weight per level
        self.tau = np.array([classical_period(mol.pes, E + cfg["delta"] / 2) for E in levels])
        n = len(vq); self.win = cfg["win"]
        self.H = np.zeros((n, self.win))      # ring buffer: E_vib of every molecule, last W steps
        self.nH = np.zeros(n, int)            # steps since the last correction of each molecule
        self.k = 0                            # ring-buffer position
        # counters for the acceptance-ratio report
        self.st = dict(jump_tried=0, jump_out_of_ladder=0, jump_partner_busy=0,
                       jump_attempt_up=0, jump_attempt_down=0, jump_rej_energy=0, jump_rej_metropolis=0,
                       jumps_up=0, jumps_down=0,
                       wall_flagged=0, reflections=0, refl_lower=0, refl_upper=0,
                       deferred=0, failed=0, wall_partner_busy=0)

    def push(self, Evib):
        """Store this step's E_vib of every molecule in the averaging window."""
        self.H[:, self.k] = Evib; self.k = (self.k + 1) % self.win; self.nH += 1

    def _move(self, P, d, i, j, dE, use_rot):
        """THE RANDOM REFLECTION / JUMP MOVE, for many disjoint pairs (i, j) at once.
        Puts dE into the vibration of molecule i (dE < 0: takes it out).
          use_rot=False (jumps): dE comes from the relative COM motion of (i, j) only.
          use_rot=True  (walls): dE comes from a pool = rotation of i + relative COM motion of
                                 (i, j), both scaled by the same factor.
        Returns a mask of the pairs that were moved."""
        if len(i) == 0:
            return np.zeros(0, bool)
        Pc, prel, r, u, pr, pt = d; rng = self.rng; dt = self.c["dt"]; pes = self.mol.pes
        # step 1: relative velocity g of the pair and its kinetic energy K (reduced mass M/2)
        g = (Pc[i] - Pc[j]) / M; gabs = np.linalg.norm(g, axis=1); K = 0.25 * M * gabs**2
        # step 2: new squared vibrational momentum of i: p_r'^2 = p_r^2 + 2 mu dE
        pr2 = pr[i]**2 + 2 * mu * dE
        # step 3: energy the pool must pay, counted in Verlet's shadow energy (c_r ~ 1)
        pay = (1 + dt**2 * pes.d2V(r[i]) / (6 * mu)) * dE
        # step 4: the pool = relative translation (+ rotation of i for wall moves)
        if use_rot:
            Erot = (1 + dt**2 * pes.dV(r[i]) / (6 * mu * r[i])) * np.sum(pt[i]**2, 1) / (2 * mu)
        else:
            Erot = np.zeros(len(i))
        pool = K + Erot
        # step 5: possible only if the pool can pay and p_r'^2 >= 0 (else: retry next step)
        ok = (pool > 1e-12) & (pool - pay > 0) & (pr2 >= 0)
        i, j, pr2, pool, pay, gabs = i[ok], j[ok], pr2[ok], pool[ok], pay[ok], gabs[ok]
        k = len(i)
        if k:
            # step 6: ONE common scale factor for every member of the pool
            sc = np.sqrt((pool - pay) / pool)
            # step 7: relative velocity of the pair -> new RANDOM direction, scaled magnitude
            Pcm = 0.5 * (Pc[i] + Pc[j])                        # pair COM momentum (kept fixed)
            gn = (gabs * sc)[:, None] * random_unit(rng, k)
            # step 8: rotation of i -> RANDOM angle about the bond (scaled for wall moves)
            pt_s = pt[i] * (sc[:, None] if use_rot else 1.0)
            pt_new = rotate_about(pt_s, u[i], rng.uniform(0, 2 * np.pi, k))
            # step 9: vibration of i -> new magnitude sqrt(pr2) with a RANDOM sign (not p -> -p)
            sign = rng.choice([-1.0, 1.0], size=k)
            prel_i = (sign * np.sqrt(pr2))[:, None] * u[i] + pt_new
            # step 10: write back; partner j only changes its COM momentum
            set_molecules(P, i, Pcm + 0.5 * M * gn, prel_i)
            set_molecules(P, j, Pcm - 0.5 * M * gn, prel[j])
        return ok

    def step(self, X, P):
        """Called after every MD step: (1) Monte-Carlo jumps, (2) band-wall reflections."""
        rng, c, st, n = self.rng, self.c, self.st, len(self.vq)
        d = self.mol.decompose(X, P); Pc, prel, r, u, pr, pt = d
        bound = r < c["r_bound"]                                  # dissociated: left alone

        # ---------------- 1. MONTE-CARLO QUANTUM JUMPS v -> v +- 1 (detailed balance)
        # 1a. molecules that try a jump: probability p_hop, near the well bottom, bound
        i = np.where((rng.random(n) < c["p_hop"]) & (self.mol.pes.V(r) < c["hop_vmax"]) & bound)[0]
        st["jump_tried"] += len(i)
        if len(i):
            # 1b. random direction up or down; reject targets outside the ladder
            vn = self.vq[i] + rng.choice([-1, 1], size=len(i))
            inl = (vn >= 0) & (vn < len(self.lev)); st["jump_out_of_ladder"] += int((~inl).sum())
            i, vn = i[inl], vn[inl]
            # 1c. a random partner j for each, pairs must not share molecules
            j = rng.integers(n - 1, size=len(i)); j += j >= i
            keep = disjoint_pairs(i, j, n); st["jump_partner_busy"] += int((~keep).sum())
            i, j, vn = i[keep], j[keep], vn[keep]
            # 1d. energy of the jump and the pair's relative kinetic energy K
            dE = self.lev[vn] - self.lev[self.vq[i]]
            st["jump_attempt_up"] += int((dE > 0).sum()); st["jump_attempt_down"] += int((dE < 0).sum())
            g = (Pc[i] - Pc[j]) / M; K = 0.25 * M * np.sum(g**2, 1)
            pr2n = pr[i]**2 + 2 * mu * dE
            # 1e. energetically possible?
            poss = (K > 0) & (K - dE > 0) & (pr2n > 0)
            st["jump_rej_energy"] += int((~poss).sum())
            # 1f. Metropolis acceptance A = min(1, sqrt(K'/K) |p_r|/|p_r'| tau_v/tau_v')
            A = np.zeros(len(i))
            A[poss] = np.minimum(1.0, np.sqrt((K[poss] - dE[poss]) / K[poss]) * np.abs(pr[i][poss])
                                 / np.sqrt(pr2n[poss]) * self.tau[self.vq[i][poss]] / self.tau[vn[poss]])
            acc = poss & (rng.random(len(i)) < A)
            st["jump_rej_metropolis"] += int((poss & ~acc).sum())
            # 1g. do the accepted jumps (same random move as the walls, without rotation)
            moved = self._move(P, d, i[acc], j[acc], dE[acc], use_rot=False)
            st["jump_rej_energy"] += int((~moved).sum())
            ia, va, da = i[acc][moved], vn[acc][moved], dE[acc][moved]
            self.vq[ia] = va; self.nH[ia] = 0                      # new level, restart window
            st["jumps_up"] += int((da > 0).sum()); st["jumps_down"] += int((da < 0).sum())

        # ---------------- 2. BAND WALLS WITH RANDOM REFLECTION (the ZPE wall for v = 0)
        d = self.mol.decompose(X, P); Pc, pt = d[0], d[5]           # momenta after the jumps
        avg = self.H.mean(1)                                       # E_vib averaged over 1 period
        lo = self.lev[self.vq]                                     # lower wall E_v (ZPE for v=0)
        # 2a. trigger: full window since last correction, bound, and outside [E_v, E_v + delta]
        i = np.where((self.nH >= self.win) & bound & ((avg < lo) | (avg > lo + c["delta"])))[0]
        st["wall_flagged"] += len(i)
        if len(i) == 0:
            return
        # 2b. target: a random energy inside the band -> energy to add (dE > 0) or remove (dE < 0)
        dE = lo[i] + rng.uniform(0, c["delta"], len(i)) - avg[i]
        # 2c. find a random partner whose pool (relative translation + rotation of i) can pay.
        #     Partners are drawn from molecules that are NOT flagged themselves, so that a flagged
        #     molecule is never blocked by being someone else's partner.
        others = np.setdiff1d(np.arange(n), i, assume_unique=True)
        j = np.full(len(i), -1); todo = np.arange(len(i))
        erot_i = np.sum(pt[i]**2, 1) / (2 * mu)
        for _ in range(c["partner_tries"] if others.size else 0):
            if todo.size == 0:
                break
            jj = others[rng.integers(others.size, size=todo.size)]      # never a flagged molecule
            gg = (Pc[i[todo]] - Pc[jj]) / M
            good = 0.25 * M * np.sum(gg**2, 1) + erot_i[todo] > 1.01 * dE[todo]
            j[todo[good]] = jj[good]; todo = todo[~good]
        found = j >= 0; st["failed"] += int((~found).sum())           # retried next step
        i, j, dE = i[found], j[found], dE[found]
        # 2d. two flagged molecules may pick the same partner: the first keeps it, the other is
        #     retried next step (so no molecule takes part in two moves at once)
        keep = np.zeros(len(i), bool); keep[np.unique(j, return_index=True)[1]] = True
        st["wall_partner_busy"] += int((~keep).sum())
        i, j, dE = i[keep], j[keep], dE[keep]
        # 2e. THE RANDOM REFLECTION (see _move)
        moved = self._move(P, d, i, j, dE, use_rot=True)
        st["deferred"] += int((~moved).sum())                        # near a turning point
        self.nH[i[moved]] = 0                                          # restart its window
        st["reflections"] += int(moved.sum())
        st["refl_lower"] += int((dE[moved] > 0).sum()); st["refl_upper"] += int((dE[moved] < 0).sum())


def acceptance(st):
    """Acceptance ratios from the MCBand counters."""
    att = st.get("jump_attempt_up", 0) + st.get("jump_attempt_down", 0)
    acc = st.get("jumps_up", 0) + st.get("jumps_down", 0)
    f = lambda a, b: float(a / b) if b else float("nan")
    return dict(jump_attempted=int(att), jump_accepted=int(acc),
                jump_acceptance_ratio=f(acc, att),
                jump_acceptance_up=f(st.get("jumps_up", 0), st.get("jump_attempt_up", 0)),
                jump_acceptance_down=f(st.get("jumps_down", 0), st.get("jump_attempt_down", 0)),
                net_up_minus_down=int(st.get("jumps_up", 0) - st.get("jumps_down", 0)),
                wall_flagged=int(st.get("wall_flagged", 0)), reflections=int(st.get("reflections", 0)),
                reflection_success_ratio=f(st.get("reflections", 0), st.get("wall_flagged", 0)))


def print_acceptance(st, title=""):
    """Print the full acceptance-ratio table."""
    a = acceptance(st)
    print(f"  ---- acceptance report {title}")
    print(f"   Metropolis jumps v -> v+-1")
    print(f"     tried (p_hop, near well bottom)  : {st['jump_tried']}")
    print(f"     target outside ladder            : {st['jump_out_of_ladder']}")
    print(f"     partner busy (retried later)     : {st['jump_partner_busy']}")
    print(f"     attempted   up / down            : {st['jump_attempt_up']} / {st['jump_attempt_down']}")
    print(f"     rejected: not enough energy      : {st['jump_rej_energy']}")
    print(f"     rejected: Metropolis test        : {st['jump_rej_metropolis']}")
    print(f"     accepted    up / down            : {st['jumps_up']} / {st['jumps_down']}")
    print(f"     ACCEPTANCE RATIO                 : {a['jump_acceptance_ratio']:.4f}   "
          f"(up {a['jump_acceptance_up']:.4f}, down {a['jump_acceptance_down']:.4f})")
    print(f"     net up - down (~0 at equilibrium): {a['net_up_minus_down']}")
    print(f"   Band-wall reflections")
    print(f"     flagged (outside band)           : {st['wall_flagged']}")
    print(f"     done   lower (ZPE side) / upper  : {st['refl_lower']} / {st['refl_upper']}")
    print(f"     deferred (turning point)         : {st['deferred']}")
    print(f"     no partner / partner busy        : {st['failed']} / {st['wall_partner_busy']}")
    print(f"     REFLECTION SUCCESS RATIO         : {a['reflection_success_ratio']:.4f}", flush=True)


# =============================================================================================
# INITIAL CONDITIONS (Monte-Carlo sampling inside the quantized phase-space bands)
# =============================================================================================
def initial_conditions(pes, levels, cfg, rng):
    n, kT, delta = cfg["nmol"], KB * cfg["temp"], cfg["delta"]
    # step 1: level of each molecule from quantum Boltzmann statistics
    w = np.exp(-(levels - levels[0]) / kT); w /= w.sum()
    vq = rng.choice(len(levels), size=n, p=w)
    # step 2: (r, p_r) uniform inside the band [E_v, E_v + delta] by rejection sampling
    r_s, pr_s = np.empty(n), np.empty(n)
    rr = np.linspace(0.40, 1.60, 4001)
    if n <= 5000:
        # one molecule at a time (same random sequence as version 3, so small runs are reproducible)
        for m in range(n):
            Emax = levels[vq[m]] + delta
            ok = rr[pes.V(rr) <= Emax]; prmax = np.sqrt(2 * mu * Emax)
            while True:
                r_, p_ = rng.uniform(ok[0], ok[-1]), rng.uniform(-prmax, prmax)
                E = p_**2 / (2 * mu) + pes.V(r_)
                if levels[vq[m]] <= E <= Emax:
                    r_s[m], pr_s[m] = r_, p_; break
    else:
        # all molecules at once (fast for large n)
        Emax = levels + delta
        rmin = np.array([rr[pes.V(rr) <= E][0] for E in Emax])
        rmax = np.array([rr[pes.V(rr) <= E][-1] for E in Emax])
        pmax = np.sqrt(2 * mu * Emax)
        todo = np.arange(n)
        while todo.size:
            v = vq[todo]
            r_ = rng.uniform(rmin[v], rmax[v]); p_ = rng.uniform(-pmax[v], pmax[v])
            E = p_**2 / (2 * mu) + pes.V(r_)
            okk = (E >= levels[v]) & (E <= Emax[v])
            r_s[todo[okk]] = r_[okk]; pr_s[todo[okk]] = p_[okk]; todo = todo[~okk]
    # step 3: random bond orientation u and a rotation momentum perpendicular to it at temperature T
    u = random_unit(rng, n)
    t = np.cross(u, random_unit(rng, n)); t /= np.linalg.norm(t, axis=1)[:, None]
    prel = pr_s[:, None] * u + t * np.sqrt(2 * mu * rng.exponential(kT, n))[:, None]
    # step 4: centre-of-mass momenta at temperature T, total momentum set to zero
    Pc = rng.normal(0, np.sqrt(M * kT), (n, 3)); Pc -= Pc.mean(0)
    # step 5: molecule positions (periodic grid for QE, random in a large box for Morse)
    if pes.periodic:
        k = int(np.ceil(n ** (1 / 3))); L = cfg["box"]
        g = np.array([[a, b, c] for a in range(k) for b in range(k) for c in range(k)], float)
        g = g[np.sort(rng.choice(len(g), n, replace=False))]
        Xc = (g + 0.25) * L / k
    else:
        Xc = rng.uniform(0, 10 * n ** (1 / 3), (n, 3))
    # step 6: atomic positions and momenta from the molecular quantities
    X = np.empty((n, 2, 3)); P = np.empty((n, 2, 3))
    X[:, 0] = Xc + 0.5 * r_s[:, None] * u; X[:, 1] = Xc - 0.5 * r_s[:, None] * u
    P[:, 0] = 0.5 * Pc + prel; P[:, 1] = 0.5 * Pc - prel
    return X.reshape(-1, 3), P.reshape(-1, 3), vq


# =============================================================================================
# COLLISION BATH (morse backend only): small-angle atom-atom collisions between molecules
# =============================================================================================
def collisions(X, P, mol, cfg, rng):
    """Energy exchange between Morse molecules (which have no intermolecular forces).
    Momentum is conserved exactly; |g| is rescaled by O(dt^2) so that Verlet's shadow energy
    is conserved exactly. All collisions of one step are done at once (disjoint pairs)."""
    Xm = X.reshape(-1, 2, 3); Pm = P.reshape(-1, 2, 3); n = len(Pm); amax = np.radians(cfg["coll_angle"])
    # step 1: number of collisions this step and random colliding molecule pairs
    k = rng.poisson(cfg["coll_freq"] * n * cfg["dt_fs"])
    if k == 0:
        return
    i = rng.integers(n, size=k); j = rng.integers(n - 1, size=k); j += j >= i
    keep = disjoint_pairs(i, j, n); i, j = i[keep], j[keep]; k = len(i)
    a = rng.integers(0, 2, k); b = rng.integers(0, 2, k); idx = np.arange(k)   # which atoms
    # step 2: relative momentum of the two atoms, rotated by a small random angle
    pa, pb = Pm[i, a], Pm[j, b]; pc = 0.5 * (pa + pb); gv = pa - pb; g = np.linalg.norm(gv, axis=1)
    ax = np.cross(gv, random_unit(rng, k)); axn = np.linalg.norm(ax, axis=1)
    ok = (g > 0) & (axn > 0); ax[ok] /= axn[ok][:, None]
    nhat = np.zeros_like(gv)
    nhat[ok] = rotate_about(gv[ok], ax[ok], rng.uniform(0, amax, ok.sum())) / g[ok][:, None]
    # step 3: shadow kinetic energy before, and K(s) for new |g| = s (exactly quadratic in s)
    K0 = mol.shadow_kin(Xm[i], Pm[i]) + mol.shadow_kin(Xm[j], Pm[j])

    def Ks(s):
        Pi, Pj = Pm[i].copy(), Pm[j].copy()
        Pi[idx, a] = pc + 0.5 * s * nhat; Pj[idx, b] = pc - 0.5 * s * nhat
        return mol.shadow_kin(Xm[i], Pi) + mol.shadow_kin(Xm[j], Pj)
    k0, kp, km = Ks(0.0), Ks(1.0), Ks(-1.0)
    qa, qb, qc = 0.5 * (kp + km) - k0, 0.5 * (kp - km), k0 - K0
    disc = qb**2 - 4 * qa * qc
    ok &= (disc >= 0) & (qa > 0)
    # step 4: root closest to the old |g| -> exact shadow-energy conservation; apply
    sq = np.sqrt(np.where(ok, disc, 0.0)); qa_ = np.where(ok, qa, 1.0)
    r1, r2 = (-qb + sq) / (2 * qa_), (-qb - sq) / (2 * qa_)
    s = np.where(np.abs(r1 - g) < np.abs(r2 - g), r1, r2)
    Pm[i[ok], a[ok]] = pc[ok] + 0.5 * s[ok][:, None] * nhat[ok]
    Pm[j[ok], b[ok]] = pc[ok] - 0.5 * s[ok][:, None] * nhat[ok]


# =============================================================================================
# MASTER DATA FILE: every quantity of every molecule, written frame by frame to disk
# =============================================================================================
# columns of the system CSV (one line per recorded step)
SYSTEM_COLS = ["step", "t_fs", "KE_total_eV", "PE_total_eV", "Etot_eV", "KE_trans_eV", "KE_rot_eV",
               "KE_vib_eV", "Evib_total_eV", "T_trans_K", "T_rot_K", "mean_Evib_minus_ZPE_meV",
               "pct_below_ZPE", "spread_meV", "P_total", "n_dissociated", "n_v0", "n_v1", "n_v2",
               "reflections", "jumps_up", "jumps_down", "jump_acceptance"]


def _master_fields(nm):
    """Per-frame entries of the master file: name -> (shape per frame, data type, unit/meaning)."""
    return {
        "step":       ((), "i8", "MD step"),
        "t_fs":       ((), "f8", "time (fs)"),
        "KE_total":   ((), "f8", "kinetic energy of ALL atoms (eV)"),
        "PE_total":   ((), "f8", "potential energy of the whole system (eV); QE: DFT total energy"),
        "Etot":       ((), "f8", "KE_total + PE_total (eV)"),
        "positions":  ((2 * nm, 3), "f4", "atom positions (Angstrom); atoms 2k, 2k+1 = molecule k"),
        "velocities": ((2 * nm, 3), "f4", "atom velocities (Angstrom/fs); momentum = mass * velocity"),
        "forces":     ((2 * nm, 3), "f4", "forces on atoms (eV/Angstrom)"),
        "r":          ((nm,), "f4", "bond length (Angstrom)"),
        "p_r":        ((nm,), "f4", "radial (vibrational) momentum (amu Angstrom/fs)"),
        "level_v":    ((nm,), "i1", "quantum level v of MC-QBR (-1 for traditional MD)"),
        "Ekin":       ((nm,), "f4", "kinetic energy of the molecule = Ekin_trans + Ekin_rot + Ekin_vib (eV)"),
        "Ekin_trans": ((nm,), "f4", "kinetic energy of centre-of-mass motion (eV)"),
        "Ekin_rot":   ((nm,), "f4", "kinetic energy of rotation (eV)"),
        "Ekin_vib":   ((nm,), "f4", "kinetic energy of vibration, p_r^2/2mu (eV)"),
        "Epot_bond":  ((nm,), "f4", "bond potential energy V(r), zero at r_e (eV)"),
        "Evib":       ((nm,), "f4", "vibrational energy, measured from the rotating-molecule minimum (eV)"),
        "Evib_avg":   ((nm,), "f4", "E_vib averaged over one vibrational period (eV); the leakage measure"),
    }


class MasterWriter:
    """Writes the MASTER DATA FILE of one run.
      <outdir>/master_<backend>_<method>.h5   (HDF5; without h5py: a folder of .npy files)
          one frame every master_every steps: positions, velocities, forces and all energies of
          every molecule, plus metadata (ZPE, levels, units, settings)
      <outdir>/system_<backend>_<method>.csv
          one line per recorded step: kinetic, potential and total energy of the system,
          temperatures, leakage, level populations, reflections, acceptance
    Everything goes straight to disk, so memory does not grow with the length of the run."""

    def __init__(self, cfg, n, levels, s0, restart):
        self.c = cfg; self.n = n
        self.nm = n if cfg["master_nmol"] <= 0 else min(n, cfg["master_nmol"])   # molecules in file
        self.me = cfg["master_every"]                                            # steps per frame
        tag = f"{cfg['backend']}_{cfg['method']}"
        self.fields = _master_fields(self.nm)
        nframes = cfg["steps"] // self.me + 1 if self.me else 0
        keep = s0 // self.me + 1 if (restart and self.me) else 0      # frames already on disk
        meta = dict(ZPE_eV=float(levels[0]), levels_eV=[float(x) for x in levels], n_molecules=n,
                    n_molecules_in_file=self.nm, mass_amu=m_H, isotope=cfg["isotope"],
                    backend=cfg["backend"], method=cfg["method"], seed=cfg["seed"], temp_K=cfg["temp"],
                    dt_fs=cfg["dt_fs"], master_every=self.me, delta_eV=cfg["delta"],
                    box_A=float(cfg.get("box", 0.0)), units={k: v[2] for k, v in self.fields.items()})
        self.xyz = None
        # ---- step 1: the per-frame file
        if self.me:
            per = sum(int(np.prod(sh or (1,))) * np.dtype(dt).itemsize for sh, dt, _ in self.fields.values())
            print(f"  master data file: {nframes} frames x {self.nm} molecules, "
                  f"about {per * nframes / 1e9:.2f} GB before compression", flush=True)
            try:
                import h5py
                self.kind = "h5"; self.path = os.path.join(cfg["outdir"], f"master_{tag}.h5")
                new = not (restart and os.path.exists(self.path))
                self.f = h5py.File(self.path, "w" if new else "a")
                for k, (sh, dt, unit) in self.fields.items():
                    if new:                                   # growable datasets, one row per frame
                        d = self.f.create_dataset(k, shape=(0,) + sh, maxshape=(None,) + sh, dtype=dt,
                                                  chunks=(1,) + sh if sh else (256,),
                                                  compression="gzip" if sh else None,
                                                  compression_opts=1 if sh else None)
                        d.attrs["unit"] = unit
                    else:                                     # restart: drop frames after checkpoint
                        self.f[k].resize(keep, axis=0)
                self.f.attrs["meta"] = json.dumps(meta)
            except ImportError:
                self.kind = "npy"; self.path = os.path.join(cfg["outdir"], f"master_{tag}")
                os.makedirs(self.path, exist_ok=True)
                mode = "r+" if (restart and os.path.exists(os.path.join(self.path, "Evib.npy"))) else "w+"
                self.mm = {k: np.lib.format.open_memmap(os.path.join(self.path, f"{k}.npy"), mode=mode,
                                                        dtype=dt, shape=(nframes,) + sh)
                           for k, (sh, dt, unit) in self.fields.items()}
                json.dump(meta, open(os.path.join(self.path, "meta.json"), "w"), indent=1)
                print("  (h5py not installed: master data written as .npy files; "
                      "pip install h5py to get one .h5 file)", flush=True)
            if cfg["master_xyz"]:                             # optional text copy for viewers
                xp = os.path.join(cfg["outdir"], f"master_{tag}.extxyz")
                if restart and os.path.exists(xp):
                    self._truncate_xyz(xp, s0)
                self.xyz = open(xp, "a" if restart else "w")
        # ---- step 2: the system CSV (cut back to the checkpoint on a restart)
        self.csv_path = os.path.join(cfg["outdir"], f"system_{tag}.csv")
        if restart and os.path.exists(self.csv_path):
            lines = open(self.csv_path).read().splitlines()
            lines = [lines[0]] + [l for l in lines[1:] if l and int(l.split(",")[0]) <= s0]
            open(self.csv_path, "w").write("\n".join(lines) + "\n")
            self.csv = open(self.csv_path, "a")
        else:
            self.csv = open(self.csv_path, "w"); self.csv.write(",".join(SYSTEM_COLS) + "\n")

    @staticmethod
    def _truncate_xyz(path, s0):
        """Keep only the extended-XYZ frames up to step s0 (after a restart)."""
        out, lines, k = [], open(path).read().splitlines(), 0
        while k < len(lines):
            nat = int(lines[k]); step = int(re.search(r"step=(\d+)", lines[k + 1]).group(1))
            if step <= s0:
                out += lines[k:k + 2 + nat]
            k += 2 + nat
        open(path, "w").write("\n".join(out) + ("\n" if out else ""))

    def system_row(self, row):
        """Write one line of system totals (every recorded step)."""
        self.csv.write(",".join(f"{row[c]:.10g}" if isinstance(row[c], float) else str(row[c])
                                for c in SYSTEM_COLS) + "\n")

    def frame(self, s, X, P, F, E, KE, full, vq, avg):
        """Write one frame with every quantity of the first nm molecules (every master_every steps)."""
        if not self.me or s % self.me:
            return
        nm, k = self.nm, s // self.me
        d = dict(step=s, t_fs=s * self.c["dt_fs"], KE_total=KE, PE_total=E, Etot=E + KE,
                 positions=X[:2 * nm], velocities=P[:2 * nm] / m_H / T_UNIT, forces=F[:2 * nm],
                 r=full["r"][:nm], p_r=full["pr"][:nm] / T_UNIT,
                 level_v=(vq[:nm] if vq is not None else -np.ones(nm)),
                 Ekin=full["Ekin"][:nm], Ekin_trans=full["Et"][:nm], Ekin_rot=full["Er"][:nm],
                 Ekin_vib=full["Kv"][:nm], Epot_bond=full["Vb"][:nm], Evib=full["Evib"][:nm],
                 Evib_avg=avg[:nm])
        if self.kind == "h5":
            for key, v in d.items():
                ds = self.f[key]; ds.resize(k + 1, axis=0); ds[k] = v
        else:
            for key, v in d.items():
                self.mm[key][k] = v
        if self.xyz is not None:
            L = self.c.get("box", 0.0)
            lat = f'Lattice="{L} 0 0 0 {L} 0 0 0 {L}" pbc="T T T" ' if L else ""
            self.xyz.write(f"{2 * nm}\n{lat}Properties=species:S:1:pos:R:3:velo:R:3:forces:R:3 "
                           f"step={s} time_fs={s * self.c['dt_fs']:.3f} energy={E + KE:.8f}\n")
            sym = "H" if self.c["isotope"] == "H" else "D"
            for x, v, f in zip(d["positions"], d["velocities"], d["forces"]):
                self.xyz.write(f"{sym} {x[0]:.6f} {x[1]:.6f} {x[2]:.6f} {v[0]:.7f} {v[1]:.7f} {v[2]:.7f} "
                               f"{f[0]:.6f} {f[1]:.6f} {f[2]:.6f}\n")

    def flush(self):
        """Make sure everything written so far is on disk (called before every checkpoint)."""
        self.csv.flush()
        if self.me:
            if self.kind == "h5":
                self.f.flush()
            else:
                for m_ in self.mm.values():
                    m_.flush()
            if self.xyz is not None:
                self.xyz.flush()

    def close(self):
        self.flush(); self.csv.close()
        if self.me:
            if self.kind == "h5":
                self.f.close()
            if self.xyz is not None:
                self.xyz.close()
        print(f"  master data: {self.path if self.me else '(frames off)'}  and  {self.csv_path}", flush=True)


def load_master(path):
    """Read a master data file into a dict of numpy arrays (+ 'meta' with ZPE, levels, units).
    path = the .h5 file, or the folder of .npy files."""
    if path.endswith(".h5"):
        import h5py
        with h5py.File(path, "r") as f:
            out = {k: f[k][()] for k in f.keys()}; out["meta"] = json.loads(f.attrs["meta"])
    else:
        out = {os.path.basename(f)[:-4]: np.load(f, mmap_mode="r") for f in glob.glob(os.path.join(path, "*.npy"))}
        out["meta"] = json.load(open(os.path.join(path, "meta.json")))
    return out


def show_master(path):
    """Print what is in a master data file."""
    d = load_master(path); meta = d.pop("meta")
    print(f"master data file {path}")
    print(f"  {meta['method']} / {meta['backend']}, {meta['n_molecules_in_file']} of {meta['n_molecules']} "
          f"molecules, ZPE = {meta['ZPE_eV']:.4f} eV, one frame every {meta['master_every']} steps")
    for k in _master_fields(1):
        if k in d:
            print(f"  {k:11s} {str(d[k].shape):22s} {meta['units'][k]}")
    print(f"  load in Python:  import zpe_mcband as Z;  d = Z.load_master('{path}');  d['Evib'][frame, molecule]")


# =============================================================================================
# MD DRIVER
# =============================================================================================
def run(cfg):
    # ---- step 1: isotope, random numbers, box
    set_isotope(cfg["isotope"])
    rng = np.random.default_rng(cfg["seed"])
    if cfg["backend"] == "qe" and cfg["box"] <= 0:
        cfg["box"] = float((cfg["density_a3"] * cfg["nmol"]) ** (1 / 3))
    # ---- step 2: potential (Morse or QE)
    if cfg["backend"] == "morse":
        pes = MorsePES()
    else:
        pes = QESocketPES(cfg) if cfg["qe_mode"] == "socket" else QEPES(cfg)
    # ---- step 3: quantum levels; levels[0] is the ZPE (the lower wall for v = 0)
    levels = quantum_levels(pes, cfg["nlev"]); ZPE = levels[0]
    # ---- step 4: time step and averaging window (one vibrational period)
    omega = np.sqrt(pes.d2V(pes.re) / mu)
    cfg["dt"] = cfg["dt_fs"] / T_UNIT
    cfg["win"] = max(5, int(round(cfg["win_periods"] * 2 * np.pi / omega * T_UNIT / cfg["dt_fs"])))
    mol = Molecules(pes, cfg)
    # ---- step 5: starting state (identical for both methods with the same seed)
    X, P, vq = initial_conditions(pes, levels, cfg, rng)
    n = len(vq); ns = min(n, cfg["store_nmol"])             # ns molecules are stored in detail
    rng_dyn = np.random.default_rng(cfg["seed"] + 1000)     # separate stream for the dynamics
    band = MCBand(mol, levels, vq, cfg, rng_dyn) if cfg["method"] == "mcband" else None
    print(f"[{cfg['backend']}/{cfg['method']}] {n} molecules, levels (eV) = {np.round(levels, 4)}  "
          f"ZPE = {ZPE:.4f}  window = {cfg['win']} steps", flush=True)

    # ---- step 6: storage. Only averages, histograms and ns molecules are kept, so memory stays
    #      small for 50 000 molecules
    rec = {k: [] for k in ("t", "Etot", "Ptot", "Evib", "Erot", "Etrans", "below", "below_inst",
                           "above", "spread", "pops", "ndiss", "acc_ratio", "reflections", "hist")}
    Evib_mol, ps_r, ps_pr, traj = [], [], [], []
    nw = max(1, cfg["win"] // cfg["record_every"])          # records per vibrational period
    Rbuf = np.zeros((nw, n)); Rk = 0; Rn = 0                 # ring buffer for period averages
    pe = cfg["print_every"] or 100 * cfg["record_every"]
    pe = max(cfg["record_every"], (pe // cfg["record_every"]) * cfg["record_every"])
    t0 = time.time(); s0 = 0; skip_first = False

    # ---- step 7: restart from a checkpoint if asked
    ckpt = os.path.join(cfg["outdir"], f"checkpoint_{cfg['backend']}_{cfg['method']}_{cfg['seed']}.pkl")
    if cfg["restart"] and os.path.exists(ckpt):
        S = pickle.load(open(ckpt, "rb"))
        X, P, vq, s0, rec = S["X"], S["P"], S["vq"], S["step"], S["rec"]
        Evib_mol, ps_r, ps_pr, traj = S["Evib_mol"], S["ps_r"], S["ps_pr"], S["traj"]
        Rbuf, Rk, Rn = S["Rbuf"], S["Rk"], S["Rn"]
        rng.bit_generator.state = S["rng"]; rng_dyn.bit_generator.state = S["rng_dyn"]
        if band:
            band.vq = vq; band.H, band.nH, band.k, band.st = S["H"], S["nH"], S["k"], S["bst"]
        skip_first = True
        print(f"  restarted from {ckpt} at step {s0}", flush=True)
    os.makedirs(cfg["outdir"], exist_ok=True)

    # ---- step 7b: master data file (frames only on recorded steps, so master_every is rounded
    #      up to a multiple of record_every)
    if cfg["master_every"]:
        re_ = cfg["record_every"]; cfg["master_every"] = -(-cfg["master_every"] // re_) * re_
    mw = MasterWriter(cfg, n, levels, s0, restart=skip_first)

    # ---- step 8: the MD loop
    E, F = pes.energy_forces(X); dt = cfg["dt"]
    for s in range(s0, cfg["steps"] + 1):
        # 8a. positions of the stored molecules (optional)
        if cfg["traj_every"] and s % cfg["traj_every"] == 0 and not (skip_first and s == s0):
            traj.append(X[:2 * ns].astype(np.float32).copy())
        # 8b. record energies and statistics
        if s % cfg["record_every"] == 0 and not (skip_first and s == s0):
            full = mol.energies_full(X, P)                    # all energies of every molecule
            Et, Er, Ev, r = full["Et"], full["Er"], full["Evib"], full["r"]
            KE = np.sum(P**2) / (2 * m_H)                       # kinetic energy of all atoms
            Rbuf[Rk] = Ev; Rk = (Rk + 1) % nw; Rn = min(Rn + 1, nw)
            avg = Rbuf[:Rn].mean(0)                           # period-averaged E_vib per molecule
            ok = r < cfg["r_bound"]
            rec["t"].append(s * cfg["dt_fs"]); rec["Etot"].append(E + KE)
            rec["Ptot"].append(float(np.linalg.norm(P.sum(0))))
            rec["Evib"].append(Ev[ok].mean()); rec["Erot"].append(Er[ok].mean()); rec["Etrans"].append(Et.mean())
            rec["below_inst"].append(float(np.mean(Ev[ok] < ZPE)))
            rec["below"].append(float(np.mean(avg[ok] < ZPE - 0.010)))   # ZPE leakage measure
            rec["above"].append(float(np.mean(avg[ok] > ZPE + 0.050)))
            rec["spread"].append(float(avg[ok].std()))
            rec["pops"].append(np.bincount((vq if band else np.zeros(n, int))[ok], minlength=len(levels)) / ok.sum())
            rec["ndiss"].append(int((~ok).sum()))
            rec["hist"].append(np.histogram(avg[ok] - ZPE, HIST_EDGES)[0].astype(np.int32))
            rec["acc_ratio"].append(acceptance(band.st)["jump_acceptance_ratio"] if band else np.nan)
            rec["reflections"].append(band.st["reflections"] if band else 0)
            # master data file: system totals (every record) and full frames (every master_every)
            cnt = np.bincount((vq if band else np.zeros(n, int))[ok], minlength=3)
            bst = band.st if band else {}
            mw.system_row(dict(
                step=s, t_fs=s * cfg["dt_fs"], KE_total_eV=float(KE), PE_total_eV=float(E), Etot_eV=float(E + KE),
                KE_trans_eV=float(Et.sum()), KE_rot_eV=float(Er.sum()), KE_vib_eV=float(full["Kv"].sum()),
                Evib_total_eV=float(Ev.sum()), T_trans_K=float(2 * Et.mean() / (3 * KB)),
                T_rot_K=float(Er[ok].mean() / KB), mean_Evib_minus_ZPE_meV=float((Ev[ok].mean() - ZPE) * 1e3),
                pct_below_ZPE=float(100 * rec["below"][-1]), spread_meV=float(1e3 * rec["spread"][-1]),
                P_total=float(rec["Ptot"][-1]), n_dissociated=int((~ok).sum()),
                n_v0=int(cnt[0]), n_v1=int(cnt[1]), n_v2=int(cnt[2:].sum()),
                reflections=int(bst.get("reflections", 0)), jumps_up=int(bst.get("jumps_up", 0)),
                jumps_down=int(bst.get("jumps_down", 0)), jump_acceptance=float(rec["acc_ratio"][-1])))
            mw.frame(s, X, P, F, E, KE, full, vq if band else None, avg)
            Evib_mol.append(Ev[:ns].astype(np.float32))
            sub = mol.decompose(X[:2 * ns], P[:2 * ns])
            ps_r.append(sub[2].astype(np.float32)); ps_pr.append(sub[4].astype(np.float32))
            # 8c. progress line (includes the acceptance ratio for MC-QBR)
            if s % pe == 0:
                line = (f"  t = {s*cfg['dt_fs']:8.1f} fs  Etot = {E+KE:.6f} eV (dE/molecule = {(E+KE-rec['Etot'][0])*1e3/n:+.4f} meV)"
                        f"  <E_vib>-ZPE = {(Ev[ok].mean()-ZPE)*1e3:+6.1f} meV  below ZPE = {100*rec['below'][-1]:5.1f} %"
                        f"  T_trans = {2*Et.mean()/(3*KB):6.0f} K")
                if band:
                    line += f"  jump acc = {rec['acc_ratio'][-1]:.3f}  reflections = {band.st['reflections']}"
                print(line + f"  [{time.time()-t0:.0f} s]", flush=True)
        # 8d. full acceptance table every acc_every steps
        if band and cfg["acc_every"] and s > s0 and s % cfg["acc_every"] == 0:
            print_acceptance(band.st, f"at t = {s*cfg['dt_fs']:.1f} fs")
        if s == cfg["steps"]:
            break
        # 8e. checkpoint (state at step s, after recording, before the step s -> s+1)
        if cfg["ckpt_every"] and s > s0 and s % cfg["ckpt_every"] == 0:
            S = dict(X=X, P=P, vq=vq, step=s, rec=rec, Evib_mol=Evib_mol, ps_r=ps_r, ps_pr=ps_pr,
                     traj=traj, Rbuf=Rbuf, Rk=Rk, Rn=Rn,
                     rng=rng.bit_generator.state, rng_dyn=rng_dyn.bit_generator.state)
            if band:
                S.update(H=band.H, nH=band.nH, k=band.k, bst=band.st)
            mw.flush()                                           # master data safely on disk first
            pickle.dump(S, open(ckpt + ".tmp", "wb")); os.replace(ckpt + ".tmp", ckpt)
        # 8f. velocity-Verlet step: half kick, drift, new forces, half kick
        P += 0.5 * dt * F; X += dt * P / m_H
        E, F = pes.energy_forces(X); P += 0.5 * dt * F
        # 8g. collision bath (Morse only; QE has real intermolecular forces)
        if cfg["backend"] == "morse":
            collisions(X, P, mol, cfg, rng_dyn)
        # 8h. MC-QBR correction: store E_vib, then jumps and ZPE/band-wall reflections
        if band:
            band.push(mol.energies(X, P)[2]); band.step(X, P)
    if hasattr(pes, "close"):
        pes.close()
    mw.close()

    # ---- step 9: pack results
    out = {k: np.array(v) for k, v in rec.items()}
    out["Evib_mol"] = np.array(Evib_mol); out["ps_r"] = np.array(ps_r); out["ps_pr"] = np.array(ps_pr)
    out["levels"] = levels; out["hist_edges"] = HIST_EDGES; out["mu"] = np.array(mu)
    rr = np.linspace(0.40, 1.60, 1201); out["Vgrid_r"] = rr; out["Vgrid_V"] = pes.V(rr)   # for plots
    if traj:
        out["traj"] = np.array(traj); out["box"] = np.array(cfg.get("box", 0.0))
    out["stats"] = band.st if band else {}
    if band:
        print_acceptance(band.st, "(final)")
    return out


# =============================================================================================
# SUMMARY AND OUTPUT
# =============================================================================================
def summarize(res, cfg):
    """Numbers from the second half of the run (the first half is equilibration)."""
    h = len(res["t"]) // 2; lev = res["levels"]
    T = 2 * res["Etrans"][h:].mean() / (3 * KB); Tr = res["Erot"][h:].mean() / KB
    kT = KB * (3 * T + 2 * Tr) / 5
    w = np.exp(-(lev - lev[0]) / kT); bz = w / w.sum()             # quantum Boltzmann populations
    E0 = res["Etot"][0]
    return dict(T_trans=T, T_rot=Tr, Evib_mean=float(res["Evib"][h:].mean()),
                Evib_quantum=float((lev * bz).sum()), ZPE=float(lev[0]),
                pct_below_ZPE=float(100 * res["below"][h:].mean()),
                pct_above_ZPE_50meV=float(100 * res["above"][h:].mean()),
                spread_meV=float(1e3 * res["spread"][h:].mean()),
                pops=res["pops"][h:].mean(0).tolist(), pops_boltzmann=bz.tolist(),
                Etot_max_dev_eV=float(np.abs(res["Etot"] - E0).max()),
                Etot_rel_drift=float((res["Etot"][-10:].mean() - res["Etot"][:10].mean()) / abs(E0)),
                Ptot_max=float(res["Ptot"].max()), dissociated=int(res["ndiss"].max()),
                stats=res["stats"], acceptance=acceptance(res["stats"]) if res["stats"] else {})


def save(results, cfg):
    os.makedirs(cfg["outdir"], exist_ok=True)
    lab = {"qct": "Traditional MD", "mcband": "MC-QBR method"}
    summ = {}
    for m, res in results.items():
        summ[m] = summarize(res, cfg)
        # binary data for re-plotting and analysis
        np.savez(os.path.join(cfg["outdir"], f"{cfg['backend']}_{m}.npz"), **{k: v for k, v in res.items() if k != "stats"})
        # time series as CSV (opens in Excel / Origin)
        cols = ("t", "Etot", "Ptot", "Evib", "Erot", "Etrans", "below", "above", "spread", "acc_ratio", "reflections")
        np.savetxt(os.path.join(cfg["outdir"], f"{cfg['backend']}_{m}_timeseries.csv"),
                   np.column_stack([res[c] for c in cols]), delimiter=",", header=",".join(cols), comments="")
    json.dump(dict(config={k: v for k, v in cfg.items()}, results=summ),
              open(os.path.join(cfg["outdir"], f"{cfg['backend']}_summary.json"), "w"), indent=1, default=float)
    # printed summary
    for m, s in summ.items():
        print(f"\n[{lab[m]}]")
        print(f"  <E_vib> = {s['Evib_mean']:.4f} eV   quantum = {s['Evib_quantum']:.4f} eV   ZPE = {s['ZPE']:.4f} eV")
        print(f"  molecules >10 meV below ZPE (period-averaged): {s['pct_below_ZPE']:.2f} %   "
              f"spread = {s['spread_meV']:.1f} meV   T_trans = {s['T_trans']:.0f} K   T_rot = {s['T_rot']:.0f} K")
        print(f"  total energy: max |dE| = {s['Etot_max_dev_eV']:.2e} eV, relative drift = {s['Etot_rel_drift']:.1e}"
              f";  max |P_total| = {s['Ptot_max']:.1e}")
        if m == "mcband":
            print(f"  populations {np.round(s['pops'], 4)}  vs Boltzmann {np.round(s['pops_boltzmann'], 4)}")
            a = s["acceptance"]
            print(f"  jump acceptance ratio = {a['jump_acceptance_ratio']:.4f}  "
                  f"reflection success ratio = {a['reflection_success_ratio']:.4f}")
    make_plots(cfg["outdir"])
    print(f"\nresults written to {os.path.abspath(cfg['outdir'])}")


def show_acceptance(path):
    """Print the acceptance tables of a finished run (summary .json file or its folder)."""
    files = [path] if path.endswith(".json") else sorted(glob.glob(os.path.join(path, "*_summary.json")))
    for f in files:
        S = json.load(open(f))
        for m, s in S["results"].items():
            if s.get("stats"):
                print_acceptance(s["stats"], f"{f} [{m}]")
            else:
                print(f"  {f} [{m}]: traditional MD has no Monte-Carlo moves")


# =============================================================================================
# VISUALISATION
# =============================================================================================
def make_plots(outdir):
    """Figures from the saved .npz files:
      overview.png        6 panels: E_vib vs ZPE, leakage, energy conservation, populations,
                          E_vib distribution, acceptance ratio
      phase_space.png     (r, p_r) of the stored molecules with the ZPE and band contours
      molecule_traces.png E_vib(t) of six individual molecules"""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
    C = {"qct": "#e8700c", "mcband": "#1f6fd1"}; LAB = {"qct": "Traditional MD", "mcband": "MC-QBR"}
    # step 1: load what exists in the folder
    data = {}
    for m in ("qct", "mcband"):
        f = sorted(glob.glob(os.path.join(outdir, f"*_{m}.npz")))
        if f:
            data[m] = dict(np.load(f[0]))
    if not data:
        print(f"no results found in {outdir}"); return
    sj = sorted(glob.glob(os.path.join(outdir, "*_summary.json")))
    S = json.load(open(sj[0])) if sj else {"config": {}, "results": {}}
    delta = S["config"].get("delta", 0.020)
    z0 = next(iter(data.values())); lev = z0["levels"]; zpe = lev[0]

    # step 2: overview figure (six panels)
    fig, ax = plt.subplots(2, 3, figsize=(15, 8.5)); ax = ax.ravel()
    for m, z in data.items():
        ax[0].plot(z["t"], (z["Evib"] - zpe) * 1e3, color=C[m], lw=1.2, label=LAB[m])
        ax[1].plot(z["t"], 100 * z["below"], color=C[m], lw=1.2, label=LAB[m])
        ax[2].plot(z["t"], (z["Etot"] - z["Etot"][0]) * 1e3, color=C[m], lw=0.8, label=LAB[m])
        h = z["hist"][len(z["hist"]) // 2:].sum(0).astype(float)      # second half
        if h.sum() > 0:
            ce = 0.5 * (z["hist_edges"][1:] + z["hist_edges"][:-1]) * 1e3
            ax[4].step(ce, h / h.sum() / 2.0, where="mid", color=C[m], lw=1.4, label=LAB[m])
        if m == "mcband":
            ax[5].plot(z["t"], z["acc_ratio"], color=C[m], lw=1.2, label="jump acceptance ratio")
    ax[0].axhline(0, color="k", lw=0.7, ls=":")
    ax[0].set(xlabel="t (fs)", ylabel="<E_vib> - ZPE (meV)", title="(a) Mean vibrational energy")
    ax[1].set(xlabel="t (fs)", ylabel="% molecules > 10 meV below ZPE", title="(b) ZPE leakage (period-averaged)")
    ax[2].set(xlabel="t (fs)", ylabel="E_tot(t) - E_tot(0) (meV)", title="(c) Total energy conservation")
    mc = S["results"].get("mcband")
    if mc:
        x = np.arange(len(mc["pops"]))
        ax[3].bar(x - 0.18, mc["pops_boltzmann"], 0.36, color="#bbbbbb", label="quantum Boltzmann")
        ax[3].bar(x + 0.18, mc["pops"], 0.36, color=C["mcband"], label="MC-QBR")
        ax[3].set_yscale("log"); ax[3].set_xticks(x); ax[3].set_xticklabels([f"v={v}" for v in x])
    ax[3].set(ylabel="population (second half)", title="(d) Vibrational level populations")
    ax[4].axvline(0, color="k", lw=0.7, ls=":"); ax[4].axvspan(0, delta * 1e3, color=C["mcband"], alpha=0.12)
    ax[4].set(xlim=(-150, 250), xlabel="E_vib - ZPE (meV), period-averaged", ylabel="probability per meV",
              title="(e) Distribution over molecules (shaded: v=0 band)")
    if mc:
        a = mc["acceptance"]
        ax[5].set_title(f"(f) Metropolis acceptance (final {a['jump_acceptance_ratio']:.3f}; "
                        f"{a['reflections']} reflections)")
    else:
        ax[5].set_title("(f) Metropolis acceptance (MC-QBR only)")
    ax[5].set(xlabel="t (fs)", ylabel="accepted / attempted jumps", ylim=(0, 1))
    for a_ in ax:
        a_.grid(alpha=0.25)
        if a_.get_legend_handles_labels()[0]:
            a_.legend(fontsize=8, frameon=False)
    fig.suptitle(f"ZPE leakage: traditional MD vs MC-QBR ({S['config'].get('nmol', '?')} molecules, "
                 f"T = {S['config'].get('temp', 0):.0f} K, {S['config'].get('backend', '')})")
    fig.tight_layout(); fig.savefig(os.path.join(outdir, "overview.png"), dpi=150); plt.close(fig)

    # step 3: phase-space figure with the ZPE and band contours (J = 0 contours)
    fig, ax = plt.subplots(1, len(data), figsize=(6.5 * len(data), 5), squeeze=False); ax = ax[0]
    rng = np.random.default_rng(0)
    for a_, (m, z) in zip(ax, data.items()):
        R = z["ps_r"][len(z["ps_r"]) // 2:].ravel(); Pr = z["ps_pr"][len(z["ps_pr"]) // 2:].ravel()
        pick = rng.choice(len(R), min(len(R), 40000), replace=False)
        a_.scatter(R[pick], Pr[pick], s=0.6, alpha=0.25, color=C[m], rasterized=True)
        rr, VV, mu_ = z["Vgrid_r"], z["Vgrid_V"], float(z["mu"])
        for v, Ev in enumerate(lev):
            for Ec, ls in ((Ev, "-"), (Ev + delta, "--")):
                msk = VV <= Ec; p = np.sqrt(2 * mu_ * (Ec - VV[msk]))
                lbl = ("ZPE (E_0)" if ls == "-" else "E_0 + delta") if v == 0 else None
                a_.plot(rr[msk], p, color="k" if v == 0 else "#777777", ls=ls, lw=1.0, label=lbl)
                a_.plot(rr[msk], -p, color="k" if v == 0 else "#777777", ls=ls, lw=1.0)
        a_.set(xlim=(0.45, 1.25), xlabel="bond length r (A)", ylabel="p_r (amu A / 10.18 fs)",
               title=f"{LAB[m]}: phase space (second half)")
        a_.legend(fontsize=8, frameon=False, loc="upper right")
    fig.tight_layout(); fig.savefig(os.path.join(outdir, "phase_space.png"), dpi=150); plt.close(fig)

    # step 4: E_vib(t) of six individual molecules
    fig, ax = plt.subplots(1, len(data), figsize=(6.5 * len(data), 4), squeeze=False); ax = ax[0]
    for a_, (m, z) in zip(ax, data.items()):
        for q in range(min(6, z["Evib_mol"].shape[1])):
            a_.plot(z["t"], (z["Evib_mol"][:, q] - zpe) * 1e3, lw=0.6)
        a_.axhline(0, color="k", lw=0.8, ls=":")
        a_.set(xlabel="t (fs)", ylabel="E_vib - ZPE (meV), instantaneous", title=f"{LAB[m]}: six molecules")
    fig.tight_layout(); fig.savefig(os.path.join(outdir, "molecule_traces.png"), dpi=150); plt.close(fig)
    print(f"figures: {outdir}/overview.png, phase_space.png, molecule_traces.png")


# =============================================================================================
# INITIAL GEOMETRY FOR THE PIMD REFERENCE (i-PI xyz)
# =============================================================================================
def write_init_xyz(cfg, path):
    set_isotope(cfg["isotope"])
    if cfg["box"] <= 0:
        cfg["box"] = float((cfg["density_a3"] * cfg["nmol"]) ** (1 / 3))
    pes = MorsePES(); pes.periodic = True
    levels = quantum_levels(pes, cfg["nlev"])
    X, P, vq = initial_conditions(pes, levels, cfg, np.random.default_rng(cfg["seed"]))
    L = cfg["box"]
    with open(path, "w") as f:
        f.write(f"{len(X)}\n# CELL(abcABC): {L:.6f} {L:.6f} {L:.6f} 90.0 90.0 90.0 "
                f"positions{{angstrom}} cell{{angstrom}}\n")
        for x in X:
            f.write(f"H {x[0]:.8f} {x[1]:.8f} {x[2]:.8f}\n")
    print(f"wrote {path}: {len(X)} atoms, box {L:.4f} A")


# =============================================================================================
# COMMAND LINE
# =============================================================================================
def main():
    ap = argparse.ArgumentParser(description="MC-QBR ZPE method for H2 MD / AIMD")
    for k, v in DEFAULTS.items():                                  # every option above
        ap.add_argument(f"--{k}", type=type(v), default=v)
    ap.add_argument("--compare", action="store_true", help="run traditional MD and MC-QBR")
    ap.add_argument("--write_init_xyz", default="", help="write the seed's initial geometry and exit")
    ap.add_argument("--plot", default="", help="remake the figures of a finished run folder and exit")
    ap.add_argument("--show_acceptance", default="", help="print acceptance ratios of a finished run and exit")
    ap.add_argument("--show_master", default="", help="list the contents of a master data file and exit")
    a = vars(ap.parse_args())
    compare, wx, pl, sa = a.pop("compare"), a.pop("write_init_xyz"), a.pop("plot"), a.pop("show_acceptance")
    sm = a.pop("show_master")
    if sm:
        show_master(sm); return
    if pl:
        make_plots(pl); return
    if sa:
        show_acceptance(sa); return
    if a["backend"] == "qe" and a["nmol"] == DEFAULTS["nmol"]:     # 50 000 is far too many for QE
        a.update(nmol=8)
    if a["backend"] == "qe" and a["dt_fs"] == DEFAULTS["dt_fs"]:
        a.update(dt_fs=0.25, record_every=1)
    if a["nmol"] < 2:
        raise SystemExit("--nmol must be at least 2 (energy is exchanged between molecules)")
    if wx:
        write_init_xyz(a, wx); return
    methods = ["qct", "mcband"] if compare else [a["method"]]
    results = {}
    for m in methods:
        cfg = dict(a, method=m); results[m] = run(cfg)
    save(results, dict(a))


if __name__ == "__main__":
    main()
