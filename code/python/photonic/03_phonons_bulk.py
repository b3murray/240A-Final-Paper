"""03  Frozen phonons in the Wang crystal: bulk gap and Chern number vs amplitude.
A 'frozen phonon' = a static, periodic displacement of the rods with a phonon pattern
(adiabatic limit: photon period << phonon period).  The distorted crystal is periodic
on a supercell, so its bands and Chern number are computed exactly as for the
undistorted crystal (Fukui, eps-weighted), with 2 x (cells in supercell) bands below
the gap that descends from the original bands-2-3 gap.

Patterns (q along x unless stated; A = displacement amplitude in units of a):
  acL_q2  acoustic longitudinal, q = pi/a       (zone boundary)   u = A cos(q x_n) x
  acL_q4  acoustic longitudinal, q = pi/2a                         u = A cos(q x_n) x
  acT_q4  acoustic transverse,   q = pi/2a                         u = A cos(q x_n) y
  opt_q0  optical: the crystal viewed as a 2-rod (checkerboard) basis; the two
          sub-lattices move in antiphase, u = A (-1)^(n+m) x   (q = 0 of that basis)
  opt_qX  optical in the 2-rod basis with the antiphase pattern modulated at q = pi/2a
          along x: u = A (-1)^(n+m) cos(q x_n) x   -> 4x2 supercell
A one-rod-per-cell crystal has, strictly, only acoustic branches; the optical ones
exist once the cell is doubled (checkerboard basis), which is how they are defined here.
Rods (r = 0.11a) would touch at A ~ 0.39 (antiphase neighbours), so A runs to 0.36.
Outputs: data/03_phonons_bulk.json, figs/03_phonon_gap_chern.png (made by 03b_plot)"""
import json, sys, time, os
import numpy as np
from multiprocessing import Pool
from phc import *
from crystals import *

RES = 24
AMPS = [0.0, 0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.15, 0.18, 0.22, 0.26, 0.30, 0.36]
CFG = {
    "acL_q2": dict(ns=(2, 1), nk=(6, 10), u=lambda n, m, A: (A * np.cos(np.pi * n), 0 * n)),
    "acL_q4": dict(ns=(4, 1), nk=(4, 10), u=lambda n, m, A: (A * np.cos(np.pi / 2 * n), 0 * n)),
    "acT_q4": dict(ns=(4, 1), nk=(4, 10), u=lambda n, m, A: (0 * n, A * np.cos(np.pi / 2 * n))),
    "opt_q0": dict(ns=(2, 2), nk=(6, 6), u=lambda n, m, A: (A * (-1.0) ** (n + m), 0 * n)),
    "opt_qX": dict(ns=(4, 2), nk=(4, 6), u=lambda n, m, A: (A * (-1.0) ** (n + m) * np.cos(np.pi / 2 * n), 0 * n)),
}

def run(args):
    name, A, kappa = args
    c = CFG[name]
    nsx, nsy = c["ns"]
    G = Grid(RES * nsx, RES * nsy, 1 / RES)
    disp = lambda n, m: c["u"](n, m, A)
    m = sample_materials(G, lambda X, Y: rod_lattice_index(X, Y, YIG_R, disp=disp).astype(int), [AIR, yig(kappa)])
    nbelow = 2 * nsx * nsy
    t = time.time()
    o = chern_numbers(G, m, nbelow + 1, Nk=c["nk"], band_sets=[list(range(nbelow))])
    lo, hi = o["fmax"][nbelow - 1], o["fmin"][nbelow]
    return dict(name=name, A=A, kappa=kappa, gap_lo=float(lo), gap_hi=float(hi), gap=float(hi - lo),
                C=float(o["C"][0]), secs=time.time() - t)

if __name__ == "__main__":
    which = sys.argv[1:] or list(CFG)
    AMPS_BIG = [0.0, 0.02, 0.06, 0.10, 0.15, 0.22, 0.30, 0.36]   # coarser list for the 8-cell supercell (cost)
    jobs = [(n, A, YIG_KAPPA) for n in which for A in (AMPS_BIG if n == "opt_qX" else AMPS)]
    fn = os.environ.get("OUT", "data/03_phonons_bulk.json")
    done = json.load(open(fn)) if os.path.exists(fn) else []
    have = {(d["name"], d["A"], d["kappa"]) for d in done}
    jobs = [j for j in jobs if j not in have]
    jobs.sort(key=lambda j: (np.prod(CFG[j[0]]["ns"]), j[1]))
    with Pool(int(os.environ.get("NPROC", 3))) as pool:
        for r in pool.imap_unordered(run, jobs):
            print(f"{r['name']:7s} A={r['A']:.2f}  gap [{r['gap_lo']:.4f},{r['gap_hi']:.4f}] width {r['gap']:+.4f}  C={r['C']:+.3f}  ({r['secs']:.0f}s)", flush=True)
            done.append(r)
            json.dump(done, open(fn, "w"), indent=0)
