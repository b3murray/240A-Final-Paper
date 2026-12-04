"""r01b  Ring across the acoustic (acL_q2) phonon transition where the bulk Chern number of the
distorted Wang crystal goes 1 -> 2 (03_phonons_bulk.py: between A = 0.22 and 0.24 at 24 px/a; r00c at
16 px/a: between 0.22 and 0.26).  Each run is centred on THAT distorted crystal's own bulk gap
at 16 px/a (r00c); the trivial outside crystal's gap (0.5137-0.5932) contains all of them.
Extra amplitudes at R = 6a, and R = 9a (box 26a) for A = 0, 0.18 (C = 1) and 0.30, 0.36 (C = 2):
with Chern jump 2 the ring should carry two co-circulating channels, i.e. two interleaved
ladders, so each azimuthal order appears twice in the gap."""
import json, os
from multiprocessing import Pool
from ringjob import *
B = {(r["name"], round(r["A"], 2)): r for r in json.load(open(f"{OUT}/data/r00c_phonon_bulk16.json"))}
TRI = (diel(TRIV["eps"]), TRIV["r"])
u = lambda n, m, A: (A * np.cos(np.pi * n), 0 * n)
def win(A):
    if A == 0: return (0.5193, 0.5606)
    r = B[("acL_q2", A)]; lo, hi = r["gap_lo"], r["gap_hi"]
    return (lo, hi) if hi > lo else (min(lo, hi) - 0.003, max(lo, hi) + 0.003)
JOBS = [(6, A) for A in (0.20, 0.22, 0.24, 0.30)] + [(9, A) for A in (0.0, 0.18, 0.30, 0.36)]
def work(j):
    R, A = j; w = win(A); tag = f"acL_q2_R{R}_A{A:.2f}"
    disp = (lambda n, m: u(n, m, A)) if A > 0 else None
    out, fields = run_case(tag, (yig(+YIG_KAPPA), YIG_R), TRI, R, 2 * R + 8, 0.5 * (w[0] + w[1]), k=40 if R == 6 else 60, disp_in=disp, keep_field=w, keep_all=True)
    out.update(group="phonon_transition", window=w, phonon=("acL_q2", A),
               C_bulk=None if A == 0 else B[("acL_q2", A)]["C"])
    if fields is not None: np.savez_compressed(f"{OUT}/fields_{tag}.npz", **fields)
    json.dump(out, open(f"{OUT}/data/r01b_{tag}.json", "w"))
    return tag, out["secs"]
if __name__ == "__main__":
    JOBS.sort(key=lambda j: -j[0])
    with Pool(4) as p:
        for t, s in p.imap_unordered(work, JOBS): print(t, int(s), flush=True)
