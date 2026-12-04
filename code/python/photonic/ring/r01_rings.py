"""r01  All ring eigen-solves, run as independent jobs on 4 processes.
Groups (all at 16 px/a; window = common bulk gap of the two crystals at 16 px/a from r00):
  base   Wang(+k) disk R=6 in trivial (paper's QH ring 1), Wang(-k) disk (field reversed),
         trivial disk in Wang(+k) (paper's QH ring 2)
  Rscan  Wang(+k) disk in trivial, R = 3, 4, 5, 6, 7, 8 (box L = 2R + 8)
  kappa  Wang disk R=6 with kappa swept +12.4 -> 0 -> -12.4 at fixed mu_eff (r00b)
  phonon Wang disk R=6 with the frozen-phonon patterns (03_phonons_bulk.py CFG,
         copied verbatim) applied to the disk rods only, amplitudes 0 .. 0.36 a
Results: data/r01_<group>.json (+ fields_<tag>.npz in $RING_OUT for plotting)."""
import json, sys, os
from multiprocessing import Pool
from ringjob import *

GAP = (0.5193, 0.5606)            # common gap at 16 px/a (Wang gap inside trivial gap 0.5137-0.5932)
TRI = (diel(TRIV["eps"]), TRIV["r"])
MU_EFF = (YIG_MU ** 2 - YIG_KAPPA ** 2) / YIG_MU
mu_of = lambda k: 0.5 * (MU_EFF + np.sqrt(MU_EFF ** 2 + 4 * k * k))
KG = {r["kappa"]: (r["lo"], r["hi"]) for r in json.load(open(f"{OUT}/data/r00b_kappa.json"))["rows"]}
PH = {
    "acL_q2": lambda n, m, A: (A * np.cos(np.pi * n), 0 * n),
    "acL_q4": lambda n, m, A: (A * np.cos(np.pi / 2 * n), 0 * n),
    "acT_q4": lambda n, m, A: (0 * n, A * np.cos(np.pi / 2 * n)),
    "opt_q0": lambda n, m, A: (A * (-1.0) ** (n + m), 0 * n),
    "opt_qX": lambda n, m, A: (A * (-1.0) ** (n + m) * np.cos(np.pi / 2 * n), 0 * n),
}
AMPS = [0.04, 0.08, 0.12, 0.18, 0.26, 0.36]

def jobs():
    J = []
    J.append(("base", "ring1", (yig(+YIG_KAPPA), YIG_R), TRI, 6, 20, None, GAP))
    J.append(("base", "ring1r", (yig(-YIG_KAPPA), YIG_R), TRI, 6, 20, None, GAP))
    J.append(("base", "ring2", TRI, (yig(+YIG_KAPPA), YIG_R), 6, 20, None, GAP))
    for R in [3, 4, 5, 7, 8]:
        J.append(("Rscan", f"R{R}", (yig(+YIG_KAPPA), YIG_R), TRI, R, 2 * R + 8, None, GAP))
    for k in KG:
        if abs(k) == 12.4: continue
        lo, hi = KG[k]; win = (lo, hi) if hi > lo else (lo - 0.005, lo + 0.005)
        J.append(("kappa", f"k{k:+.2f}", (yig(k, mu_of(k)), YIG_R), TRI, 6, 20, None, win))
    for p in PH:
        for A in AMPS:
            J.append(("phonon", f"{p}_A{A:.2f}", (yig(+YIG_KAPPA), YIG_R), TRI, 6, 20, (p, A), GAP))
    return J

def work(j):
    grp, tag, ins, outs, R, L, ph, win = j
    disp = None
    if ph is not None:
        p, A = ph; disp = lambda n, m: PH[p](n, m, A)
    nk = int(40 * max(1, R / 6))
    out, fields = run_case(tag, ins, outs, R, L, 0.5 * (win[0] + win[1]), k=nk, disp_in=disp, keep_field=win, keep_all=(grp in ('base', 'Rscan')))
    out.update(group=grp, window=win, phonon=ph)
    if fields is not None:
        np.savez_compressed(f"{OUT}/fields_{tag}.npz", **fields)
    json.dump(out, open(f"{OUT}/data/r01_{tag}.json", "w"))
    return grp, tag, out["secs"]

if __name__ == "__main__":
    groups = sys.argv[1:]
    J = [j for j in jobs() if not groups or j[0] in groups]
    J = [j for j in J if not os.path.exists(f"{OUT}/data/r01_{j[1]}.json")]
    J.sort(key=lambda j: -j[4])
    print(len(J), "jobs", flush=True)
    with Pool(int(os.environ.get("NPROC", 4))) as p:
        for g, t, s in p.imap_unordered(work, J):
            print(g, t, f"{s:.0f}s", flush=True)
