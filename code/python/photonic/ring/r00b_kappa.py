"""r00b  Magnet sweep for the ring's phase-change study, at fixed effective permeability.
Lowering kappa at fixed mu=14 moves the whole band structure (mu_eff = (mu^2-kappa^2)/mu
changes from 3.0 to 14) so the Wang gap leaves the trivial crystal's gap and there is no
ring left to study.  Fixed choice made BEFORE any ring run: hold mu_eff = 3.017 (its value at
mu=14, kappa=12.4) and set mu(kappa) = (mu_eff + sqrt(mu_eff^2 + 4 kappa^2))/2, so kappa
(the time-reversal-breaking part) is the only thing that changes.  Computes gap 2-3 and
C(bands 1-2) on a 12x12 mesh, and a 16x16 mesh near kappa = 0 as a check."""
import json
from multiprocessing import Pool
from common import *
MU_EFF = (YIG_MU ** 2 - YIG_KAPPA ** 2) / YIG_MU
def mu_of(k): return 0.5 * (MU_EFF + np.sqrt(MU_EFF ** 2 + 4 * k * k))
KAPPAS = [12.4, 10, 8, 6, 4, 3, 2, 1.5, 1, 0.5, 0.25, 0, -0.25, -0.5, -1, -2, -4, -8, -12.4]
def job(k):
    G = Grid(RES, RES, 1 / RES)
    m = sample_materials(G, lambda X, Y: rod_lattice_index(X, Y, YIG_R).astype(int), [AIR, yig(k, mu_of(k))])
    nk = 16 if abs(k) <= 1 else 12
    o = chern_numbers(G, m, 3, Nk=nk, band_sets=[[0, 1]])
    return dict(kappa=k, mu=mu_of(k), lo=float(o["fmax"][1]), hi=float(o["fmin"][2]),
                C12=float(o["C"][0]), direct_gap=float(o["gaps"][1]) if False else float((o["fmesh"][:, :, 2] - o["fmesh"][:, :, 1]).min()))
if __name__ == "__main__":
    with Pool(4) as p: res = p.map(job, KAPPAS)
    for r in res: print("kappa %+6.2f mu %6.3f  gap [%.4f, %.4f] width %+.4f  min direct %.4f  C12 %+.3f" % (r["kappa"], r["mu"], r["lo"], r["hi"], r["hi"] - r["lo"], r["direct_gap"], r["C12"]))
    json.dump(dict(mu_eff=MU_EFF, rows=res), open(f"{OUT}/data/r00b_kappa.json", "w"), indent=1)
