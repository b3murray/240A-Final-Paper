"""r00  Bulk check at the ring resolution (16 px/a): Chern numbers (Fukui, 12x12 mesh)
and gaps of the Wang crystal at +kappa, -kappa, and the trivial crystal; then the
Wang gap 2-3 and C(bands 1-2) versus kappa (magnet sweep) for the phase-change runs.
Nothing is assumed: the trivial crystal's Chern number is computed here."""
import json, time
from multiprocessing import Pool
from common import *

def cell(mat, r):
    G = Grid(RES, RES, 1 / RES)
    m = sample_materials(G, lambda X, Y: rod_lattice_index(X, Y, r).astype(int), [AIR, mat])
    return G, m

def job(a):
    name, mat, r, nb, nk = a
    G, m = cell(mat, r)
    o = chern_numbers(G, m, nb, Nk=nk)
    return dict(name=name, kappa=mat.g, C_single=o["C"][:nb].round(3).tolist(),
                C_cum=o["C"][nb:].round(3).tolist(), fmin=o["fmin"].tolist(), fmax=o["fmax"].tolist())

if __name__ == "__main__":
    jobs = [("wang+", yig(+YIG_KAPPA), YIG_R, 4, 12), ("wang-", yig(-YIG_KAPPA), YIG_R, 4, 12),
            ("trivial", diel(TRIV["eps"]), TRIV["r"], 5, 12)]
    for k in [10, 8, 6, 4, 3, 2, 1, 0.5, 0, -0.5, -1, -2, -4, -8]:
        jobs.append((f"wang k={k}", yig(k), YIG_R, 4, 12))
    t = time.time()
    with Pool(4) as p:
        res = p.map(job, jobs)
    for r in res:
        print(r["name"], "Csingle", r["C_single"], "Ccum", r["C_cum"],
              "gap2-3 [%.4f, %.4f]" % (r["fmax"][1], r["fmin"][2]) if r["name"] != "trivial" else "gap3-4 [%.4f, %.4f]" % (r["fmax"][2], r["fmin"][3]))
    json.dump(res, open(f"{OUT}/data/r00_bulk.json", "w"), indent=1)
    print("secs", time.time() - t)
