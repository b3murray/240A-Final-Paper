"""01  Benchmark: bulk bands + Chern numbers of the Wang et al. gyromagnetic crystal,
and of the two trivial (non-magnetic) crystals used as partners.
Outputs: figs/01_bulk_bands_chern.png, data/01_bulk.npz, data/01_log.txt"""
import sys, time, json
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from phc import *
from crystals import *

RES = 32
log = open("data/01_log.txt", "w")
def P(*a):
    s = " ".join(str(x) for x in a); print(s); log.write(s + "\n"); log.flush()

def cell(mat_rod, r):
    G = Grid(RES, RES, 1 / RES)
    m = sample_materials(G, lambda X, Y: rod_lattice_index(X, Y, r).astype(int), [AIR, mat_rod])
    return G, m

def kpath(n=24):
    pts = [(0, 0), (np.pi, 0), (np.pi, np.pi), (0, 0)]
    ks, xs, x = [], [], 0.0
    for a, b in zip(pts[:-1], pts[1:]):
        L = np.hypot(b[0] - a[0], b[1] - a[1])
        for t in np.linspace(0, 1, n, endpoint=False):
            ks.append((a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t)); xs.append(x + t * L)
        x += L
    ks.append(pts[-1]); xs.append(x)
    return ks, np.array(xs)

ks, xs = kpath()
crys = {
    "Wang +kappa (YIG r=0.11, k=+12.4)": (yig(+YIG_KAPPA), YIG_R, 2),
    "Wang -kappa (field reversed)": (yig(-YIG_KAPPA), YIG_R, 2),
    "Trivial (eps=7, r=0.31)": (diel(TRIV["eps"]), TRIV["r"], 3),
    "Trivial' (eps=7.5, r=0.29)": (diel(TRIV2["eps"]), TRIV2["r"], 3),
}
# --- convergence of the Wang gap with resolution
P("== Resolution convergence, Wang crystal, gap between bands 2 and 3 (path G-X-M-G) ==")
for res in [16, 24, 32, 48]:
    G = Grid(res, res, 1 / res)
    m = sample_materials(G, lambda X, Y: rod_lattice_index(X, Y, YIG_R).astype(int), [AIR, yig()])
    F = np.array([dense_bands(*build_operator(G, m, *k)[:2], 4) for k in ks[::2]])
    P(f"res {res:3d}: band2 max {F[:,1].max():.4f}  band3 min {F[:,2].min():.4f}  gap {F[:,2].min()-F[:,1].max():.4f}")

out = {}
for name, (mat, r, ngap) in crys.items():
    G, m = cell(mat, r)
    F = np.array([dense_bands(*build_operator(G, m, *k)[:2], 6) for k in ks])
    t = time.time()
    res_C = {}
    for Nk in (8, 12, 16):
        o = chern_numbers(G, m, 5, Nk=Nk)
        res_C[Nk] = o
        P(f"{name}: Nk={Nk}  single-band C = {np.round(o['C'][:5],3)}  cumulative C(<=n) = {np.round(o['C'][5:],3)}")
    o = res_C[16]
    lo, hi = o["fmax"][ngap - 1], o["fmin"][ngap]
    lo = max(lo, F[:, ngap - 1].max()); hi = min(hi, F[:, ngap].min())
    P(f"   gap above band {ngap}: [{lo:.4f}, {hi:.4f}]  width {hi-lo:.4f}  (mesh+path); C below it = {o['C'][5+ngap-1]:.3f}   ({time.time()-t:.0f}s)")
    out[name] = dict(F=F, C=o["C"], gap=(lo, hi), ngap=ngap)

np.savez("data/01_bulk.npz", xs=xs, **{k.split(" ")[0] + str(i): v["F"] for i, (k, v) in enumerate(out.items())})
json.dump({k: dict(gap=v["gap"], ngap=v["ngap"], C=[float(c) for c in v["C"]]) for k, v in out.items()},
          open("data/01_bulk.json", "w"), indent=1)

fig, axs = plt.subplots(1, 4, figsize=(16, 4.6), sharey=True)
ticks = [xs[0], xs[24], xs[48], xs[-1]]
for ax, (name, v) in zip(axs, out.items()):
    for n in range(6):
        ax.plot(xs, v["F"][:, n], "k-", lw=1.2)
    lo, hi = v["gap"]
    ax.axhspan(lo, hi, color="C1" if "Wang" in name else "C0", alpha=0.25)
    if "Wang" in name:   # Wang bands 1,2,3 are isolated from each other -> single-band C defined
        for n in range(3):
            ax.text(xs[-1] * 1.01, v["F"][-1, n], f"C={int(np.round(v['C'][n])):+d}", fontsize=7, va="center")
    ax.set_title(name + f"\nC(bands 1..{v['ngap']}) = {v['C'][5+v['ngap']-1]:+.2f}", fontsize=9)
    ax.set_xticks(ticks); ax.set_xticklabels(["Γ", "X", "M", "Γ"]); ax.set_xlim(xs[0], xs[-1] * 1.12)
axs[0].set_ylabel("frequency  ωa/2πc"); axs[0].set_ylim(0, 0.8)
fig.suptitle(f"Bulk TM bands (FD solver, {RES} px/a) and Fukui Chern numbers (16x16 k-mesh, ε-weighted). Shaded = complete bulk gap used later", fontsize=10)
fig.tight_layout(); fig.savefig("figs/01_bulk_bands_chern.png", dpi=140)
P("saved")
