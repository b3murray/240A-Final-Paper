"""r02  Patterned interface through the middle of the lattice, driven at one frequency.
Box 30a x 20a, PML 2a on all sides (stretched coordinates, sigma = 20), 16 px/a.
Rods whose centre lies below the path y_b(x) are Wang crystal, rods above are trivial.
Path: flat at y = 8a with a rectangular bump (x = 11..19, up to y = 14), i.e. two convex
and two concave 90-degree corners.  Point source (unit current on one Ez node) on the flat
part at (22a, 8a), frequency f = 0.540 (inside the common gap 0.5193-0.5606 at 16 px/a).
Cases (nothing else changes):
  A  Wang(+k) below / trivial above           Chern jump C_below - C_above = +1 - 0
  B  Wang(-k) below / trivial above           (magnet reversed)            -1 - 0
  C  A with 3 rods removed from the top of the bump (defect on the path)
  D  control: trivial' (eps 7.5, r .29) below / trivial above, both C = 0
Measured: power through the full-height columns x = 4a (left) and x = 26a (right).
Outputs: figs/r02_interface.png, data/r02_interface.json"""
import json, time
from multiprocessing import Pool
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from common import *
LX, LY, NP, F = 30, 20, 2, 0.540
def yb(x): return np.where((x > 11) & (x < 19), 14.0, 8.0)
def geom_fn(below, above, defect):
    def keep_b(xc, yc):
        k = yc < yb(xc)
        if defect: k &= ~((np.abs(yc - 13.5) < 0.1) & (np.abs(xc - 15.0) < 1.6))
        return k
    def keep_a(xc, yc): return yc >= yb(xc)
    def geom(X, Y):
        idx = np.zeros(X.shape, int)
        idx[rod_lattice_index(X, Y, above[1], keep=keep_a)] = 2
        idx[rod_lattice_index(X, Y, below[1], keep=keep_b)] = 1
        return idx
    return geom
CASES = {
    "A": ((yig(+YIG_KAPPA), YIG_R), (diel(TRIV["eps"]), TRIV["r"]), False),
    "B": ((yig(-YIG_KAPPA), YIG_R), (diel(TRIV["eps"]), TRIV["r"]), False),
    "C": ((yig(+YIG_KAPPA), YIG_R), (diel(TRIV["eps"]), TRIV["r"]), True),
    "D": ((diel(TRIV2["eps"]), TRIV2["r"]), (diel(TRIV["eps"]), TRIV["r"]), False),
}
def run(name):
    below, above, defect = CASES[name]
    G = Grid(RES * LX, RES * LY, 1 / RES)
    m = sample_materials(G, geom_fn(below, above, defect), [AIR, below[0], above[0]])
    src = np.zeros((G.Nx, G.Ny), complex); src[int(22 * RES), int(8 * RES)] = 1.0
    t = time.time()
    e, aux = solve_driven(G, m, F, src.ravel(), dict(nx=NP * RES, ny=NP * RES, sigma=20.0))
    w = TWO_PI * F
    Pl = poynting_x(G, e, aux, w, int(4 * RES)); Pr = poynting_x(G, e, aux, w, int(26 * RES))
    return name, dict(P_left=float(Pl), P_right=float(Pr), secs=time.time() - t), e.reshape(G.Nx, G.Ny), m["w"]
if __name__ == "__main__":
    with Pool(4) as p: res = p.map(run, list(CASES))
    out = {}
    titles = {"A": "A  Wang(+κ) below | trivial above  (ΔC = +1)", "B": "B  Wang(−κ) below | trivial above  (ΔC = −1)",
              "C": "C  as A, 3 rods removed on top of the bump", "D": "D  control: trivial′ | trivial  (ΔC = 0)"}
    fig, axs = plt.subplots(2, 2, figsize=(15, 10.5))
    xs = np.linspace(0, LX, 600)
    PA = abs(res[0][1]["P_left"]) + abs(res[0][1]["P_right"])
    for (name, d, E, wmap), ax in zip(res, axs.flat):
        out[name] = d
        I = np.abs(E) ** 2; I /= I[NP * RES:-NP * RES, NP * RES:-NP * RES].max()
        ax.imshow(np.log10(I.T + 1e-6), origin="lower", extent=[0, LX, 0, LY], cmap="magma", vmin=-5, vmax=0)
        ax.contour(np.linspace(0, LX, wmap.shape[0]), np.linspace(0, LY, wmap.shape[1]), wmap.T, levels=[2.0], colors="w", linewidths=0.3)
        ax.plot(xs, yb(xs), "c--", lw=0.8); ax.plot(22, 8, "g*", ms=12)
        for x0 in (4, 26): ax.axvline(x0, color="w", ls=":", lw=0.8)
        tot = abs(d["P_left"]) + abs(d["P_right"])
        ax.set_title(f"{titles[name]}\npower out left {abs(d['P_left'])/PA:.2e}, out right {abs(d['P_right'])/PA:.2e}  (units: total power of case A)", fontsize=9)
        ax.add_patch(plt.Rectangle((0, 0), LX, LY, fill=False, ec="0.5", lw=NP * 6, alpha=0.3))
    fig.suptitle(f"Driven field log10|Ez|² at f = {F} (in common gap), point source = green star, cyan = interface path, grey border = PML. Power measured through dotted columns.", fontsize=10)
    fig.tight_layout(); fig.savefig(f"{OUT}/figs/r02_interface.png", dpi=130)
    json.dump(out, open(f"{OUT}/data/r02_interface.json", "w"), indent=1)
    for k, v in out.items(): print(k, v)
