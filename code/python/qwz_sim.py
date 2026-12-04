"""Qi-Wu-Zhang (QWZ) model simulations (Asboth et al. Ch. 6 conventions).

Bulk:  H(k) = d(k) . sigma,  d(k) = (sin kx, sin ky, u + cos kx + cos ky)
Real space (lattice constant 1, two orbitals per site):
   onsite  u*sz,
   hop x:  block H[(x,y),(x-1,y)] = (sz + i sx)/2   (+ h.c.)
   hop y:  block H[(x,y),(x,y-1)] = (sz + i sy)/2   (+ h.c.)
These Fourier transform back to d(k) above (checked numerically below).

Run:  python3 qwz_sim.py   -> qwz_chern.png, qwz_strip.png next to this file
"""
import os
import numpy as np
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
s0 = np.eye(2)
sx = np.array([[0, 1], [1, 0]], complex)
sy = np.array([[0, -1j], [1j, 0]])
sz = np.diag([1.0 + 0j, -1.0])
TX = (sz + 1j * sx) / 2
TY = (sz + 1j * sy) / 2


def Hk(kx, ky, u):
    return np.sin(kx) * sx + np.sin(ky) * sy + (u + np.cos(kx) + np.cos(ky)) * sz


def lower_band_states(u, N):
    """Lower-band eigenvectors on an N x N grid of the Brillouin zone."""
    ks = 2 * np.pi * np.arange(N) / N
    psi = np.zeros((N, N, 2), complex)
    for i, kx in enumerate(ks):
        for j, ky in enumerate(ks):
            _, V = np.linalg.eigh(Hk(kx, ky, u))
            psi[i, j] = V[:, 0]
    return psi


def chern_fhs(u, N=40):
    """Fukui-Hatsugai-Suzuki: sum of Berry-flux phases of every BZ plaquette / 2pi.
    Gauge-invariant, gives an exact integer for any N once the grid resolves the bands."""
    psi = lower_band_states(u, N)
    link = lambda a, b: np.einsum("ijk,ijk->ij", a.conj(), b)
    psi_x = np.roll(psi, -1, axis=0)
    psi_y = np.roll(psi, -1, axis=1)
    psi_xy = np.roll(psi_x, -1, axis=1)
    loop = link(psi, psi_x) * link(psi_x, psi_xy) * link(psi_xy, psi_y) * link(psi_y, psi)
    return np.angle(loop).sum() / (2 * np.pi)


def strip_H(kx, u, Ny):
    """Periodic in x (momentum kx), open in y with Ny sites."""
    H = np.zeros((2 * Ny, 2 * Ny), complex)
    onsite = np.sin(kx) * sx + (u + np.cos(kx)) * sz
    for n in range(Ny):
        H[2 * n:2 * n + 2, 2 * n:2 * n + 2] = onsite
        if n > 0:
            H[2 * n:2 * n + 2, 2 * n - 2:2 * n] = TY
            H[2 * n - 2:2 * n, 2 * n:2 * n + 2] = TY.conj().T
    return H


# sanity check: strip with periodic y-wrap reproduces the bulk bands
def _check():
    Ny, kx, u = 8, 0.7, 1.3
    H = strip_H(kx, u, Ny)
    H[0:2, 2 * Ny - 2:] = TY
    H[2 * Ny - 2:, 0:2] = TY.conj().T
    Es = np.sort(np.linalg.eigvalsh(H))
    ky = 2 * np.pi * np.arange(Ny) / Ny
    Eb = np.sort(np.concatenate([np.linalg.eigvalsh(Hk(kx, q, u)) for q in ky]))
    assert np.allclose(Es, Eb), "real-space hoppings do not match d(k)"


_check()

# ---------------- Figure 1: Chern number vs u ----------------
us = np.linspace(-3.5, 3.5, 141)
us = us[np.abs(np.abs(us) - 2) > 1e-9]   # skip exact gap-closing points u = -2, 0, 2
us = us[np.abs(us) > 1e-9]
C = np.array([chern_fhs(u) for u in us])
print("Chern samples:", {u: round(c, 6) for u, c in zip([-3, -1, 1, 3], [chern_fhs(x) for x in [-3, -1, 1, 3]])})

kk = np.linspace(-np.pi, np.pi, 121)
KX, KY = np.meshgrid(kk, kk)
gap = lambda u: (2 * np.sqrt(np.sin(KX) ** 2 + np.sin(KY) ** 2 + (u + np.cos(KX) + np.cos(KY)) ** 2)).min()
ug = np.linspace(-3.5, 3.5, 281)
G = np.array([gap(u) for u in ug])

fig, ax = plt.subplots(2, 1, figsize=(8, 7), sharex=True, gridspec_kw=dict(height_ratios=[2, 1]))
ax[0].plot(us, C, "o", ms=4, color="C0")
ax[0].set_ylabel("Chern number of lower band\n(FHS lattice method, 40x40 k-grid)")
ax[0].set_yticks([-1, 0, 1])
ax[0].set_ylim(-1.4, 1.4)
for x in (-2, 0, 2):
    for a in ax:
        a.axvline(x, color="gray", ls="--", lw=0.8)
ax[0].set_title("QWZ: the Chern number is an integer and only changes where the gap closes")
ax[1].plot(ug, G, color="C3")
ax[1].set_ylabel("bulk gap  min 2|d(k)|")
ax[1].set_xlabel("u  (staggered on-site term)")
fig.tight_layout()
fig.savefig(os.path.join(HERE, "qwz_chern.png"), dpi=160)

# ---------------- Figure 2: strip band structure ----------------
Ny = 30
kxs = np.linspace(-np.pi, np.pi, 301)
yfrac = np.repeat(np.arange(Ny), 2) / (Ny - 1)   # 0 bottom edge, 1 top edge
fig, ax = plt.subplots(1, 2, figsize=(12, 5.5), sharey=True)
for a, u in zip(ax, (1.0, 3.0)):
    Ks, Es, Ys = [], [], []
    for kx in kxs:
        E, V = np.linalg.eigh(strip_H(kx, u, Ny))
        Ks.append(np.full_like(E, kx)); Es.append(E)
        Ys.append((np.abs(V) ** 2 * yfrac[:, None]).sum(0))   # <y>/Ny of each eigenstate
    sc = a.scatter(np.concatenate(Ks), np.concatenate(Es), c=np.concatenate(Ys),
                   cmap="coolwarm", vmin=0, vmax=1, s=1.5)
    a.set_xlim(-np.pi, np.pi)
    a.set_xticks([-np.pi, -np.pi / 2, 0, np.pi / 2, np.pi])
    a.set_xticklabels([r"$-\pi$", r"$-\pi/2$", "0", r"$\pi/2$", r"$\pi$"])
    a.set_xlabel(r"$k_x$")
    Cu = round(chern_fhs(u))
    a.set_title(f"Strip, u={u:g}, {Ny} sites in y, Chern = {Cu}\n"
                + ("two edge bands cross the gap, one per edge, opposite slopes"
                   if Cu else "gap stays empty: no edge states"))
ax[0].set_ylabel("E")
cb = fig.colorbar(sc, ax=ax, fraction=0.03)
cb.set_label("<y> of eigenstate:  blue = bottom edge,  red = top edge,  grey = bulk")
fig.savefig(os.path.join(HERE, "qwz_strip.png"), dpi=160, bbox_inches="tight")
print("saved qwz_chern.png, qwz_strip.png")
