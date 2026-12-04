"""Fixed crystal definitions used everywhere. Chosen BEFORE any edge calculation.

Topological crystal (Wang, Chong, Joannopoulos & Soljacic, PRL 100, 013905 (2008) and
Nature 461, 772 (2009)): square lattice, period a, ferrite (YIG) rods r = 0.11a,
eps = 15, mu tensor [[14, 12.4i],[-12.4i, 14]] (their values at 1600 G, 4.28 GHz), TM.

Trivial crystal: non-magnetic dielectric rods, eps = 7, r = 0.31a, same lattice and
period.  The ONLY selection criterion was that its bulk gap (bands 3-4) contains the
whole bands-2-3 gap of the Wang crystal at the working resolution (scan in
01_benchmark_wang.py log).  Second trivial crystal for the trivial|trivial control:
eps = 7.5, r = 0.29a (same scan).
"""
import numpy as np
from phc import Material, AIR

YIG_MU, YIG_KAPPA, YIG_EPS, YIG_R = 14.0, 12.4, 15.0, 0.11
TRIV = dict(eps=7.0, r=0.31)
TRIV2 = dict(eps=7.5, r=0.29)

def yig(kappa=YIG_KAPPA, mu=YIG_MU):
    return Material(YIG_EPS, mu, kappa, "YIG")

def diel(eps):
    return Material(eps, 1.0, 0.0, "diel")

def rod_lattice_index(X, Y, r, cx=0.5, cy=0.5, disp=None, keep=None):
    """True where (X,Y) is inside a rod of the square lattice (period 1) whose rod
    centres are at (n+cx, m+cy) + disp(n, m).  disp(nx, ny) -> (ux, uy) arrays.
    Checks the 3x3 neighbouring lattice sites so large displacements are handled."""
    inside = np.zeros(X.shape, bool)
    n0 = np.floor(X - cx + 0.5); m0 = np.floor(Y - cy + 0.5)
    for dn in (-1, 0, 1):
        for dm in (-1, 0, 1):
            n = n0 + dn; m = m0 + dm
            ux, uy = (0.0, 0.0) if disp is None else disp(n, m)
            dx = X - (n + cx + ux); dy = Y - (m + cy + uy)
            hit = dx * dx + dy * dy < r * r
            if keep is not None:   # keep(xc, yc): only rods whose (undisplaced) centre passes
                hit &= keep(n + cx, m + cy)
            inside |= hit
    return inside
