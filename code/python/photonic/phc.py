"""
phc.py  -  a small, self-contained finite-difference Maxwell solver for 2D photonic
crystals with gyrotropic (non-reciprocal) materials.

Everything in this folder is built on this one file, so the bulk bands, the Chern
numbers, the ribbon (edge) spectra, the driven fields and the ring-cavity modes all
use the SAME discretisation of the SAME equations.

Equations solved (units: lattice constant a = 1, c = 1, time dependence exp(-i w t)):

  TM polarisation (field Ez on the grid, H in-plane), gyroMAGNETIC material
      curl( mu^-1 curl Ez ) = w^2 eps Ez,   mu = [[mu, i k],[-i k, mu]] in-plane
  TE polarisation (field Hz on the grid, E in-plane), gyroELECTRIC material
      curl( eps^-1 curl Hz ) = w^2 mu Hz,   eps = [[e, i g],[-i g, e]] in-plane
  These two are exactly dual, so one operator does both:
      A f = w^2 W f,  A = C^dagger N C,   W = diag(scalar weight)
  with  C f = [d_y f, -d_x f]  (forward differences on a Yee grid)
        N   = inverse of the in-plane 2x2 tensor, sampled on the staggered sites,
              off-diagonal parts coupled by a Hermitian 4-point interpolation.
  A is Hermitian for real k and lossless materials; W > 0. So the eigenvectors are
  W-orthonormal and Berry phases / Chern numbers are well defined.

Frequencies are reported as  f = w a / (2 pi c).

Sub-pixel smoothing: each grid site gets the area average (S x S sub-samples) of W
and of the 2x2 tensor N. Crude but adequate; convergence in resolution is checked
in 01_benchmark_wang.py.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import scipy.linalg as sla

TWO_PI = 2 * np.pi


# ----------------------------------------------------------------------------------
# materials
# ----------------------------------------------------------------------------------
class Material:
    """w   : scalar that multiplies w^2 (eps for TM, mu for TE)
       t   : in-plane diagonal of the gyrotropic tensor (mu for TM, eps for TE)
       g   : in-plane off-diagonal (kappa for TM, g for TE): tensor [[t, i g],[-i g, t]]
    """
    def __init__(self, w, t=1.0, g=0.0, name=""):
        self.w, self.t, self.g, self.name = float(w), float(t), float(g), name

    def nu(self):
        """inverse of [[t, i g], [-i g, t]] -> (nu_xx, nu_xy, nu_yy)"""
        d = self.t ** 2 - self.g ** 2
        return self.t / d, -1j * self.g / d, self.t / d


AIR = Material(1.0, 1.0, 0.0, "air")


# ----------------------------------------------------------------------------------
# grid
# ----------------------------------------------------------------------------------
class Grid:
    def __init__(self, Nx, Ny, h, x0=0.0, y0=0.0):
        self.Nx, self.Ny, self.h, self.x0, self.y0 = Nx, Ny, h, x0, y0
        self.N = Nx * Ny
        self.x = x0 + h * np.arange(Nx)
        self.y = y0 + h * np.arange(Ny)
        self.X, self.Y = np.meshgrid(self.x, self.y, indexing="ij")

    @property
    def Lx(self):
        return self.Nx * self.h

    @property
    def Ly(self):
        return self.Ny * self.h


def sample_materials(grid, geom, mats, S=6):
    """geom(X, Y) -> integer array of material indices into `mats`.
    Returns dict with node weight w (Nx,Ny) and nu tensors on Hx and Hy sites."""
    h = grid.h
    off = (np.arange(S) + 0.5) / S - 0.5
    ox, oy = np.meshgrid(off * h, off * h, indexing="ij")
    ox, oy = ox.ravel(), oy.ravel()
    wv = np.array([m.w for m in mats])
    nus = np.array([m.nu() for m in mats])  # (nm, 3) complex

    def avg_at(X0, Y0, what):
        out = None
        # loop over sub-samples (S^2 small) to keep memory modest
        for dx, dy in zip(ox, oy):
            idx = geom(X0 + dx, Y0 + dy)
            val = wv[idx] if what == "w" else nus[idx]  # (...,) or (...,3)
            out = val if out is None else out + val
        return out / len(ox)

    X, Y = grid.X, grid.Y
    w = avg_at(X, Y, "w")
    nuHx = avg_at(X, Y + h / 2, "nu")
    nuHy = avg_at(X + h / 2, Y, "nu")
    return dict(w=w, nuHx=nuHx, nuHy=nuHy)


# ----------------------------------------------------------------------------------
# operators
# ----------------------------------------------------------------------------------
def _shift1d(n, step, phase, h=None):
    """(S f)_i = f_{i+step}; wrap-around entries get `phase` (0 -> hard wall)."""
    rows = np.arange(n)
    cols = rows + step
    vals = np.ones(n, dtype=complex)
    wrap = (cols >= n) | (cols < 0)
    cols = cols % n
    vals[wrap] = phase if step > 0 else (np.conj(phase) if abs(phase) > 0 else 0.0)
    if step < 0 and abs(phase) > 0:
        vals[wrap] = 1.0 / phase
    return sp.csr_matrix((vals, (rows, cols)), shape=(n, n))


def build_operator(grid, mat, kx=0.0, ky=0.0, bc=("bloch", "bloch"), pml=None, omega_pml=None):
    """Return (A, W) sparse with A f = w^2 W f.
    bc[i] = 'bloch' (phase exp(i k L) at the wrap) or 'wall' (f=0 outside = PEC for TM)
    pml = dict(nx=cells_in_x_each_side, ny=..., sigma=strength) -> stretched coordinates,
    then A is no longer Hermitian (use for driven / leaky problems)."""
    Nx, Ny, h = grid.Nx, grid.Ny, grid.h
    px = np.exp(1j * kx * grid.Lx) if bc[0] == "bloch" else 0.0
    py = np.exp(1j * ky * grid.Ly) if bc[1] == "bloch" else 0.0
    Ix, Iy = sp.identity(Nx, format="csr"), sp.identity(Ny, format="csr")
    sxp = _shift1d(Nx, +1, px)
    syp = _shift1d(Ny, +1, py)
    sxm = _shift1d(Nx, -1, px)
    dx1 = (sxp - Ix) / h
    dy1 = (syp - Iy) / h
    Dx = sp.kron(dx1, Iy, format="csr")
    Dy = sp.kron(Ix, dy1, format="csr")
    # Hy-grid -> Hx-grid 4-point average: Hx(i, j+1/2) <- Hy(i-1/2, j), Hy(i+1/2, j), Hy(i-1/2, j+1), Hy(i+1/2, j+1)
    P = 0.25 * sp.kron(Ix + sxm, Iy + syp, format="csr")

    if pml is not None:
        sx_n, sx_h = _pml_profile(Nx, h, pml.get("nx", 0), pml["sigma"], omega_pml)
        sy_n, sy_h = _pml_profile(Ny, h, pml.get("ny", 0), pml["sigma"], omega_pml)
        Sx_n = sp.diags(np.kron(1 / sx_n, np.ones(Ny)))
        Sx_h = sp.diags(np.kron(1 / sx_h, np.ones(Ny)))
        Sy_n = sp.diags(np.kron(np.ones(Nx), 1 / sy_n))
        Sy_h = sp.diags(np.kron(np.ones(Nx), 1 / sy_h))
        C = sp.vstack([Sy_h @ Dy, -(Sx_h @ Dx)], format="csr")
        Ct = sp.hstack([Sy_n @ Dy.conj().T, -(Sx_n @ Dx.conj().T)], format="csr")
    else:
        C = sp.vstack([Dy, -Dx], format="csr")
        Ct = C.conj().T

    nuHx, nuHy = mat["nuHx"].reshape(-1, 3), mat["nuHy"].reshape(-1, 3)
    Nxx = sp.diags(nuHx[:, 0])
    Nyy = sp.diags(nuHy[:, 2])
    Nxy = 0.5 * (sp.diags(nuHx[:, 1]) @ P + P @ sp.diags(nuHy[:, 1]))
    Nyx = Nxy.conj().T  # nu_yx = conj(nu_xy) for a Hermitian (lossless) tensor
    Nmat = sp.bmat([[Nxx, Nxy], [Nyx, Nyy]], format="csr")
    A = (Ct @ Nmat @ C).tocsc()
    W = sp.diags(mat["w"].ravel().astype(complex)).tocsc()
    return A, W, dict(C=C, N=Nmat, Dx=Dx, Dy=Dy)


def _pml_profile(n, h, npml, sigma, omega):
    """stretch factors s = 1 + i sigma(d)/omega at nodes and at half-nodes"""
    pos_n = np.arange(n) * 1.0
    pos_h = pos_n + 0.5
    def s(pos):
        d = np.zeros_like(pos)
        if npml > 0:
            left = npml - pos
            right = pos - (n - 1 - npml)
            d = np.maximum(np.maximum(left, right), 0) / npml
        return 1 + 1j * sigma * d ** 3 / omega
    return s(pos_n), s(pos_h)


# ----------------------------------------------------------------------------------
# eigen-solvers
# ----------------------------------------------------------------------------------
def dense_bands(A, W, nb, vecs=False):
    Ad, Wd = A.toarray(), W.toarray()
    Ad = 0.5 * (Ad + Ad.conj().T)
    if vecs:
        ev, U = sla.eigh(Ad, Wd, subset_by_index=[0, nb - 1])
        return np.sqrt(np.abs(ev)) / TWO_PI, U
    ev = sla.eigh(Ad, Wd, eigvals_only=True, subset_by_index=[0, nb - 1])
    return np.sqrt(np.abs(ev)) / TWO_PI


def sparse_near(A, W, f0, k=20, vecs=True):
    """eigenpairs of the Hermitian pencil A f = w^2 W f closest to frequency f0.
    W is diagonal > 0, so we solve the equivalent standard Hermitian problem
    W^-1/2 A W^-1/2 g = w^2 g by shift-invert (SuperLU with MMD ordering).
    Returned eigenvectors f = W^-1/2 g are W-orthonormal."""
    sig = (TWO_PI * f0) ** 2
    d = 1.0 / np.sqrt(W.diagonal().real)
    D = sp.diags(d)
    B = (D @ A @ D).tocsc()
    n = B.shape[0]
    lu = spla.splu((B - sig * sp.identity(n, format="csc")).tocsc(), permc_spec="MMD_AT_PLUS_A")
    OP = spla.LinearOperator((n, n), matvec=lu.solve, dtype=complex)
    ev, Ug = spla.eigsh(B, k=k, sigma=sig, which="LM", OPinv=OP, tol=1e-10)
    order = np.argsort(ev.real)
    ev, Ug = ev[order], Ug[:, order]
    U = d[:, None] * Ug
    f = np.sign(ev.real) * np.sqrt(np.abs(ev.real)) / TWO_PI
    return (f, U) if vecs else f


def sparse_near_nonherm(A, W, f0, k=20):
    sig = (TWO_PI * f0) ** 2
    ev, U = spla.eigs(A, k=k, M=W, sigma=sig, which="LM")
    f = np.sqrt(ev.astype(complex)) / TWO_PI
    f = np.where(f.real < 0, -f, f)
    order = np.argsort(np.abs(f - f0))
    return f[order], U[:, order]


# ----------------------------------------------------------------------------------
# Chern number (Fukui-Hatsugai-Suzuki) with the W-weighted inner product
# ----------------------------------------------------------------------------------
def chern_numbers(grid, mat, nbands, Nk=12, b1=None, b2=None, band_sets=None, return_bands=False):
    """Bloch-periodic cell (grid covers exactly one primitive cell spanned by
    grid.Lx * x_hat and grid.Ly * y_hat).  Computes, on an Nk x Nk k-mesh, the lowest
    `nbands` bands with eigenvectors and returns the Chern number of each set in
    band_sets (list of lists of band indices, 0-based).  Default: each single band
    and every cumulative set {0..n}.
    Returns dict: C_single, C_cum, gaps (min over mesh of f_{n+1} - max f_n), fmesh."""
    Lx, Ly = grid.Lx, grid.Ly
    Nkx, Nky = (Nk, Nk) if np.isscalar(Nk) else Nk
    ks_x = TWO_PI / Lx * np.arange(Nkx + 1) / Nkx
    ks_y = TWO_PI / Ly * np.arange(Nky + 1) / Nky
    X, Y = grid.X.ravel(), grid.Y.ravel()
    w = mat["w"].ravel()
    U = {}
    fm = np.zeros((Nkx, Nky, nbands))
    for i in range(Nkx):
        for j in range(Nky):
            A, W, _ = build_operator(grid, mat, ks_x[i], ks_y[j])
            f, V = dense_bands(A, W, nbands, vecs=True)
            fm[i, j] = f
            U[i, j] = V
    ucache = {}
    def u(i, j):
        if (i, j) not in ucache:
            V = U[i % Nkx, j % Nky]
            ph = np.exp(-1j * (ks_x[i] * X + ks_y[j] * Y))
            ucache[i, j] = V * ph[:, None]
        return ucache[i, j]
    if band_sets is None:
        band_sets = [[n] for n in range(nbands)] + [list(range(n + 1)) for n in range(nbands)]
    Cs = []
    for bs in band_sets:
        F = 0.0
        for i in range(Nkx):
            for j in range(Nky):
                u00, u10, u11, u01 = [u(a, b)[:, bs] for a, b in ((i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1))]
                def link(p, q):
                    return np.linalg.det(p.conj().T @ (w[:, None] * q))
                F += np.angle(link(u00, u10) * link(u10, u11) * link(u11, u01) * link(u01, u00))
        Cs.append(F / TWO_PI)
    gaps = [fm[:, :, n + 1].min() - fm[:, :, n].max() for n in range(nbands - 1)]
    out = dict(sets=band_sets, C=np.array(Cs), gaps=np.array(gaps), fmesh=fm,
               fmin=fm.min(axis=(0, 1)), fmax=fm.max(axis=(0, 1)))
    return out


# ----------------------------------------------------------------------------------
# helpers
# ----------------------------------------------------------------------------------
def poynting_x(grid, fvec, aux, omega, ix):
    """time-averaged power flowing in +x through the column ix (TM: S_x = -1/2 Re Ez Hy*;
    for TE the same expression gives the dual quantity, sign identical)."""
    C, Nm = aux["C"], aux["N"]
    Hs = (Nm @ (C @ fvec)) / (1j * omega)
    N = grid.N
    Hy = Hs[N:].reshape(grid.Nx, grid.Ny)
    E = fvec.reshape(grid.Nx, grid.Ny)
    Em = 0.5 * (E[ix] + E[ix + 1])
    return -0.5 * np.real(np.sum(Em * np.conj(Hy[ix]))) * grid.h


def inplane_H(grid, fvec, aux, omega):
    """in-plane (secondary) field components interpolated to the nodes"""
    C, Nm = aux["C"], aux["N"]
    Hs = (Nm @ (C @ fvec)) / (1j * omega)
    N = grid.N
    Hx = Hs[:N].reshape(grid.Nx, grid.Ny)
    Hy = Hs[N:].reshape(grid.Nx, grid.Ny)
    Hxn = 0.5 * (Hx + np.roll(Hx, 1, axis=1))
    Hyn = 0.5 * (Hy + np.roll(Hy, 1, axis=0))
    return Hxn, Hyn


# ----------------------------------------------------------------------------------
# driven (FDFD) solve
# ----------------------------------------------------------------------------------
def solve_driven(grid, mat, f, src, pml, bc=("wall", "wall"), kx=0.0, ky=0.0):
    """Solve (A - w^2 W) field = src  with stretched-coordinate PML.  `src` is a
    current-like source vector on the nodes.  Returns field (N,), aux (C, N, ...)."""
    w = TWO_PI * f
    A, W, aux = build_operator(grid, mat, kx, ky, bc=bc, pml=pml, omega_pml=w)
    M = (A - w ** 2 * W).tocsc()
    lu = spla.splu(M, permc_spec="MMD_AT_PLUS_A")
    return lu.solve(src.astype(complex)), aux
