"""Ring-cavity tools: a disk of one crystal embedded in another, inside a closed PEC box
(both bulk crystals are gapped at the working frequency, so the box walls are far from
the ring and only add their own wall modes, which are filtered out by localisation)."""
import numpy as np
from phc import *
from crystals import *

def ring_geometry(res, L, R, inside, outside, disp_in=None, disp_out=None):
    """inside/outside: (material, r). Rods whose (undisplaced) centre is within radius R
    of the box centre belong to `inside`."""
    G = Grid(res * L, res * L, 1 / res)
    c = L / 2
    (mi, ri), (mo, ro) = inside, outside
    def geom(X, Y):
        idx = np.zeros(X.shape, int)
        kin = lambda xc, yc: (xc - c) ** 2 + (yc - c) ** 2 < R * R
        kout = lambda xc, yc: (xc - c) ** 2 + (yc - c) ** 2 >= R * R
        idx[rod_lattice_index(X, Y, ro, disp=disp_out, keep=kout)] = 2
        idx[rod_lattice_index(X, Y, ri, disp=disp_in, keep=kin)] = 1
        return idx
    m = sample_materials(G, geom, [AIR, mi, mo])
    return G, m

def ring_modes(G, m, f0, R, k=40, half=2.0):
    A, W, aux = build_operator(G, m, bc=("wall", "wall"))
    f, U = sparse_near(A, W, f0, k=k)
    w = m["w"].ravel()
    c = G.Lx / 2
    rr = np.hypot(G.X - c, G.Y - c).ravel()
    p = np.abs(U) ** 2 * w[:, None]
    p /= p.sum(0, keepdims=True)
    loc = p[np.abs(rr - R) < half].sum(0)
    return f, U, loc, aux

def azimuthal_spectrum(G, e, R, nphi=720, mmax=80):
    """sample the field on the circle r=R (bilinear), return m values and |c_m|^2
    normalised, with c_m from  E(phi) = sum_m c_m exp(i m phi)."""
    c = G.Lx / 2
    phi = 2 * np.pi * np.arange(nphi) / nphi
    xs, ys = c + R * np.cos(phi), c + R * np.sin(phi)
    E = e.reshape(G.Nx, G.Ny)
    fx, fy = (xs - G.x0) / G.h, (ys - G.y0) / G.h
    i0, j0 = np.floor(fx).astype(int), np.floor(fy).astype(int)
    tx, ty = fx - i0, fy - j0
    v = (E[i0, j0] * (1 - tx) * (1 - ty) + E[i0 + 1, j0] * tx * (1 - ty)
         + E[i0, j0 + 1] * (1 - tx) * ty + E[i0 + 1, j0 + 1] * tx * ty)
    cm = np.fft.fft(v) / nphi
    ms = np.fft.fftfreq(nphi, 1 / nphi).astype(int)
    P = np.abs(cm) ** 2; P /= P.sum()
    sel = np.abs(ms) <= mmax
    return ms[sel], P[sel], v

def farfield(G, fields, f, pad=4):
    """Scalar angular-spectrum far field of aperture fields (list of 2D arrays).
    Returns kx, ky grids (in units of k0 = 2 pi f) and the FT of each field, masked to the
    light cone |k| < k0 (only those plane waves propagate out of the plane)."""
    n = pad * max(G.Nx, G.Ny)
    k = 2 * np.pi * np.fft.fftshift(np.fft.fftfreq(n, G.h))
    k0 = 2 * np.pi * f
    KX, KY = np.meshgrid(k, k, indexing="ij")
    out = []
    for F in fields:
        FT = np.fft.fftshift(np.fft.fft2(F, s=(n, n)))
        FT[np.hypot(KX, KY) >= k0] = 0
        out.append(FT)
    return KX / k0, KY / k0, out

def winding_on_circle(KX, KY, FT, rho, nphi=720):
    """phase winding (charge) of FT along the circle |k|/k0 = rho, by nearest sampling"""
    phi = 2 * np.pi * np.arange(nphi) / nphi
    k = KX[:, 0]
    dk = k[1] - k[0]
    ix = np.clip(np.round((rho * np.cos(phi) - k[0]) / dk).astype(int), 0, len(k) - 1)
    iy = np.clip(np.round((rho * np.sin(phi) - k[0]) / dk).astype(int), 0, len(k) - 1)
    v = FT[ix, iy]
    ph = np.unwrap(np.angle(np.append(v, v[0])))
    cm = np.fft.fft(v) / nphi
    ms = np.fft.fftfreq(nphi, 1 / nphi).astype(int)
    P = np.abs(cm) ** 2; P /= P.sum()
    return (ph[-1] - ph[0]) / (2 * np.pi), ms, P
