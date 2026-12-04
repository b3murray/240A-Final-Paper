"""One ring-cavity eigen-solve + analysis, shared by every ring script.
Geometry: closed PEC box L x L, rods with centre within R of the box centre belong to the
INSIDE crystal, the rest to the OUTSIDE crystal (ringtools.ring_geometry, unchanged).
For every eigenmode returned near the window centre we record:
  f, loc      frequency and fraction of energy within +-2a of the circle r = R
  m, purity   dominant azimuthal order of Ez on r = R and its share of |c_m|^2
  circ        net circulation = (integral of azimuthal Poynting flux) / (integral of |S|)
              over the annulus R-2a < r < R+2a; +1 = counter-clockwise, -1 = clockwise,
              0 = standing wave.  Computed from Ez and the in-plane H of the same mode.
  far field   scalar angular-spectrum transform of Ez (light cone |k| < k0 kept), the
              brightest ring radius rho_pk and the phase winding l of Ez's far field around
              it; also the draft's sigma+/- (Hx -+ i Hy) windings for reference.
"""
import numpy as np, time
from common import *

def circulation(G, e, aux, f, R, half=2.0):
    Hx, Hy = inplane_H(G, e, aux, TWO_PI * f)
    E = e.reshape(G.Nx, G.Ny)
    Sx = -0.5 * np.real(E * np.conj(Hy)); Sy = 0.5 * np.real(E * np.conj(Hx))
    c = G.Lx / 2; x = G.X - c; y = G.Y - c; r = np.hypot(x, y) + 1e-12
    Sphi = (-y * Sx + x * Sy) / r
    msk = np.abs(r - R) < half
    return float(Sphi[msk].sum() / np.hypot(Sx, Sy)[msk].sum())

def scalar_far(G, e, f, pad=4):
    E = e.reshape(G.Nx, G.Ny)
    KX, KY, (F,) = farfield(G, [E], f, pad=pad)
    # farfield() transforms about the grid corner; re-reference the phase to the ring centre
    # (otherwise a linear phase ramp e^{-i k.c} smears the OAM spectrum; the winding is unaffected)
    F = F * np.exp(1j * TWO_PI * f * (KX * G.Lx / 2 + KY * G.Ly / 2))
    I = np.abs(F) ** 2
    rho = np.hypot(KX, KY)
    rb = np.arange(0.0, 1.0, 0.02)
    prof = np.array([I[(rho >= a) & (rho < a + 0.02)].mean() for a in rb])
    rho_pk = float(rb[np.argmax(prof)] + 0.01)
    l, ms, P = winding_on_circle(KX, KY, F, rho_pk)
    ls, Pl = oam_spectrum(KX, KY, F)
    j = np.argmax(Pl)
    return dict(rho_pk=rho_pk, l_far=float(np.round(l, 2)), l_dom=int(ls[j]), l_purity=float(Pl[j]),
                oam=dict(zip(ls.tolist(), np.round(Pl, 4).tolist())), prof=prof.tolist()), (KX, KY, F)

def oam_spectrum(KX, KY, F, nr=100, nphi=256, lmax=40):
    """OAM decomposition of the whole far field inside the light cone: resample F on a
    polar grid (bilinear), FFT in phi -> c_l(rho), P_l = sum_rho |c_l|^2 rho drho, normalised."""
    from scipy.ndimage import map_coordinates
    k = KX[:, 0]; dk = k[1] - k[0]
    rho = (np.arange(nr) + 0.5) / nr
    phi = 2 * np.pi * np.arange(nphi) / nphi
    RR, PP = np.meshgrid(rho, phi, indexing="ij")
    ix = (RR * np.cos(PP) - k[0]) / dk; iy = (RR * np.sin(PP) - k[0]) / dk
    v = map_coordinates(F.real, [ix, iy], order=1) + 1j * map_coordinates(F.imag, [ix, iy], order=1)
    c = np.fft.fft(v, axis=1) / nphi
    ls = np.fft.fftfreq(nphi, 1 / nphi).astype(int)
    P = (np.abs(c) ** 2 * rho[:, None]).sum(0); P /= P.sum()
    sel = np.abs(ls) <= lmax
    return ls[sel], P[sel]

def run_case(tag, inside, outside, R, L, f0, k=40, disp_in=None, keep_field=None, want_far=True, keep_all=False):
    t = time.time()
    G, m = ring_geometry(RES, L, R, inside, outside, disp_in=disp_in)
    f, U, loc, aux = ring_modes(G, m, f0, R, k=k)
    modes = []
    for i in np.argsort(f):
        e = U[:, i]
        ms, P, _ = azimuthal_spectrum(G, e, R)
        j = np.argmax(P)
        d = dict(f=float(f[i]), loc=float(loc[i]), m=int(ms[j]), purity=float(P[j]),
                 circ=circulation(G, e, aux, f[i], R))
        if want_far and loc[i] > 0.5:
            ff, _ = scalar_far(G, e, f[i]); d.update(ff)
        modes.append(d)
    out = dict(tag=tag, R=R, L=L, f0=f0, k=k, secs=time.time() - t, modes=modes)
    fields = None
    if keep_field is not None:
        lo, hi = keep_field
        cand = [i for i in range(len(f)) if loc[i] > 0.5 and lo < f[i] < hi]
        if cand:
            i = min(cand, key=lambda i: abs(f[i] - 0.5 * (lo + hi)))
            fields = dict(e=U[:, i].reshape(G.Nx, G.Ny).astype(np.complex64), w=m["w"].astype(np.float32), f=f[i])
            if keep_all:
                fields["E_all"] = U[:, cand].T.reshape(len(cand), G.Nx, G.Ny).astype(np.complex64)
                fields["f_all"] = f[cand]
    return out, fields
