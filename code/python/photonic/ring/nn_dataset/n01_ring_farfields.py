"""n01  Solve each of the 4 rings ONCE (16 px/a FD Maxwell, same solver/crystals as ring/).
Each ring = Wang(+kappa) YIG disk of radius R in the trivial crystal, closed PEC box L = 2R + 8.
For every ring-localised eigenmode near the ring's target frequency we keep: f, near-field m,
far-field l (dominant OAM of the light-cone far field) and the complex far field resampled on a
fixed (kx, ky)/k0 grid of 128 x 128 over [-KMAX, KMAX]^2 (re-referenced to the ring centre).
Usage: python3 n01_ring_farfields.py R f_target   -> farfield_R<R>.npz"""
import os, sys, json, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
os.environ.setdefault("RING_OUT", "/tmp/ring_out_nn")
from ringjob import *
from scipy.ndimage import map_coordinates

KMAX, NG = 0.5, 128
R = float(sys.argv[1]); ft = float(sys.argv[2]); L = int(os.environ.get("RING_L", 2 * R + 8))
t = time.time()
G, mat = ring_geometry(RES, L, R, (yig(+YIG_KAPPA), YIG_R), (diel(TRIV["eps"]), TRIV["r"]))
def nd_order(nx, ny, leaf=64):
    """geometric nested-dissection ordering of an nx x ny grid (row-major index i*ny + j):
    split the longer side by a 1-pixel separator line, order both halves recursively, separator last.
    Width-1 separators decouple the halves for the solver's (up to 9-point) stencil."""
    out = []
    def rec(i0, i1, j0, j1):
        if (i1 - i0) * (j1 - j0) <= leaf:
            I, J = np.meshgrid(np.arange(i0, i1), np.arange(j0, j1), indexing="ij"); out.append((I * ny + J).ravel()); return
        if i1 - i0 >= j1 - j0:
            m = (i0 + i1) // 2; rec(i0, m, j0, j1); rec(m + 1, i1, j0, j1); out.append(m * ny + np.arange(j0, j1))
        else:
            m = (j0 + j1) // 2; rec(i0, i1, j0, m); rec(i0, i1, m + 1, j1); out.append(np.arange(i0, i1) * ny + m)
    rec(0, nx, 0, ny); return np.concatenate(out)

if os.environ.get("ND"):
    # memory-saving variant for the big rings: SAME eigenproblem and shift-invert as phc.sparse_near,
    # but the LU uses a geometric nested-dissection ordering (fill ~ n log n) instead of SuperLU's MMD.
    import scipy.sparse as sp, scipy.sparse.linalg as spla, ringtools
    def sparse_near_nd(A, W, f0, k=20, vecs=True):
        sig = (TWO_PI * f0) ** 2
        d = 1.0 / np.sqrt(W.diagonal().real); D = sp.diags(d)
        B = (D @ A @ D).tocsc(); n = B.shape[0]
        P = nd_order(G.Nx, G.Ny); Pinv = np.empty_like(P); Pinv[P] = np.arange(n)
        M = (B - sig * sp.identity(n, format="csc")).tocsr()[P][:, P].tocsc()
        lu = spla.splu(M, permc_spec="NATURAL", diag_pivot_thresh=0.0, options=dict(SymmetricMode=True))
        print("LU nnz", lu.L.nnz + lu.U.nnz, flush=True)
        OP = spla.LinearOperator((n, n), matvec=lambda v: lu.solve(v[P])[Pinv], dtype=complex)
        ev, Ug = spla.eigsh(B, k=k, sigma=sig, which="LM", OPinv=OP, tol=1e-10)
        o = np.argsort(ev.real); ev, Ug = ev[o], Ug[:, o]
        return np.sign(ev.real) * np.sqrt(np.abs(ev.real)) / TWO_PI, d[:, None] * Ug
    ringtools.sparse_near = sparse_near_nd

if os.environ.get("LU32"):
    # memory-saving variant for the largest ring: identical problem, LU factor stored in single
    # precision (complex64) and used as the shift-invert preconditioner of eigsh in double.
    import phc, scipy.sparse as sp, scipy.sparse.linalg as spla
    def sparse_near32(A, W, f0, k=20, vecs=True):
        sig = (TWO_PI * f0) ** 2
        d = 1.0 / np.sqrt(W.diagonal().real); D = sp.diags(d)
        B = (D @ A @ D).tocsc(); n = B.shape[0]
        lu = spla.splu((B - sig * sp.identity(n, format="csc")).astype(np.complex64).tocsc(), permc_spec="MMD_AT_PLUS_A")
        OP = spla.LinearOperator((n, n), matvec=lambda v: lu.solve(v.astype(np.complex64)).astype(complex), dtype=complex)
        ev, Ug = spla.eigsh(B, k=k, sigma=sig, which="LM", OPinv=OP, tol=1e-7)
        o = np.argsort(ev.real); ev, Ug = ev[o], Ug[:, o]
        return np.sign(ev.real) * np.sqrt(np.abs(ev.real)) / TWO_PI, d[:, None] * Ug
    import ringtools; ringtools.sparse_near = sparse_near32
f, U, loc, aux = ring_modes(G, mat, ft, R, k=int(sys.argv[3]) if len(sys.argv) > 3 else 14)
g = np.linspace(-KMAX, KMAX, NG)
GX, GY = np.meshgrid(g, g, indexing="ij")
rows, FF = [], []
for i in np.argsort(f):
    if loc[i] < 0.7: continue
    e = U[:, i]
    ms, P, _ = azimuthal_spectrum(G, e, R); j = np.argmax(P)
    d, (KX, KY, F) = scalar_far(G, e, f[i])
    k = KX[:, 0]; dk = k[1] - k[0]
    ix = (GX - k[0]) / dk; iy = (GY - k[0]) / dk
    Fg = map_coordinates(F.real, [ix, iy], order=1) + 1j * map_coordinates(F.imag, [ix, iy], order=1)
    Fg /= np.sqrt((np.abs(Fg) ** 2).sum())
    rows.append(dict(f=float(f[i]), loc=float(loc[i]), m=int(ms[j]), m_purity=float(P[j]),
                     circ=circulation(G, e, aux, f[i], R), l=d["l_dom"], l_purity=d["l_purity"], rho_pk=d["rho_pk"]))
    FF.append(Fg.astype(np.complex64))
np.savez_compressed(f"farfield_R{int(R)}.npz", F=np.array(FF), kgrid=g, f=np.array([r["f"] for r in rows]))
json.dump(dict(R=R, L=L, f_target=ft, secs=time.time() - t, modes=rows), open(f"farfield_R{int(R)}.json", "w"), indent=1)
print(R, f"{time.time()-t:.0f}s", [(round(r["f"], 4), r["m"], r["l"], round(r["l_purity"], 2), round(r["circ"], 2)) for r in rows], flush=True)
