"""r03  Figures from the saved ring runs (no new physics here; everything is read from
out/data/r01_*.json and out/fields_*.npz written by r01_rings.py)."""
import json, glob, os
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from ringjob import *
D = lambda t: json.load(open(f"{OUT}/data/r01_{t}.json"))
FIG = f"{OUT}/figs"
GAP = (0.5193, 0.5606)
LOC = 0.5

def far(G, e, f):
    KX, KY, (F,) = farfield(G, [e], f)
    F = F * np.exp(1j * TWO_PI * f * (KX * G.Lx / 2 + KY * G.Ly / 2))
    return KX, KY, F

def ring_modes_figure():
    z = np.load(f"{OUT}/fields_ring1.npz"); w = z["w"]; L = 20; R = 6
    G = Grid(w.shape[0], w.shape[1], 1 / RES)
    d = D("ring1"); fm = {round(m["f"], 5): m for m in d["modes"]}
    want = [-8, -3, +3]
    rows = []
    for i, f in enumerate(z["f_all"]):
        m = fm.get(round(float(f), 5))
        if m and m["m"] in want and m["m"] not in [r[1]["m"] for r in rows]:
            rows.append((i, m))
    rows.sort(key=lambda r: r[1]["m"])
    fig, ax = plt.subplots(len(rows), 5, figsize=(22, 4.4 * len(rows)))
    th = np.linspace(0, 2 * np.pi, 200)
    for r, (i, m) in enumerate(rows):
        e = z["E_all"][i]; f = float(z["f_all"][i])
        a = ax[r]
        a[0].imshow(np.abs(e).T, origin="lower", extent=[0, L, 0, L], cmap="magma")
        a[0].contour(np.linspace(0, L, w.shape[0]), np.linspace(0, L, w.shape[1]), w.T, levels=[3], colors="w", linewidths=0.3)
        a[0].plot(L / 2 + R * np.cos(th), L / 2 + R * np.sin(th), "c--", lw=0.6)
        a[0].set_title(f"near field |Ez|, f = {f:.4f}\nWang(+κ) disk R = 6a in trivial crystal")
        a[1].imshow(np.angle(e).T, origin="lower", extent=[0, L, 0, L], cmap="hsv")
        a[1].set_title(f"near-field phase of Ez\ndominant azimuthal order m = {m['m']:+d} (purity on r=R {m['purity']:.2f})")
        KX, KY, F = far(G, e, f)
        lim = [KX.min(), KX.max(), KY.min(), KY.max()]
        I = np.abs(F) ** 2
        a[2].imshow(I.T, origin="lower", extent=lim, cmap="inferno"); a[2].set_xlim(-1, 1); a[2].set_ylim(-1, 1)
        a[2].set_title("far-field intensity (light cone, k∥/k0)\nscalar angular-spectrum approximation")
        ph = np.where(I > 0.02 * I.max(), np.angle(F), np.nan)
        a[3].imshow(ph.T, origin="lower", extent=lim, cmap="hsv"); a[3].set_xlim(-1, 1); a[3].set_ylim(-1, 1)
        a[3].set_facecolor("k")
        a[3].set_title(f"far-field phase (where I > 2% of max)\nwinding around bright ring: l = {m['l_far']:+.0f}")
        ls = np.array(sorted(map(int, m["oam"]))); P = np.array([m["oam"][str(l)] if str(l) in m["oam"] else m["oam"][l] for l in ls])
        a[4].bar(ls, P, color="C0"); a[4].set_xlim(-25, 25); a[4].set_xlabel("OAM number l")
        a[4].set_title(f"OAM spectrum of the whole far field\ndominant l = {m['l_dom']:+d}, purity {m['l_purity']:.2f}")
    fig.suptitle("Simulated one-way ring modes and their far fields (2D FDFD eigenmodes; far field = Fourier transform of Ez restricted to the light cone, NOT a 3D slab simulation)", fontsize=11)
    fig.tight_layout(); fig.savefig(f"{FIG}/r03a_ring_modes_farfield.png", dpi=110); plt.close(fig)
    # paper-style: interfere each beam with its mirror image (l -> -l): 2|l| petals
    fig, ax = plt.subplots(1, len(rows), figsize=(5 * len(rows), 4.8))
    for a, (i, m) in zip(ax, rows):
        KX, KY, F = far(G, z["E_all"][i], float(z["f_all"][i]))
        lim = [KX.min(), KX.max(), KY.min(), KY.max()]
        a.imshow((np.abs(F + F[::-1, :]) ** 2).T, origin="lower", extent=lim, cmap="inferno")
        rr = 2.2 * m["rho_pk"] if m["rho_pk"] > 0.05 else 0.5
        a.set_xlim(-rr, rr); a.set_ylim(-rr, rr)
        a.set_title(f"far field + its mirror image, l = {m['l_dom']:+d}\nexpect 2|l| = {2*abs(m['l_dom'])} petals")
    fig.tight_layout(); fig.savefig(f"{FIG}/r03b_mirror_interference.png", dpi=110); plt.close(fig)

def ladders_figure():
    fig, ax = plt.subplots(1, 3, figsize=(18, 5.2))
    norm = Normalize(-0.5, 0.5)
    for name, mk in [("ring1", "o"), ("ring1r", "s"), ("ring2", "^")]:
        d = D(name); M = [m for m in d["modes"] if m["loc"] > LOC]
        sc = ax[0].scatter([m["m"] for m in M], [m["f"] for m in M], c=[m["circ"] for m in M], cmap="coolwarm", norm=norm, marker=mk, s=40, edgecolor="k", lw=0.3, label=name)
        Mg = [m for m in M if GAP[0] < m["f"] < GAP[1]]
        ax[1].plot([m["m"] for m in Mg], [m["l_dom"] for m in Mg], mk, label=name, alpha=0.8)
        ax[2].plot([m["f"] for m in Mg], [m["l_purity"] for m in Mg], mk, label=name)
    ax[0].axhspan(*GAP, color="y", alpha=0.15); plt.colorbar(sc, ax=ax[0], label="circulation (+1 CCW, −1 CW)")
    ax[0].set_xlabel("dominant azimuthal order m (near field)"); ax[0].set_ylabel("ωa/2πc"); ax[0].legend(fontsize=8)
    ax[0].set_title("ring-mode ladders: frequency vs m\n(one mode per m; slope sign = direction)")
    ax[1].plot([-20, 20], [-20, 20], "k:", lw=0.6); ax[1].set_xlabel("near-field m"); ax[1].set_ylabel("dominant far-field OAM l"); ax[1].legend(fontsize=8)
    ax[1].set_title("far-field OAM number vs near-field order (modes in gap)")
    ax[2].set_xlabel("ωa/2πc"); ax[2].set_ylabel("OAM purity (share of dominant l)"); ax[2].axvspan(*GAP, color="y", alpha=0.15); ax[2].legend(fontsize=8)
    ax[2].set_title("far-field OAM purity across the gap")
    fig.tight_layout(); fig.savefig(f"{FIG}/r03c_ladders.png", dpi=120); plt.close(fig)

def rscan_figure(frefs=(0.525, 0.555)):
    """If each ring mode is the interface's one-way edge wave closed on itself, its order is
    m = k_edge(f) * R_eff, so m / (2 pi R) plotted against f should fall on ONE curve (the edge
    dispersion) for every radius, and m at fixed f grows linearly with circumference."""
    Rs = [3, 4, 5, 6, 7, 8]
    fig, ax = plt.subplots(1, 3, figsize=(18, 5))
    fsr, mfix = [], {fr: [] for fr in frefs}
    for R in Rs:
        d = D("ring1" if R == 6 else f"R{R}")
        M = sorted([m for m in d["modes"] if m["loc"] > LOC and GAP[0] < m["f"] < GAP[1] and m["circ"] > 0], key=lambda m: m["f"])
        ms = np.array([m["m"] for m in M]); fs = np.array([m["f"] for m in M])
        ax[0].plot(fs, ms / (2 * np.pi * R), "o", ms=4, label=f"R = {R}a")
        fsr.append(float(np.median(np.diff(fs))))
        for fr in frefs:
            j = np.argmin(np.abs(fs - fr)); mfix[fr].append(int(ms[j]) if abs(fs[j] - fr) < 0.004 else np.nan)
    ax[0].axvspan(*GAP, color="y", alpha=0.12); ax[0].axhline(0, color="k", lw=0.5)
    ax[0].set_xlabel("ωa/2πc"); ax[0].set_ylabel("m / (2πR)   [= edge wavenumber / 2π, units 1/a]"); ax[0].legend(fontsize=8)
    ax[0].set_title("all radii collapse on one edge dispersion curve\n(outliers = a lattice-folded harmonic won on r = R)")
    C = 2 * np.pi * np.array(Rs, float)
    fits = {}
    for fr, mk in zip(frefs, ["o", "s"]):
        y = np.array(mfix[fr], float); ok = np.isfinite(y)
        q = np.polyfit(C[ok], y[ok], 1); fits[fr] = q.tolist()
        ax[1].plot(C, y, mk, label=f"f = {fr}: slope {q[0]:+.3f} per a"); ax[1].plot(C, np.polyval(q, C), "k--", lw=0.6)
    ax[1].set_xlabel("ring circumference 2πR (units of a)"); ax[1].set_ylabel("azimuthal order m of the ring mode nearest f")
    ax[1].legend(fontsize=8); ax[1].set_title("at fixed frequency, |m| (= far-field l) grows linearly with circumference")
    ax[2].plot(1 / C, fsr, "o"); q2 = np.polyfit(1 / C, fsr, 1); ax[2].plot(1 / C, np.polyval(q2, 1 / C), "k--", lw=0.8)
    ax[2].set_xlabel("1 / circumference (1/a)"); ax[2].set_ylabel("median spacing between neighbouring modes Δf")
    ax[2].set_title(f"mode spacing ∝ 1/circumference\n(slope = edge group velocity v_g/c = {q2[0]:.3f})")
    fig.tight_layout(); fig.savefig(f"{FIG}/r03d_radius_scan.png", dpi=120); plt.close(fig)
    return dict(R=Rs, m_at_f={str(k): v for k, v in mfix.items()}, fits=fits, fsr=fsr, vg=float(q2[0]))

def sweep_stats(d, window=None):
    lo, hi = window if window is not None else d["window"]
    fs = [m["f"] for m in d["modes"]]
    covered = min(fs) <= lo and max(fs) >= hi
    M = [m for m in d["modes"] if m["loc"] > LOC and lo < m["f"] < hi]
    fc = 0.5 * (lo + hi)
    mid = min(M, key=lambda m: abs(m["f"] - fc)) if M else None
    # chirality from slope of f vs m (fit over in-window localised modes)
    slope = np.polyfit([m["m"] for m in M], [m["f"] for m in M], 1)[0] if len(M) > 3 else np.nan
    return dict(n=len(M), circ=float(np.mean([m["circ"] for m in M])) if M else np.nan,
                circ_pos=sum(m["circ"] > 0.05 for m in M), circ_neg=sum(m["circ"] < -0.05 for m in M),
                loc=float(np.mean([m["loc"] for m in M])) if M else np.nan, slope=float(slope),
                l_mid=mid["l_dom"] if mid else np.nan, pur_mid=mid["l_purity"] if mid else np.nan,
                m_mid=mid["m"] if mid else np.nan, f_mid=mid["f"] if mid else np.nan,
                n_all_loc=sum(m["loc"] > LOC for m in d["modes"]), window=[lo, hi], covered=bool(covered))

def kappa_figure():
    rows = json.load(open(f"{OUT}/data/r00b_kappa.json"))["rows"]
    ks = sorted(r["kappa"] for r in rows)
    S = {}
    for k in ks:
        t = "ring1" if k == 12.4 else ("ring1r_mu" if k == -12.4 else f"k{k:+.2f}")
        fn = f"{OUT}/data/r01_{t}.json"
        if k == -12.4: fn = f"{OUT}/data/r01_ring1r.json"
        if os.path.exists(fn): S[k] = (json.load(open(fn)), sweep_stats(json.load(open(fn))))
    fig, ax = plt.subplots(2, 2, figsize=(15, 10))
    kk = [r["kappa"] for r in rows]
    ax[0, 0].fill_between(kk, [r["lo"] for r in rows], [r["hi"] for r in rows], color="y", alpha=0.3, label="Wang bulk gap (r00b)")
    for k, (d, s) in S.items():
        M = [m for m in d["modes"] if m["loc"] > LOC]
        ax[0, 0].scatter([k] * len(M), [m["f"] for m in M], c=[m["circ"] for m in M], cmap="coolwarm", norm=Normalize(-.5, .5), s=12)
    ax[0, 0].set_xlabel("κ (gyrotropy; sign = magnet direction)"); ax[0, 0].set_ylabel("ωa/2πc"); ax[0, 0].legend(fontsize=8)
    ax[0, 0].set_title("ring-localised modes (colour = circulation, red CCW / blue CW)")
    K = sorted(S)
    ax[0, 1].plot(K, [S[k][1]["circ_pos"] for k in K], "r^-", label="CCW modes in gap")
    ax[0, 1].plot(K, [S[k][1]["circ_neg"] for k in K], "bv-", label="CW modes in gap")
    ax[0, 1].set_xlabel("κ"); ax[0, 1].set_ylabel("number of ring modes"); ax[0, 1].legend(fontsize=8)
    ax[0, 1].set_title("direction of the ring modes vs magnet strength")
    ax[1, 0].plot(K, [S[k][1]["l_mid"] for k in K], "ko-", label="far-field l of mode nearest mid-gap")
    ax[1, 0].plot(K, [S[k][1]["m_mid"] for k in K], "c.--", label="its near-field m")
    ax[1, 0].set_xlabel("κ"); ax[1, 0].set_ylabel("l"); ax[1, 0].legend(fontsize=8)
    ax[1, 0].set_title("OAM of the mid-gap ring mode")
    ax[1, 1].plot(K, [S[k][1]["pur_mid"] for k in K], "ko-", label="OAM purity (mid-gap mode)")
    ax[1, 1].plot(K, [S[k][1]["loc"] for k in K], "gs-", label="mean localisation on the ring")
    ax[1, 1].plot(kk, [(r["hi"] - r["lo"]) / 0.0413 for r in rows], "y-", label="bulk gap / gap at |κ| = 12.4")
    ax[1, 1].set_xlabel("κ"); ax[1, 1].legend(fontsize=8); ax[1, 1].set_title("purity and survival")
    fig.suptitle("Magnet sweep through the transition (κ: +12.4 → 0 → −12.4 at fixed μ_eff; bulk C(1–2) = +1 for κ>0, −1 for κ<0)")
    fig.tight_layout(); fig.savefig(f"{FIG}/r03e_kappa_sweep.png", dpi=120); plt.close(fig)
    return {k: S[k][1] for k in K}

def phonon_figure():
    pats = ["acL_q2", "acL_q4", "acT_q4", "opt_q0", "opt_qX"]
    base = sweep_stats(D("ring1"))
    crit = {}
    B16 = {}
    for r in json.load(open(f"{OUT}/data/r00c_phonon_bulk16.json")):
        crit.setdefault(r["name"], []).append((r["A"], r["gap"], r["C"])); B16[(r["name"], round(r["A"], 2))] = r
    fig, ax = plt.subplots(2, 3, figsize=(19, 10))
    out = {}
    for p in pats:
        As, S = [0.0], [base]
        for fn in sorted(glob.glob(f"{OUT}/data/r01_{p}_A*.json")):
            d = json.load(open(fn)); A = d["phonon"][1]; b = B16[(p, round(A, 2))]
            if b["gap_hi"] <= b["gap_lo"]:      # bulk gap closed: no window, nothing counted
                continue
            As.append(A); S.append(sweep_stats(d, (b["gap_lo"], b["gap_hi"])))
            S[-1]["C_bulk"] = b["C"]
        o = np.argsort(As); As = np.array(As)[o]; S = [S[i] for i in o]
        out[p] = dict(A=As.tolist(), stats=S)
        ax[0, 0].plot(As, [s["circ_pos"] for s in S], "o-", label=p)
        ax[0, 1].plot(As, [s["circ_neg"] for s in S], "o-", label=p)
        ax[0, 2].plot(As, [s["loc"] for s in S], "o-", label=p)
        ax[1, 0].plot(As, [s["l_mid"] for s in S], "o-", label=p)
        ax[1, 1].plot(As, [s["pur_mid"] for s in S], "o-", label=p)
        if p in crit:
            c = sorted(crit[p]); ax[1, 2].plot([0] + [x[0] for x in c], [0.0413] + [x[1] for x in c], "o-", label=f"{p}")
            for x in c:
                if abs(x[2] - 1) > 0.1: ax[1, 2].annotate(f"C={x[2]:.0f}", (x[0], x[1]), fontsize=7)
            bad = [x[0] for x in c if x[1] <= 0 or abs(x[2] - 1) > 0.1]
            if bad:
                for a in ax.flat[:5]: a.axvline(min(bad), ls=":", lw=0.8, color=a.lines[-1].get_color())
    titles = ["CCW ring modes in the gap (count)", "CW ring modes in the gap (count)", "mean localisation on the ring",
              "far-field l of the mode nearest mid-gap", "OAM purity of that mode", "bulk gap of the distorted Wang crystal (16 px/a, r00c)"]
    for a, t in zip(ax.flat, titles):
        a.set_title(t); a.set_xlabel("phonon amplitude A (units of a)"); a.legend(fontsize=7)
    ax[1, 2].axhline(0, color="k", lw=0.5)
    fig.suptitle("Frozen phonons applied to the rods of the ring's Wang disk (patterns from 03_phonons_bulk.py). Ring modes counted inside each distorted crystal's OWN gap; amplitudes with a closed gap are omitted. Dotted: first A with C ≠ 1")
    fig.tight_layout(); fig.savefig(f"{FIG}/r03f_phonon_sweep.png", dpi=120); plt.close(fig)
    return out

def transition_figure():
    """acL_q2 ring at R = 9a across the bulk C = 1 -> 2 transition."""
    cases = [(0.0, "A = 0 (C = 1)"), (0.18, "A = 0.18 (C = 1, gap narrowing)"), (0.30, "A = 0.30 (C = 2)"), (0.36, "A = 0.36 (C = 2)")]
    fig, ax = plt.subplots(1, 5, figsize=(25, 5.2))
    dens = []
    for a, (A, lab) in zip(ax, cases):
        d = json.load(open(f"{OUT}/data/r01b_acL_q2_R9_A{A:.2f}.json")); lo, hi = d["window"]
        M = [m for m in d["modes"] if m["loc"] > LOC]
        sc = a.scatter([m["m"] for m in M], [m["f"] for m in M], c=[m["circ"] for m in M], cmap="coolwarm", norm=Normalize(-.4, .4), s=30, edgecolor="k", lw=0.3)
        a.axhspan(lo, hi, color="y", alpha=0.2)
        n = sum(lo < m["f"] < hi for m in M); ccw = sum(lo < m["f"] < hi and m["circ"] > 0.02 for m in M)
        pur = [m["l_purity"] for m in M if lo < m["f"] < hi]
        dens.append((A, n / (hi - lo), ccw, n, float(np.median(pur))))
        a.set_title(f"{lab}\n{n} ring modes in its own gap ({ccw} CCW); median OAM purity {np.median(pur):.2f}", fontsize=9)
        a.set_xlabel("dominant azimuthal order m"); a.set_ylabel("ωa/2πc")
    plt.colorbar(sc, ax=ax[3], label="circulation")
    A_, D_ = [x[0] for x in dens], [x[1] for x in dens]
    ax[4].bar(range(4), np.array(D_) / D_[1], color=["C0", "C0", "C3", "C3"])
    ax[4].set_xticks(range(4)); ax[4].set_xticklabels([f"A={a:.2f}" for a in A_])
    ax[4].axhline(1, color="k", lw=0.5); ax[4].axhline(2, color="k", lw=0.5, ls=":")
    ax[4].set_ylabel("ring modes per unit frequency / value at A = 0.18")
    ax[4].set_title("mode density in the gap (2 channels -> about 2x)")
    fig.suptitle("Acoustic phonon acL_q2 frozen into the ring's Wang disk (R = 9a): bulk C goes 1 -> 2 between A = 0.22 and 0.26. Yellow band = that crystal's own bulk gap (16 px/a)")
    fig.tight_layout(); fig.savefig(f"{FIG}/r03g_phonon_transition_ring.png", dpi=115); plt.close(fig)
    return dens

if __name__ == "__main__":
    import sys
    what = sys.argv[1:] or ["modes", "ladders", "R", "kappa", "phonon", "trans"]
    summ = {}
    if "modes" in what: ring_modes_figure()
    if "ladders" in what: ladders_figure()
    if "R" in what: summ["R"] = rscan_figure()
    if "kappa" in what: summ["kappa"] = kappa_figure()
    if "phonon" in what: summ["phonon"] = phonon_figure()
    if "trans" in what: summ["transition"] = transition_figure()
    json.dump(summ, open(f"{OUT}/data/r03_summary.json", "w"), indent=1, default=float)
    print(json.dumps(summ, indent=0, default=float)[:3000])
