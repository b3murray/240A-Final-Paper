"""hole_coupling.py  --  cell-to-cell coupling across an air hole (back-of-envelope).

Model: a guided mode with effective index n_eff meets an air hole. Inside the air the
field cannot propagate (n_eff > 1), so it decays as exp(-alpha x) with
    alpha = k0 * sqrt(n_eff^2 - 1),   k0 = 2 pi / wavelength.
Across a hole of diameter d = 2r the field AMPLITUDE that reaches the next cell is
    t = exp(-2 r alpha).
This t is read as the coupling between neighbouring cells (the tunnelling that builds the
bands, the gap and the Chern number), not as loss or noise.
Limits: 1D planar decay through a slab, not a round hole with a Bloch mode; ignores the
leakage down into the YIG substrate.  See README.md.
Outputs (same folder): hole_coupling_py.png, hole_coupling_table.csv
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

# ---------------- inputs ----------------
WAVELENGTH_NM   = 1550.0                 # lasing wavelength used for panel (a) and the table
WAVELENGTHS_CMP = [1300.0, 1550.0, 1600.0]  # comparison in panel (b)
R_NOMINAL_NM    = 126.5                  # ASSUMED hole radius: the paper does not give it
PERIOD_NM       = 1083.9 / 3             # outer-lattice period p/3 = 361.3 nm; holes merge when 2r > period
N_EFF_LIST      = [1.5, 2.0, 2.08, 2.5, 3.0, 3.5]
N_EFF_LIKELY    = 2.08                   # inferred from the paper's ring mode spacing
TARGET          = 0.01                   # coupling target for panel (b)
QUANTITY        = "amplitude"            # "amplitude": t = |E2|/|E1|;  "intensity": t^2 = I2/I1
# ----------------------------------------

out = Path(__file__).resolve().parent
power = 1 if QUANTITY == "amplitude" else 2
qlabel = "field amplitude ratio |E_2|/|E_1|" if power == 1 else "intensity ratio I_2/I_1"

def alpha(n, lam):
    return 2 * np.pi / lam * np.sqrt(np.asarray(n, float) ** 2 - 1)

def coupling(r, n, lam):                 # amplitude (power 1) or intensity (power 2)
    return np.exp(-2 * power * r * alpha(n, lam))

def r_for_target(n, lam):                # radius where coupling == TARGET
    return -np.log(TARGET) / (2 * power * alpha(n, lam))

r_merge = PERIOD_NM / 2

# ---------------- table ----------------
rows = []
for n in N_EFF_LIST:
    a = alpha(n, WAVELENGTH_NM)
    rt = r_for_target(n, WAVELENGTH_NM)
    rows.append([n, 1 / a, np.exp(-2 * R_NOMINAL_NM * a), np.exp(-4 * R_NOMINAL_NM * a),
                 rt, 2 * rt, 2 * rt / PERIOD_NM])
hdr = ("n_eff,decay_length_nm,amplitude_coupling_at_nominal_r,intensity_coupling_at_nominal_r,"
       f"r_for_{TARGET:g}_{QUANTITY}_nm,d_for_{TARGET:g}_{QUANTITY}_nm,d_over_period")
np.savetxt(out / "hole_coupling_table.csv", np.array(rows), delimiter=",", header=hdr,
           comments="", fmt="%.4g")
print(f"wavelength {WAVELENGTH_NM:g} nm, nominal r {R_NOMINAL_NM} nm (ASSUMED), period {PERIOD_NM:.1f} nm")
print(" n_eff  decay(nm)  amp@r0  int@r0  r_target(nm)  d/period")
for n, dl, ta, ti, rt, dt, dp in rows:
    print(f" {n:5.2f}  {dl:8.1f}  {ta:6.3f}  {ti:6.4f}  {rt:10.1f}  {dp:7.2f}")
alpha_merge = -np.log(TARGET) / (power * PERIOD_NM)          # target reached exactly at d = period
n_need = np.sqrt(1 + (alpha_merge * WAVELENGTH_NM / (2 * np.pi)) ** 2)
print(f"target reachable without merging only if n_eff > {n_need:.2f} (at {WAVELENGTH_NM:g} nm)")

# ---------------- figure ----------------
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.linewidth": 0.8})
grey = ["0.75", "0.6", "0.45", "0.3", "0.15"]
red = (0.75, 0.15, 0.10)
shade = "0.90"
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.3))

# (a) coupling vs radius
r = np.linspace(0, 400, 801)
ax1.axvspan(r_merge, r[-1], color=shade, lw=0)
ax1.text(r[-1] - 5, 1.0, "holes merge\n(diameter > period)", va="top", ha="right", fontsize=9, color="0.35")
gi = 0
for n in N_EFF_LIST:
    if n == N_EFF_LIKELY:
        continue
    ax1.semilogy(r, coupling(r, n, WAVELENGTH_NM), color=grey[gi], lw=1.3, label=f"n_eff = {n:g}")
    gi += 1
ax1.semilogy(r, coupling(r, N_EFF_LIKELY, WAVELENGTH_NM), color=red, lw=2.2,
             label=f"n_eff = {N_EFF_LIKELY:g} (likely)")
ax1.axhline(TARGET, color="k", ls="--", lw=0.9)
ax1.text(395, TARGET * 1.4, f"{TARGET:.0%} {QUANTITY}", ha="right", fontsize=9)
ax1.axvline(R_NOMINAL_NM, color="k", ls=":", lw=1.0)
t0 = coupling(R_NOMINAL_NM, N_EFF_LIKELY, WAVELENGTH_NM)
ax1.plot(R_NOMINAL_NM, t0, "o", color=red, ms=6)
ax1.annotate(f"r = {R_NOMINAL_NM:g} nm (assumed)\ncoupling {t0:.2f}", (R_NOMINAL_NM, t0),
             xytext=(R_NOMINAL_NM + 8, t0 * 2.6), fontsize=9)
ax1.set(xlim=(0, r[-1]), ylim=(1e-4 if power == 1 else 1e-8, 1.5),
        xlabel="hole radius r (nm)", ylabel=f"coupling across hole ({qlabel})",
        title=f"(a) Cell-to-cell coupling at {WAVELENGTH_NM:g} nm")
ax1.legend(loc="lower left", fontsize=8, frameon=False)

# (b) radius needed for the target vs n_eff
n = np.linspace(1.05, 4.0, 600)
ymax = 1000
ax2.axhspan(r_merge, ymax, color=shade, lw=0)
ax2.text(3.95, 950, f"holes merge\n(r > period/2 = {r_merge:.0f} nm)", ha="right", va="top", fontsize=9, color="0.35")
ax2.plot(n_need, r_merge, "ks", ms=5)
ax2.annotate(f"reachable only for\nn_eff > {n_need:.1f}", (n_need, r_merge), xytext=(3.2, 25), fontsize=9,
             arrowprops=dict(arrowstyle="-", color="k", lw=0.6))
for lam, ls in zip(WAVELENGTHS_CMP, ["--", "-", ":"]):
    ax2.plot(n, r_for_target(n, lam), color="k", ls=ls, lw=1.3, label=f"{lam:g} nm")
ax2.axhline(R_NOMINAL_NM, color="k", ls=":", lw=0.8)
ax2.text(1.05, R_NOMINAL_NM - 40, f"nominal r = {R_NOMINAL_NM:g} nm (assumed)", fontsize=9)
ax2.axvline(N_EFF_LIKELY, color=red, lw=1.5)
rl = r_for_target(N_EFF_LIKELY, WAVELENGTH_NM)
ax2.plot(N_EFF_LIKELY, rl, "o", color=red, ms=6)
ax2.annotate(f"n_eff ~ {N_EFF_LIKELY:g}: needs r = {rl:.0f} nm\n(diameter {2*rl/PERIOD_NM:.1f} x period)",
             (N_EFF_LIKELY, rl), xytext=(N_EFF_LIKELY + 0.15, rl + 120), fontsize=9, color=red)
ax2.set(xlim=(1.0, 4.0), ylim=(0, ymax), xlabel="effective index n_eff",
        ylabel=f"radius for {TARGET:.0%} {QUANTITY} coupling (nm)",
        title=f"(b) Hole size needed to isolate cells to {TARGET:.0%}")
ax2.legend(title="wavelength", loc="upper right", bbox_to_anchor=(1, 0.80), fontsize=8, frameon=False)

for ax in (ax1, ax2):
    ax.tick_params(direction="in", top=True, right=True)
fig.tight_layout()
fig.savefig(out / "hole_coupling_py.png", dpi=200)
print("saved", out / "hole_coupling_py.png")
