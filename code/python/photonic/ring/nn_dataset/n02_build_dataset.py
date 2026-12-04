"""n02  Build the NN dataset from the 4 single-ring far fields of n01 (no new Maxwell solves).
Each sample = a random nonempty subset of the 4 rings lit by a patterned pump.
Physics of the readout:
  * Rings lase at different wavelengths, so they are mutually incoherent: the camera sums
    the per-ring interferograms in INTENSITY (cross terms average out over the exposure).
  * Each ring's beam is interfered with a tilted plane-wave reference split off from its own
    light (self-referencing, like the paper's interferometer), so a charge-l vortex shows as
    an l-tine fork. The beam-to-reference phase is random per sample and per ring.
  * Spectrum = Lorentzian line per lit ring at lambda_i = a / f_i (a fixed so f = 0.540 <-> 1550 nm).
Noise level s ~ U(0,1) per sample scales every imperfection (see meta.json)."""
import json, glob, numpy as np

rng = np.random.default_rng(240)
RINGS = [4, 8, 12, 16]
TARGET = {4: 0.5566, 8: 0.538, 12: 0.5527, 16: 0.5431}   # spread the 4 lines across the gap
A_NM = 1550 * 0.540                       # lattice constant in nm
NPS = 400                                 # samples per subset -> N = 6000
NIMG = 64; FWHM = 1.5                     # image px, lasing linewidth (nm, spectrometer-limited)

# ---------- choose the lasing mode of each ring ----------
modes, F = [], []
for R in RINGS:
    js = json.load(open(f"farfield_R{R}.json")); z = np.load(f"farfield_R{R}.npz")
    ok = [i for i, m in enumerate(js["modes"]) if m["l"] != 0 and m["l_purity"] > 0.6 and m["circ"] > 0]
    i = min(ok, key=lambda i: abs(js["modes"][i]["f"] - TARGET[R]))
    m = dict(js["modes"][i]); m["R_a"] = R; m["lambda_nm"] = A_NM / m["f"]
    modes.append(m)
    Fi = z["F"][i]
    Fi = Fi.reshape(NIMG, 2, NIMG, 2).mean((1, 3))           # 128 -> 64 px
    F.append(Fi / np.abs(Fi).max())
F = np.array(F); kg = np.load(f"farfield_R{RINGS[0]}.npz")["kgrid"]
kg64 = kg.reshape(NIMG, 2).mean(1)
KX, KY = np.meshgrid(kg64, kg64, indexing="ij")
U = (KX - kg64[0]) / (kg64[-1] - kg64[0])                    # 0..1 across the image
LAM = np.linspace(A_NM / 0.563, A_NM / 0.517, 128)          # spectral grid = topological gap + margin
LBL = np.array([m["l"] for m in modes])
lam0 = np.array([m["lambda_nm"] for m in modes])

def smooth_phase(rms):
    """random smooth phase screen (disorder / aberration): low-pass filtered white noise"""
    w = rng.normal(size=(NIMG, NIMG)) + 1j * rng.normal(size=(NIMG, NIMG))
    k = np.fft.fftfreq(NIMG); K2 = k[:, None] ** 2 + k[None, :] ** 2
    p = np.real(np.fft.ifft2(np.fft.fft2(w) * np.exp(-K2 / (2 * 0.04 ** 2))))
    return rms * p / (p.std() + 1e-12)

def interferogram(Fi, amp, s, q):
    ph = rng.uniform(0, 2 * np.pi)
    beam = amp * Fi * np.exp(1j * (ph + smooth_phase(0.6 * s)))
    ref = amp * 0.5 * np.exp(2j * np.pi * q * U)              # tilted reference, ~q fringes (axis 0)
    return np.abs(beam + ref) ** 2

def sample(on, s):
    on = np.array(on, bool)
    img = np.zeros((NIMG, NIMG)); spec = np.zeros(128)
    q = 10 + rng.normal(0, 0.3 * s)                            # reference tilt jitter
    shift = rng.normal(0, 1.0 * s, 2)                         # beam-centring jitter (px)
    for i in range(4):
        if on[i]:
            P = np.exp(rng.normal(0, 0.35 * s))               # gain / pump variation (power)
            lw = FWHM
        else:
            nb = [j for j in (i - 1, i + 1) if 0 <= j < 4 and on[j]]
            if not nb: continue
            P = rng.uniform(0, 0.08 * s) * len(nb)            # pump leak into neighbour: below threshold
            lw = 6.0                                          # spontaneous emission is broad
            if P <= 0: continue
        Fi = np.roll(F[i], np.round(shift).astype(int), (0, 1))
        img += interferogram(Fi, np.sqrt(P), s, q)
        l0 = lam0[i] + rng.normal(0, 0.6 * s)                 # disorder-induced line shift (nm)
        spec += P * (lw / 2) ** 2 / ((LAM - l0) ** 2 + (lw / 2) ** 2)
    img /= img.max()
    img = rng.poisson(img * (4000 / (1 + 30 * s))) / (4000 / (1 + 30 * s))   # shot noise
    img += rng.normal(0, 0.05 * s, img.shape)                 # detector read noise
    img = np.clip(img, 0, None); img /= img.max()
    spec /= spec.max(); spec += np.abs(rng.normal(0, 0.002 + 0.03 * s, 128)); spec /= spec.max()
    return img.astype(np.float32), spec.astype(np.float32), np.where(on, LBL, 0)

if __name__ == "__main__":
    subsets = [[(c >> i) & 1 for i in range(4)] for c in range(1, 16)]
    X, S, Y, Nz = [], [], [], []
    for sub in subsets:
        for _ in range(NPS):
            s = rng.uniform(0, 1)
            a, b, y = sample(sub, s); X.append(a); S.append(b); Y.append(y); Nz.append(s)
    p = rng.permutation(len(X))
    X, S, Y, Nz = (np.array(v)[p] for v in (X, S, Y, Nz))
    np.savez_compressed("ring_dataset.npz", images=X.astype(np.float32), spectra=S.astype(np.float32),
                        labels=Y.astype(np.int64), noise=Nz.astype(np.float32))
    np.savez_compressed("ring_farfields_clean.npz", F=F.astype(np.complex64), kgrid=kg64, labels=LBL, lam_nm=lam0)
    meta = dict(
        N=len(X), samples_per_subset=NPS, subsets="all 15 nonempty on/off patterns of 4 rings, equally represented, shuffled",
        arrays=dict(images="float32 (N,64,64) far-field interferogram, max-normalised to 1",
                    spectra="float32 (N,128) emission spectrum on wavelength_grid_nm, max-normalised to 1",
                    labels="int64 (N,4) OAM charge l of ring 0..3 (inner to outer), 0 = ring off",
                    noise="float32 (N,) noise level s in [0,1]"),
        image_grid=dict(axes="axis0 = kx/k0, axis1 = ky/k0 (direction sines)", kx_over_k0=[float(kg64[0]), float(kg64[-1])], px=64,
                        note="numerical aperture 0.5 crop of the light-cone far field"),
        wavelength_grid_nm=dict(start=float(LAM[0]), stop=float(LAM[-1]), n=128, spacing="linear",
                                note="f = a/lambda from 0.517 to 0.563: the topological band gap 0.5193-0.5606 (16 px/a) plus a small margin"),
        lattice_constant_nm=A_NM,
        rings=[dict(index=i, R_over_a=m["R_a"], R_um=m["R_a"] * A_NM / 1000, f_a_over_lambda=m["f"], lambda_nm=m["lambda_nm"],
                    l=m["l"], l_purity=m["l_purity"], near_field_m=m["m"], circulation=m["circ"], localisation=m["loc"]) for i, m in enumerate(modes)],
        physics=("Each ring = Wang YIG-rod photonic crystal disk (Chern C=+1) of radius R inside a trivial dielectric-rod crystal; "
                 "the lasing mode is a one-way chiral edge mode on the circle r=R. Each ring was solved ONCE (2D finite-difference "
                 "Maxwell eigenmodes, 16 px/a, PEC box L = 2R+8, scripts n01/../ringjob.py; R = 16a used a nested-dissection LU ordering, "
                 "checked to reproduce the R = 4a modes exactly). Far field = scalar light-cone angular spectrum of Ez (2D approximation, "
                 "not a 3D slab). Radii 4, 8, 12, 16 a: spacing 4a = 2 x the edge-mode half-width (over 83% of each mode's energy lies "
                 "within 2a of its circle), so the edge modes do not overlap; each ring is simulated alone and inter-ring coupling is neglected. Which mode lases was chosen as the "
                 "ring-localised, CCW mode with OAM purity > 0.6 nearest a target frequency, standing in for the gain peak."),
        sample_construction=("Samples are built by superposing the precomputed single-ring far fields, NOT by re-simulating. "
                             "Rings lase at different wavelengths so they add incoherently in intensity on the camera; each ring "
                             "interferes with a tilted plane-wave reference from its own light (~10 fringes across the image along axis 0), with a "
                             "random beam/reference phase per ring per sample, so a charge-l vortex appears as an |l|-tine fork."),
        noise_model={"s": "per-sample level ~ U(0,1); every term below scales with s, s=0 is ideal",
                     "gain_variation": "lit-ring power x exp(N(0, 0.35 s))",
                     "pump_leak": "each OFF ring next to a lit ring emits below threshold: power U(0, 0.08 s) per lit neighbour, broad 6 nm line; label stays 0",
                     "disorder_phase": "smooth random phase screen on each beam, rms 0.6 s rad (correlation ~ 1/0.04 of image)",
                     "disorder_line_shift": "lasing line shifted by N(0, 0.6 s) nm",
                     "alignment": "beam centre jitter N(0, 1.0 s) px, reference fringe count 10 + N(0, 0.3 s)",
                     "detector": "Poisson shot noise with 4000/(1+30 s) counts at peak, plus Gaussian read noise 0.05 s; spectrum floor |N(0, 0.002+0.03 s)|"},
        caveats=["2D model: far field is a light-cone Fourier transform, not a 3D emission calculation",
                 "C4 lattice mixes l with l+-4, l+-8; this impurity is in the far fields (see l_purity)",
                 "no gain dynamics or mode competition; the lasing mode per ring is fixed",
                 "each ring always lases at the same l, so the spectrum alone also identifies the on/off pattern"],
        files=dict(dataset="ring_dataset.npz", clean_far_fields="ring_farfields_clean.npz (complex F per ring, 64x64)",
                   scripts=["n01_ring_farfields.py", "n02_build_dataset.py", "n03_examples.py"]),
        suggested_split="hold out e.g. 20% at random; also test on s > 0.8 only",
        seed=240)
    json.dump(meta, open("meta.json", "w"), indent=1)
    print(len(X), LBL, lam0.round(1))
