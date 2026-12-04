"""n03  Example PNGs: (a) each ring alone, clean: far-field intensity, phase, interferogram;
(b) one sample per on/off pattern at low noise and at high noise, with its spectrum."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import n02_build_dataset as B
meta = json.load(open("meta.json")); kg = B.kg64; ext = [kg[0], kg[-1], kg[0], kg[-1]]
fig, ax = plt.subplots(3, 4, figsize=(11, 8.4))
for i, m in enumerate(meta["rings"]):
    Fi = B.F[i]
    ax[0, i].imshow(np.abs(Fi.T) ** 2, origin="lower", extent=ext, cmap="inferno")
    ax[0, i].set_title(f"ring {i}: R={m['R_over_a']:.0f}a, l={m['l']:+d}\nλ={m['lambda_nm']:.1f} nm", fontsize=9)
    ax[1, i].imshow(np.angle(Fi.T), origin="lower", extent=ext, cmap="twilight")
    B.rng = np.random.default_rng(1)
    ax[2, i].imshow(B.interferogram(Fi, 1.0, 0.0, 10).T, origin="lower", extent=ext, cmap="gray")
for a in ax.flat: a.set_xticks([]); a.set_yticks([])
ax[0, 0].set_ylabel("far-field |E|²"); ax[1, 0].set_ylabel("phase"); ax[2, 0].set_ylabel("with tilted reference")
fig.suptitle("Single rings, clean (NA 0.5 crop of the light-cone far field)"); fig.tight_layout()
fig.savefig("example_single_rings.png", dpi=130)
for s, name in [(0.05, "low"), (0.9, "high")]:
    B.rng = np.random.default_rng(7)
    fig, ax = plt.subplots(6, 5, figsize=(12, 14.5))
    for c in range(1, 16):
        on = [(c >> i) & 1 for i in range(4)]
        img, spec, y = B.sample(on, s)
        r, col = 2 * ((c - 1) // 5), (c - 1) % 5
        ax[r, col].imshow(img.T, origin="lower", cmap="gray"); ax[r, col].set_xticks([]); ax[r, col].set_yticks([])
        ax[r, col].set_title(f"on={''.join(map(str, on))}  l={[int(v) for v in y]}", fontsize=8)
        ax[r + 1, col].plot(B.LAM, spec, lw=0.8); ax[r + 1, col].set_yticks([]); ax[r + 1, col].tick_params(labelsize=6)
    fig.suptitle(f"All 15 on/off patterns, noise s = {s} (image + spectrum, λ in nm)"); fig.tight_layout()
    fig.savefig(f"example_patterns_noise_{name}.png", dpi=110)
print("ok")
