# Photonic Quantum Hall Effect — ECE 240A final paper

Write-up on Bahari *et al.*, "Photonic quantum Hall effect and multiplexed light sources of large orbital angular momenta", *Nature Physics* **17**, 700 (2021).

| Folder | Contents |
|---|---|
| `paper/` | `main.tex` (bibliography embedded), figures, compiled `main_preview.pdf` |
| `math/` | `derivations.tex` / `derivations.pdf`: derivations behind the background section |
| `reference/` | [`qhe_paper.pdf`](reference/qhe_paper.pdf): earlier write-up on the electronic quantum Hall effect |
| `code/` | scripts that generate the figures (below) |

## Figure → script

| Paper figure | Script |
|---|---|
| `qhe_plateaus.png`, `qhe_edge_states.png` | `code/matlab/05_qhe/qhe_figures.m` |
| `ssh_winding.png` | `code/matlab/02_ssh/ssh_figures.m` |
| `qwz_chern.png` | `code/python/qwz_sim.py` |
| `path_homotopy_munkres_style.png` | `code/matlab/03_chern/path_homotopy_munkres_style.m` |
| `homotopy_paths.png` | `code/matlab/03_chern/homotopy_figure.m` |
| `qwz_sheet_dC2_snapshots.png`, `qwz_sheet_dC0_snapshots.png` | `code/matlab/01_qwz_sheet/qwz_sheet_demo.m` |
| `re_root_locus.png`, `re_phase_portrait.png`, `re_relaxation_vs_pump.png`, `re_LL_vs_paper.png` | `code/matlab/07_rate_eq/rate_eq_analysis.m` (parameters in `re_params.m`; fit in `re_fit_LL.m`) |
| `hole_coupling.png` | `code/hole_coupling/hole_coupling.m` (Python version: `hole_coupling.py`) |
| `ring_farfields.png` | `code/python/photonic/ring/nn_dataset/n03_examples.py` (writes `example_single_rings.png`) |
| `received_pulses.png` | `code/notebooks/ring_decoder.ipynb`, "Send a sentence" cell (`SEND = 0`, `NOISE = 0.9`) |
| `fdtd_attempt.png`, `device_mesh_ring_2views.png`, `meep_forward_backward.png`, `meep_phonon_transmission.png` | Meep runs; scripts not included |

## Running

**MATLAB** (also runs in GNU Octave 8; tested in Octave). From `code/matlab/`:

```matlab
run_all          % every MATLAB figure above, about 4 min in Octave
run_all(true)    % plus the Chern numerical check and the L-L fit
```

Each script writes its PNGs next to itself. `01_qwz_sheet` and `06_yig_fdfd` also write `.mat` files; `plot_sheet_snapshots`, `make_sheet_gif` and `plot_yig` redraw from them without re-solving.

**Python** (3.10+, `numpy scipy matplotlib`; the notebook also needs `torch scikit-learn pandas sentence-transformers spacy`):

```bash
python3 code/python/qwz_sim.py
python3 code/hole_coupling/hole_coupling.py
```

OAM ring dataset and decoder, from `code/python/photonic/ring/nn_dataset/`:

```bash
python3 n02_build_dataset.py   # ring_dataset.npz + meta.json from the committed farfield_R*.npz, ~15 s
python3 n03_examples.py        # example far fields
```

Then open `code/notebooks/ring_decoder.ipynb` in Colab (GPU runtime) and upload `ring_dataset.npz` and `meta.json` when asked. Part B downloads *Moby-Dick* from Project Gutenberg.

The single-ring far fields come from `n01_ring_farfields.py R f` (2D finite-difference Maxwell eigenmodes, `python/photonic/phc.py`; up to an hour and several GB of RAM for R = 16a). `python/photonic/01_benchmark_wang.py` checks that solver against the Chern numbers of Wang *et al.*, Nature **461**, 772 (2009); `python/photonic/ring/r0*.py` are the ring, magnet-sweep and phonon studies built on it.

## Assumptions

The paper's main text does not give the star size, the PhC2 hole radius, the slab thickness, the pump absorption fraction or the carrier lifetime. Values used for them are marked `ASSUMED` / `[assumed]` in the scripts (`photonic_geometry.m`, `hole_coupling.*`, `re_params.m`). The photonic simulations are 2D.
