# Identifiability and reliability of histology-guided super-resolved spatial gene expression

Audit of iStar, XFuse, scstGCN, FineST and UTOPIA on Xenium sections aggregated into pseudo-Visium spots.

- Paper: `conference/` (`main.tex`, sections in `conference/sections/`, tables and figures in `conference/floats/`).
- Experiment record: `reference/iStar-Identifiability-Phase0-实验记录.md`. It holds the pre-registered rules, the results, the amendments and the reproduction commands (§6).
- Code: `scripts/`. Upstream method code is in `istar/`, `xfuse/`, `scstGCN/`, `FineST/` and `utopia/`.
- Results: `results/phase0/` (feasible set, audits) and `results/phase1/` (prediction, calibration, cross-method checks). Figures are in `results/figures/` (`scripts/make_figures.py`, `scripts/fig_maps.py`).
- Environments:
  - `.venv` (`requirements.txt`) for the Phase 0 LP scripts;
  - `.venv-gpu` (`requirements-gpu.txt`) for everything else. Set `OMP_NUM_THREADS=4` for GPU training.
- Data: `/data/datasets/10Xgenomics/` (two breast sections, colon, three mouse brain replicates).
