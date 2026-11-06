#!/usr/bin/env python
"""Post-hoc check after the cross-method evaluation (report, "跨方法检验一" results): how much of each model's
whole-slide relative-L1 gain comes from predicting less total expression. Per section and model: median over genes of
the predicted / observed total over the training spot discs, and whole-slide relative L1 at 8/16/32 um after rescaling
each gene so that total matches the observed spot counts (the scale rule pre-registered for FineST)."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import phase1_aggregate as pg  # noqa: E402
import phase1_interp_sensitivity as pis  # noqa: E402
import phase1_rescale as pr  # noqa: E402
from crossmethod_eval import MODELS, coarse  # noqa: E402

D = Path("/data/datasets/10Xgenomics")
SECTIONS = {"colon": ("xenium_colon_nondiseased", "formal_colon"), "breast_rep1": ("xenium_breast_sample1", "formal_breast_s1"),
            "breast_rep2": ("xenium_breast_sample1_rep2", "formal_breast_s1_rep2")}
rows = []
for name, (d, f) in SECTIONS.items():
    s = pr.Section(name, D / d, HERE.parent / "results/phase0" / f)
    keep = [k for k in range(len(s.genes)) if s.truth[s.tissue, k].sum() > 0]
    tis = {1: s.tissue}
    for ff in (2, 4):
        tis[ff] = pg.coarsen(s.tissue[:, None].astype(np.float32), s.shape, ff)[0].ravel() > ff * ff / 2
    tt = {ff: coarse(s.truth, s, ff) for ff in (1, 2, 4)}
    obs = s.Y.sum(0)
    maps = {"istar": s.istar} | {m: pg.istar_maps(D / d / p, s.genes, s.shape) for m, p in MODELS.items() if (D / d / p / "cnts-super").exists()}
    for m, v in maps.items():
        disc = np.asarray(s.S @ v).sum(0)
        c = obs / np.maximum(disc, 1e-12)
        rec = {"section": name, "model": m, "disc_total_ratio": float(np.median(disc[keep] / np.maximum(obs[keep], 1e-12))),
               "tissue_total_ratio": float(np.median(v[s.tissue][:, keep].sum(0) / s.truth[s.tissue][:, keep].sum(0)))}
        vs = v * c[None, :].astype(np.float32)
        for ff in (1, 2, 4):
            rec[f"scaled_whole_{8 * ff}um"] = float(np.median(pis.rel_l1(coarse(vs, s, ff), tt[ff], tis[ff], keep)))
        rows.append(rec)
        print(rec, flush=True)
    del s, maps
out = pd.DataFrame(rows)
out.to_csv(HERE.parent / "results/phase1/crossmethod/mass_check.csv", index=False)
print(out.round(3).to_string(index=False))
