#!/usr/bin/env python
"""R6 (report, "R6：XFuse 在 Table 3 的同口径指标"): XFuse's Table 3 metrics on its own support, with the definitions of
crossmethod_eval.py (whole-slide 8 um relative L1 and Pearson, gene medians) and crossmethod_mass_check.py (spot total,
matched relative L1 after rescaling each gene to the observed training-spot total). Support: tissue superpixels where
XFuse predicts, and spots whose whole disc it predicts. iStar and sigma = 25 um interpolation are scored on the same
support for comparison. Output: results/phase1/crossmethod/xfuse_same_basis.csv."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import phase1_interp_sensitivity as pis  # noqa: E402
import phase1_rescale as pr  # noqa: E402
from e2_xfuse import xfuse_maps  # noqa: E402

D, R0 = Path("/data/datasets/10Xgenomics"), HERE.parent / "results"
SECTIONS = {"breast_rep1": ("xenium_breast_sample1", "formal_breast_s1"),
            "breast_rep2": ("xenium_breast_sample1_rep2", "formal_breast_s1_rep2"),
            "colon": ("xenium_colon_nondiseased", "formal_colon")}


def pearson(v, t):
    v, t = v.astype(np.float64) - v.mean(0), t.astype(np.float64) - t.mean(0)
    return (v * t).sum(0) / np.sqrt(np.maximum((v * v).sum(0) * (t * t).sum(0), 1e-24))


rows = []
for name, (d, f) in SECTIONS.items():
    s = pr.Section(name, D / d, R0 / "phase0" / f)
    xf = xfuse_maps(D / d / "xfuse", s.genes, s.shape)
    have = [k for k in range(len(s.genes)) if np.isfinite(xf[:, k]).any()]  # XFuse filters a few genes (colon RPS4Y1)
    fin = np.isfinite(xf[:, have]).all(1)
    sup = s.tissue & fin
    sup_sp = np.asarray(s.S @ (~fin).astype(np.float64)).ravel() == 0
    keep = [k for k in have if s.truth[sup, k].sum() > 0]
    obs = s.Y[sup_sp].sum(0)
    maps = {"xfuse": xf, "istar": s.istar, "interp_25": pis.interp(D / d / "istar", s.genes, s.shape, s.tissue, 25)}
    for m, v in maps.items():
        v = np.nan_to_num(v)
        disc = np.asarray(s.S[sup_sp] @ v).sum(0)
        c = obs / np.maximum(disc, 1e-12)
        rec = {"section": name, "model": m, "n_genes": len(keep), "support_frac": float(sup.sum() / s.tissue.sum()),
               "spot_frac": float(sup_sp.mean()),
               "raw_8um": float(np.median(pis.rel_l1(v, s.truth, sup, keep))),
               "matched_8um": float(np.median(pis.rel_l1(v * c[None, :].astype(np.float32), s.truth, sup, keep))),
               "spot_total": float(np.median(disc[keep] / np.maximum(obs[keep], 1e-12))),
               "pearson_8um": float(np.median(pearson(v[sup][:, keep], s.truth[sup][:, keep])))}
        rows.append(rec)
        print(rec, flush=True)
    del s, xf, maps
out = pd.DataFrame(rows)
out.to_csv(R0 / "phase1/crossmethod/xfuse_same_basis.csv", index=False)
pd.set_option("display.width", 200)
print(out.round(3).to_string(index=False))
