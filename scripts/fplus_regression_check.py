#!/usr/bin/env python
"""R4 post hoc diagnostic: for the gene x ROI x resolution cases where the reference already satisfies the calibrated
constraints but the F+ rerun gave a different alternative (|d rel_l1| > 1e-6), re-solve the +upper+TV LP with the
calibrated constraints (F) and with the F+ slack, and compare optimal objective values. Equal optima mean the LP has
several optimal vertices and the 1e-9 slack only changed which one HiGHS returned.
Output: results/phase0/fplus_regression_check.csv."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import phase0_formal as pf  # noqa: E402
import phase0_smoke as ps  # noqa: E402

D0, R0 = Path("/data/datasets/10Xgenomics"), HERE.parent / "results" / "phase0"
DATA = {"breast_s1_rep2": "xenium_breast_sample1_rep2", "colon": "xenium_colon_nondiseased",
        "mouse_rep2": "xenium_mouse_brain_rep2", "mouse_rep3": "xenium_mouse_brain_rep3"}
CASES = [("breast_s1_rep2", "test_high_density", 8, "CCND1"), ("breast_s1_rep2", "test_heterogeneous", 32, "TCF7"),
         ("breast_s1_rep2", "test_heterogeneous", 8, "ERBB2"), ("colon", "test_heterogeneous", 8, "CA2"),
         ("mouse_rep2", "test_boundary", 8, "Id2"), ("mouse_rep3", "test_boundary", 32, "Rasl10a")]

rows = []
for sec in dict.fromkeys(c[0] for c in CASES):
    genes, gene_all, x, y, _ = ps.load_transcripts(D0 / DATA[sec] / "outs")
    G = len(genes)
    rois = pd.read_csv(R0 / f"formal_{sec}" / "rois.csv")
    panel = pd.read_csv(R0 / f"formal_{sec}" / "genes.csv")
    crops = {r.roi: ps.crop(gene_all, x, y, (r.x0, r.y0)) for r in rois.itertuples()}
    cal_ids = rois.roi[rois.role == "calibration"].tolist()
    centers = ps.spot_centers(ps.ROI_SIZE, (0.0, 0.0))
    lab = ps.spot_raster(centers, ps.ROI_SIZE)
    m = len(centers)
    spot_frac = float((lab >= 0).mean())
    ops = {res: ps.aggregation_operator(lab, res, m) for res in ps.RESOLUTIONS}
    cal_Y = [ps.spot_counts(*crops[r], lab, m, G) for r in cal_ids]
    for _, roi, res, gene in [c for c in CASES if c[0] == sec]:
        c = int(panel.code[panel.gene == gene].iloc[0])
        _, D = ps.grid_edges(ps.ROI_SIZE // res)
        kappa, upper, rho = pf.pooled_calibration([ps.superpixel_maps(*crops[r], res, G) for r in cal_ids], cal_Y,
                                                  ops[res], D, [c])
        A = ops[res]
        cover = np.asarray(A.sum(axis=0)).ravel()
        measured = cover > 0
        g = ps.superpixel_maps(*crops[roi], res, G)[c]
        yv = ps.spot_counts(*crops[roi], lab, m, G)[c]
        eps, tau = kappa[c] * np.sqrt(yv + 1), rho[c] * yv.sum() / spot_frac
        s = ps.push_signs(A, g, measured)
        gt_err = np.abs(A @ g - yv)
        r_f, _ = ps.solve_alternative(A, yv, eps, g, D, s, cover, upper[c], tau, 3)
        r_p, _ = ps.solve_alternative(A, yv, np.maximum(eps, gt_err) * (1 + 1e-9) + 1e-12, g, D, s, cover,
                                      max(upper[c], float(g.max())) * (1 + 1e-9),
                                      max(tau, float(np.abs(D @ g).sum())) * (1 + 1e-9), 3)
        rel = lambda z: np.abs(z[:g.size] - g).sum() / g.sum()  # noqa: E731
        rows.append({"section": sec, "roi": roi, "res_um": res, "gene": gene, "status_F": r_f.status,
                     "status_Fplus": r_p.status, "obj_F": -r_f.fun, "obj_Fplus": -r_p.fun,
                     "obj_rel_diff": abs(r_p.fun - r_f.fun) / max(abs(r_f.fun), 1e-12),
                     "rel_l1_F": rel(r_f.x), "rel_l1_Fplus": rel(r_p.x)})
        print(rows[-1], flush=True)
    del gene_all, x, y, crops

out = pd.DataFrame(rows)
out.to_csv(R0 / "fplus_regression_check.csv", index=False)
pd.set_option("display.width", 200)
print(out.to_string(index=False))
