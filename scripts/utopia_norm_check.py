#!/usr/bin/env python
"""Replay UTOPIA inference on one run dir (FDP / R at FDR 0.1): the authors' running-max calibration normalisation vs.
the final max. Run from utopia/ with PYTHONPATH=. ; argument: the run dir."""
import sys, json, numpy as np
from UTOPIA.inference import read_data as rd
from UTOPIA.inference.conformal import get_adj_pvals
from UTOPIA.inference.fdr import get_fdp_single_fdr
from UTOPIA.utils.sliding_window import sliding_window
run = sys.argv[1]; scales = [1, 2, 4]; rois = [0, 1]; K = 15
main = rd.load_main_data(run + "/", K, scales, rois)
gd = rd.load_gene_data(run + "/", rois, main)
groups = json.load(open(run + "/targets_to_infer.json"))["gene_groups"][0]
for grp in groups["groups"]:
    genes = grp["genes"]; name = grp.get("name", genes[0]); null = groups["null_number"]
    cal = rd.load_gene_calib_data(main, gd, genes, rois, scales)
    test = rd.load_gene_test_data(main, gd, cal, genes, scales)
    out = []
    for s in scales:
        idx = np.array([gd['gene_to_idx'][g] for g in genes]); w = np.array([gd['gene_thresholds'][g][1] for g in genes])
        per = []
        for r in rois:
            m = main['ROI']['reserve_index_images'][s][r]
            t = sliding_window(np.sum(gd['calib_true_3d_images'][1][r][..., idx], -1), window_shape=(s, s), stride=(s, s), method='sum')
            p = sliding_window(rd.weight_sum(gd['calib_pred_3d_images'][1][r][..., idx], w), window_shape=(s, s), stride=(s, s), method='sum')
            per.append((t[m], p[m], m, r))
        nf = max(1, *[np.percentile(t, 99.99) for t, *_ in per])
        y = np.concatenate([t / nf for t, *_ in per]); yh = np.concatenate([p / nf for _, p, *_ in per])
        res = {}
        for lab, (cy, cyh) in {"orig": (cal['calib_y'][s], cal['calib_yhat'][s]), "fixed": (y, yh)}.items():
            pv = np.ones(test['total_pred_image'][s].shape)
            pv[test['test_mask'][s]] = get_adj_pvals(cyh, cy, test['test_yhat'][s], cal['he_clusters'][s], test['he_clusters'][s], null, range(K))
            fdp, R = get_fdp_single_fdr(pv, test['total_true_image'][s], test['fdr_mask'][s], null, 0.1)
            res[lab] = f"{fdp:.2f}/{R}"
        p0, p1 = [np.percentile(t, 99.99) for t, *_ in per]
        out.append(f"{8*s}um pct99.99 roi0 {p0:.0f} roi1 {p1:.0f} | orig {res['orig']} fixed {res['fixed']}")
    print(f"{name:16s}", " || ".join(out), flush=True)
