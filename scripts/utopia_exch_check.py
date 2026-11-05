#!/usr/bin/env python
"""Where UTOPIA's FDP inflation comes from (one run dir; FDR 0.1): (a) the authors' calibration (cross-validated
predictions in the ROIs), (b) a random half of the test region used as calibration (exchangeable by construction),
and the predictions of null units (truth <= null) in the ROIs vs the test region. Run from utopia/ with PYTHONPATH=."""
import json
import sys

import numpy as np
from UTOPIA.inference import read_data as rd
from UTOPIA.inference.conformal import get_adj_pvals

SCALES, ROIS, K, Q = [1, 2, 4], [0, 1], 15, 0.1


def fdp(p, y, null):
    sel = p <= Q
    return (sel & (y <= null)).sum() / max(sel.sum(), 1), int(sel.sum())


run = sys.argv[1]
main = rd.load_main_data(run + "/", K, SCALES, ROIS)
gd = rd.load_gene_data(run + "/", ROIS, main)
spec = json.load(open(run + "/targets_to_infer.json"))["gene_groups"][0]
rng = np.random.default_rng(0)
for grp in spec["groups"]:
    genes, null = grp["genes"], spec["null_number"]
    cal = rd.load_gene_calib_data(main, gd, genes, ROIS, SCALES)
    test = rd.load_gene_test_data(main, gd, cal, genes, SCALES)
    out = []
    for s in SCALES:
        cy, cyh, ccl = cal["calib_y"][s], cal["calib_yhat"][s], cal["he_clusters"][s]
        ty, tyh, tcl = test["test_y"][s], test["test_yhat"][s], test["he_clusters"][s]
        a = fdp(get_adj_pvals(cyh, cy, tyh, ccl, tcl, null, range(K)), ty, null)
        half = rng.random(len(ty)) < 0.5
        b = fdp(get_adj_pvals(tyh[half], ty[half], tyh[~half], tcl[half], tcl[~half], null, range(K)), ty[~half], null)
        tail = lambda v: "/".join(f"{x:.3f}" for x in np.quantile(v, [0.99, 0.999]))  # noqa: E731  discoveries live here
        out.append(f"{8 * s}um ROI-calib {a[0]:.2f}/{a[1]} test-half-calib {b[0]:.2f}/{b[1]} | null share "
                   f"{(cy <= null).mean():.2f} vs {(ty <= null).mean():.2f}, null yhat q99/q99.9 ROI {tail(cyh[cy <= null])} "
                   f"test {tail(tyh[ty <= null])}")
    print(f"{grp.get('name', genes[0]):16s}", " || ".join(out), flush=True)
