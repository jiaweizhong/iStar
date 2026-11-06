#!/usr/bin/env python
"""Per-cluster FDP of UTOPIA's released design (reviewer request; report, "UTOPIA 逐聚类 FDP"): UTOPIA runs BH within
each histology cluster, and its guarantee is per cluster, so record R_c and V_c for every target, resolution and
cluster of one run directory, alongside the pooled values its diagnostic reports. Run from utopia/ with PYTHONPATH=."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from UTOPIA.inference import read_data as rd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from utopia_mechanism_check import K, Q, ROIS, SCALES, pvals  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("run")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    main_d = rd.load_main_data(args.run + "/", K, SCALES, ROIS)
    gd = rd.load_gene_data(args.run + "/", ROIS, main_d)
    spec = json.load(open(args.run + "/targets_to_infer.json"))["gene_groups"][0]
    null = spec["null_number"]
    rows = []
    for grp in spec["groups"]:
        cal = rd.load_gene_calib_data(main_d, gd, grp["genes"], ROIS, SCALES)
        test = rd.load_gene_test_data(main_d, gd, cal, grp["genes"], SCALES)
        for s in SCALES:
            ty, tyh, tcl = test["test_y"][s], test["test_yhat"][s], test["he_clusters"][s]
            _, adj = pvals(cal["calib_y"][s], cal["calib_yhat"][s], cal["he_clusters"][s], tyh, tcl, null)
            sel, nul = adj <= Q, ty <= null
            for c in range(K):
                k = tcl == c
                rows.append({"target": grp.get("name", grp["genes"][0]), "res_um": 8 * s, "cluster": c,
                             "m": int(k.sum()), "R": int((sel & k).sum()), "V": int((sel & k & nul).sum())})
    pd.DataFrame(rows).to_csv(args.out, index=False)


if __name__ == "__main__":
    main()
