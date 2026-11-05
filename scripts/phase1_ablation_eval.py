#!/usr/bin/env python
"""Evaluate the loss x output-layer ablation of iStar on Colon (scripts/istar_impute_ablation.py): per test ROI,
the gene-median 8 um error ratio to interpolation; the floor in the two muscle ROIs (predicted total / true total of
the dense genes there); and the whole-slide relative L1 (gene median, all tissue superpixels)."""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import phase1_aggregate as pg  # noqa: E402
import phase1_rescale as pr  # noqa: E402

CELLS = ("mse_elu", "mse_exp", "poisson_elu", "poisson_exp")
MUSCLE = ("test_boundary", "test_homogeneous")


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data", type=Path, default=Path("/data/datasets/10Xgenomics/xenium_colon_nondiseased"))
    ap.add_argument("--formal", type=Path, default=HERE.parent / "results/phase0/formal_colon")
    ap.add_argument("--out", type=Path, default=HERE.parent / "results/phase1/istar_ablation")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    s = pr.Section("colon", args.data, args.formal)
    maps = {c: pg.istar_maps(args.data / f"istar_abl_{c}", s.genes, s.shape) for c in CELLS}
    maps |= {"istar_released": s.istar, "interp": s.interp}
    t = pd.DataFrame(s.roi_rows(maps, "test"))
    t = t[t.res_um == 8]
    rows = []
    k = [s.genes.index(g) for g in s.dense]
    for name, m in maps.items():
        rec = {"model": name}
        for roi, g in t.groupby("roi"):
            rec[f"ratio_{roi}"] = float((g[name] / g.interp).median())
        tot_pred = tot_true = 0.0
        for r in s.rois[s.rois.roi.isin(MUSCLE)].itertuples():
            r0, c0 = int(r.y0 / pg.SUPER_UM), int(r.x0 / pg.SUPER_UM)
            idx = ((np.arange(r0, r0 + pr.NB8)[:, None]) * s.shape[1] + np.arange(c0, c0 + pr.NB8)[None, :]).ravel()
            tot_pred += np.nansum(m[idx][:, k], 0)
            tot_true += s.truth[idx][:, k].sum(0)
        rec["muscle_total_ratio_median"] = float(np.median(tot_pred / np.maximum(tot_true, 1)))
        keep = [j for j in range(len(s.genes)) if s.truth[s.tissue, j].sum() > 0]
        rl1 = [np.abs(np.nan_to_num(m[s.tissue, j]) - s.truth[s.tissue, j]).sum() / s.truth[s.tissue, j].sum() for j in keep]
        rec["whole_rel_l1_median"] = float(np.median(rl1))
        rows.append(rec)
    out = pd.DataFrame(rows)
    out.to_csv(args.out / "ablation_summary.csv", index=False)
    pd.set_option("display.width", 220)
    print(out.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
