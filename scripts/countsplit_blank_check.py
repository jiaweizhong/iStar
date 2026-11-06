#!/usr/bin/env python
"""Post-hoc check of E3 (report "E3 的审计"): the Breast Rep2 floor ROI used in E3 (test_boundary) lies mostly under the
blank part of the H&E image (report limitation 19: no H&E at y > 4150 um, 712 spots). Does slide-wide spot validation
still select iStar's configuration (MSE + ELU) when the blank-image spots are left out, and which cell is best on the
image-covered part of the slide and in the other test ROIs? Uses the 12 count-split models trained for E3; nothing is
retrained. Outputs: results/phase1/countsplit_rep2/blank_check.csv (one row per seed x cell)."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import countsplit_check as cc  # noqa: E402
import phase1_aggregate as pg  # noqa: E402
import phase1_rescale as pr  # noqa: E402

DATA = Path("/data/datasets/10Xgenomics/xenium_breast_sample1_rep2")
FORMAL = HERE.parent / "results/phase0/formal_breast_s1_rep2"
OUT = HERE.parent / "results/phase1/countsplit_rep2/blank_check.csv"
BLANK_Y_UM = 4150.0


def main():
    s = pr.Section(DATA.name, DATA, FORMAL)
    cnts_idx = pd.read_csv(DATA / "istar" / "cnts.tsv", sep="\t", index_col=0).index
    spots = pd.read_csv(DATA / "istar" / "spots.csv").set_index("spot").loc[cnts_idx]
    blank_spot = (spots.y_um > BLANK_Y_UM).to_numpy()
    rows_um = (np.arange(s.shape[0]) + 0.5) * pg.SUPER_UM
    covered_px = np.repeat(rows_um <= BLANK_Y_UM, s.shape[1]) & s.tissue
    keep = [j for j in range(len(s.genes)) if s.truth[covered_px, j].sum() > 0]
    print("blank spots", blank_spot.sum(), "of", len(spots), "; image-covered tissue superpixels", covered_px.sum())
    out = []
    for seed in cc.SEEDS:
        va = pd.read_csv(DATA / f"countsplit{seed}_val.tsv", sep="\t", index_col=0)
        Y = va.loc[cnts_idx, s.genes].to_numpy(np.float64)
        maps = {c: pg.istar_maps(DATA / f"istar_cs{seed}_{c}", s.genes, s.shape) for c in cc.CELLS}
        t = pd.DataFrame(s.roi_rows({**{c: 2 * m for c, m in maps.items()}, "interp": s.interp}, "test"))
        t = t[t.res_um == 8]
        for c, m in maps.items():
            mu = np.asarray(s.S @ m, dtype=np.float64)
            dev, se = cc.deviance(Y, mu), ((Y - mu) ** 2).sum(1)
            full = 2 * m
            rl1 = [np.abs(full[covered_px, j] - s.truth[covered_px, j]).sum() / s.truth[covered_px, j].sum()
                   for j in keep]
            rec = {"seed": seed, "cell": c, "dev_all": dev.sum(), "dev_covered": dev[~blank_spot].sum(),
                   "mse_all": se.sum(), "mse_covered": se[~blank_spot].sum(),
                   "rel_l1_covered": float(np.median(rl1))}
            for roi in t.roi.unique():
                g = t[t.roi == roi]
                rec[f"ratio_{roi}"] = float((g[c] / g.interp).median())
            out.append(rec)
        del maps
    R = pd.DataFrame(out)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    R.to_csv(OUT, index=False)
    pd.set_option("display.width", 250)
    print(R.round(4).to_string(index=False))
    for seed, g in R.groupby("seed"):
        g = g.set_index("cell")
        print(f"seed {seed}: selected by dev_all={g.dev_all.idxmin()} dev_covered={g.dev_covered.idxmin()} "
              f"mse_all={g.mse_all.idxmin()} mse_covered={g.mse_covered.idxmin()} | "
              f"best rel_l1_covered={g.rel_l1_covered.idxmin()}")


if __name__ == "__main__":
    main()
