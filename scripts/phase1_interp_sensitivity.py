#!/usr/bin/env python
"""Sensitivity of the image-free baseline (reviewer request; report, "插值宽度敏感性与 spot 内 / gap 拆分"):
whole-slide relative L1 (gene median over genes with truth on the slide) of iStar and of Gaussian spot interpolation
with sigma = 10, 15, 25, 50 (the pre-registered baseline), 75 and 100 um, at 8/16/32 um; and at 8 um split into superpixels
inside a training spot disc versus in the gaps between spots."""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import phase0_smoke as ps  # noqa: E402
import phase1_aggregate as pg  # noqa: E402
import phase1_rescale as pr  # noqa: E402

SIGMAS = (10, 15, 25, 50, 75, 100)


def interp(prefix, genes, shape, tissue, sigma):
    """pg.interp_maps with a free kernel width."""
    spots = pd.read_csv(prefix / "spots.csv")[["x_um", "y_um"]].to_numpy()
    dens = pd.read_csv(prefix / "cnts.tsv", sep="\t", index_col=0)[genes].to_numpy(np.float64) / (np.pi * ps.SPOT_RADIUS ** 2)
    idx = np.flatnonzero(tissue)
    rr, cc = np.divmod(idx, shape[1])
    centers = np.c_[(cc + 0.5) * pg.SUPER_UM, (rr + 0.5) * pg.SUPER_UM]
    D = cKDTree(centers).sparse_distance_matrix(cKDTree(spots), 3 * sigma, output_type="coo_matrix")
    W = sp.csr_matrix((np.exp(-D.data ** 2 / (2 * sigma ** 2)), (D.row, D.col)), shape=(len(idx), len(spots)))
    out = np.zeros((shape[0] * shape[1], len(genes)), np.float32)
    out[idx] = (W @ dens) / np.maximum(np.asarray(W.sum(1)).ravel(), 1e-12)[:, None] * pg.SUPER_UM ** 2
    return out


def rel_l1(pred, truth, mask, keep):
    p, t = np.nan_to_num(pred[mask][:, keep]).astype(np.float64), truth[mask][:, keep].astype(np.float64)
    return np.abs(p - t).sum(0) / np.maximum(t.sum(0), 1e-12)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--section", action="append", required=True, help="name=data_dir=formal_dir")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    rows = []
    for name, data, formal in (x.split("=") for x in args.section):
        s = pr.Section(name, Path(data), Path(formal))
        maps = {"istar": s.istar, **{f"interp_{g}": interp(Path(data) / "istar", s.genes, s.shape, s.tissue, g)
                                     for g in SIGMAS}}
        keep = [k for k in range(len(s.genes)) if s.truth[s.tissue, k].sum() > 0]
        inside, gap = s.tissue & (s.owner >= 0), s.tissue & (s.owner < 0)
        for m, v in maps.items():
            rec = {"section": name, "model": m, "gap_area_frac": float(gap.sum() / s.tissue.sum())}
            rec["inside_8um"] = float(np.median(rel_l1(v, s.truth, inside, keep)))
            rec["gap_8um"] = float(np.median(rel_l1(v, s.truth, gap, keep)))
            for res in (8, 16, 32):
                f = res // 8
                if f == 1:
                    vv, tt, tis = v, s.truth, s.tissue
                else:
                    vv, _ = pg.coarsen(np.nan_to_num(v), s.shape, f)
                    tt, _ = pg.coarsen(s.truth, s.shape, f)
                    tis = pg.coarsen(s.tissue[:, None].astype(np.float32), s.shape, f)[0].ravel() > f * f / 2
                rec[f"whole_{res}um"] = float(np.median(rel_l1(vv, tt, tis, keep)))
            rows.append(rec)
            print(rec, flush=True)
        del s, maps
    out = pd.DataFrame(rows)
    out.to_csv(args.out / "interp_sensitivity.csv", index=False)
    pd.set_option("display.width", 200)
    print(out.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
