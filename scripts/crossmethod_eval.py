#!/usr/bin/env python
"""Evaluate the cross-method checks (report, "跨方法检验一 / 二"): iStar, scstGCN (HIPT, DINOv3, Phikon-v2) and FineST against
Gaussian interpolation (sigma 25 and 50 um) with the evaluation code used for iStar. Per section: whole-slide relative
L1 (gene median) at 8/16/32 um and inside spots / in gaps at 8 um, with a gene-bootstrap CI for the improvement over
sigma = 25 um interpolation; per-gene Pearson at 8 um; per test ROI the gene-median 8 um error ratio to interpolation
(sigma 50, as in Fig. 3) and the signed relative bias; in the colon muscle ROIs the predicted / true total."""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import phase1_aggregate as pg  # noqa: E402
import phase1_interp_sensitivity as pis  # noqa: E402
import phase1_rescale as pr  # noqa: E402

MODELS = {"scstgcn_hipt": "istar_scstgcn_hipt", "scstgcn_dinov3": "istar_scstgcn_dinov3",
          "scstgcn_phikon": "istar_scstgcn_phikon", "finest": "istar_finest",
          "finest_s1": "istar_finest_s1", "finest_s2": "istar_finest_s2"}  # E4 seeds; skipped if absent
MUSCLE = ("test_boundary", "test_homogeneous")
B = 2000


def coarse(v, s, f):
    return v if f == 1 else pg.coarsen(np.nan_to_num(v), s.shape, f)[0]


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--section", action="append", required=True, help="name=data_dir=formal_dir")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(0)
    whole, rois = [], []
    for name, data, formal in (x.split("=") for x in args.section):
        data = Path(data)
        s = pr.Section(name, data, Path(formal))
        maps = {"istar": s.istar}
        for m, d in MODELS.items():
            if (data / d / "cnts-super" / f"{s.genes[-1]}.pickle").exists():
                maps[m] = pg.istar_maps(data / d, s.genes, s.shape)
        maps["interp_25"] = pis.interp(data / "istar", s.genes, s.shape, s.tissue, 25)
        maps["interp_50"] = s.interp
        keep = [k for k in range(len(s.genes)) if s.truth[s.tissue, k].sum() > 0]
        inside, gap = s.tissue & (s.owner >= 0), s.tissue & (s.owner < 0)
        tis = {1: s.tissue}
        for f in (2, 4):
            tis[f] = pg.coarsen(s.tissue[:, None].astype(np.float32), s.shape, f)[0].ravel() > f * f / 2
        tt = {f: coarse(s.truth, s, f) for f in (1, 2, 4)}
        per_gene = {}
        for m, v in maps.items():
            rec = {"section": name, "model": m}
            for f in (1, 2, 4):
                g = pis.rel_l1(coarse(v, s, f), tt[f], tis[f], keep)
                rec[f"whole_{8 * f}um"] = float(np.median(g))
                if f == 1:
                    per_gene[m] = g
            rec["inside_8um"] = float(np.median(pis.rel_l1(v, s.truth, inside, keep)))
            rec["gap_8um"] = float(np.median(pis.rel_l1(v, s.truth, gap, keep)))
            p, t = np.nan_to_num(v[s.tissue][:, keep]).astype(np.float64), s.truth[s.tissue][:, keep].astype(np.float64)
            p -= p.mean(0)
            t -= t.mean(0)
            r = (p * t).sum(0) / np.sqrt(np.maximum((p * p).sum(0) * (t * t).sum(0), 1e-24))
            rec["pearson_8um"] = float(np.median(r))
            del p, t
            whole.append(rec)
        ref = per_gene["interp_25"]
        n = len(ref)
        boot = rng.integers(0, n, (B, n))
        for rec in whole[-len(maps):]:
            g = per_gene[rec["model"]]
            rec["gain_vs_interp25_8um"] = float(1 - np.median(g) / np.median(ref))
            bs = 1 - np.median(g[boot], 1) / np.median(ref[boot], 1)
            rec["gain_lo"], rec["gain_hi"] = (float(x) for x in np.quantile(bs, [0.025, 0.975]))
        # test ROIs
        t = pd.DataFrame(s.roi_rows({m: v for m, v in maps.items() if m != "interp_25"}, "test"))
        t = t[t.res_um == 8]
        k = [s.genes.index(g) for g in s.dense]
        for r in s.rois[s.rois.role == "test"].itertuples():
            r0, c0 = int(r.y0 / pg.SUPER_UM), int(r.x0 / pg.SUPER_UM)
            idx = ((np.arange(r0, r0 + pr.NB8)[:, None]) * s.shape[1] + np.arange(c0, c0 + pr.NB8)[None, :]).ravel()
            true_tot = s.truth[idx][:, k].sum(0)
            g = t[t.roi == r.roi]
            for m, v in maps.items():
                if m == "interp_25":
                    continue
                pred_tot = np.nansum(v[idx][:, k], 0)
                ok = true_tot > 0
                rois.append({"section": name, "roi": r.roi, "model": m,
                             "ratio_to_interp50": float((g[m] / g.interp_50).median()),
                             "rel_l1": float(g[m].median()),
                             "signed_bias": float(np.median((pred_tot[ok] - true_tot[ok]) / true_tot[ok])),
                             "total_ratio": float(np.median(pred_tot / np.maximum(true_tot, 1)))})
        print(pd.DataFrame(whole[-len(maps):]).round(3).to_string(index=False), flush=True)
        del s, maps, per_gene, tt
    W, R = pd.DataFrame(whole), pd.DataFrame(rois)
    W.to_csv(args.out / "whole_slide.csv", index=False)
    R.to_csv(args.out / "test_rois.csv", index=False)
    pd.set_option("display.width", 240)
    print(W.round(3).to_string(index=False))
    print(R.pivot_table(index=["section", "roi"], columns="model", values="ratio_to_interp50").round(2).to_string())
    print(R[R.roi.isin(MUSCLE)].pivot_table(index=["section", "roi"], columns="model",
                                            values=["total_ratio", "signed_bias"]).round(2).to_string())


if __name__ == "__main__":
    main()
