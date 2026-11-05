#!/usr/bin/env python
"""Re-score iStar with the paper's own metrics (pre-registered in the report, "用原文指标复评"): per-gene min-max
scaled RMSE and SSIM over the whole tissue, next to rel_L1, for iStar, interpolation and the split-half floor."""
import argparse
import json
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from skimage.metrics import structural_similarity

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import istar_audit as ia  # noqa: E402
import phase0_smoke as ps  # noqa: E402
import phase1_aggregate as pg  # noqa: E402

N_BOOT = 2000


def scores(pred, truth, tissue, shape):
    """Paper metrics on min-max scaled images (tissue only, zero outside) plus rel_L1 on raw counts."""
    def scale(v):
        v = np.where(tissue, np.maximum(v, 0), 0.0)
        lo, hi = v[tissue].min(), v[tissue].max()
        return np.where(tissue, (v - lo) / max(hi - lo, 1e-12), 0.0)
    a, b = scale(pred), scale(truth)
    return {"rmse": float(np.sqrt(np.mean((a[tissue] - b[tissue]) ** 2))),
            "ssim": float(structural_similarity(a.reshape(shape), b.reshape(shape), data_range=1.0)),
            "rel_l1": float(np.abs(pred - truth)[tissue].sum() / max(truth[tissue].sum(), 1e-12))}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--model", action="append", default=[], help="name=prefix of another method's cnts-super")
    args = ap.parse_args()
    models = dict(m.split("=") for m in args.model)
    args.out.mkdir(parents=True, exist_ok=True)
    prefix = args.data / "istar"
    names = (prefix / "gene-names.txt").read_text().split()
    with open(prefix / "cnts-super" / f"{names[0]}.pickle", "rb") as f:
        shape8 = pickle.load(f).shape
    genes, maps = pg.whole_slide_maps(args.data, shape8)
    tissue8 = ia.tissue_mask_superpixels(args.data, shape8).ravel()
    maps["istar"] = pg.istar_maps(prefix, genes, shape8)
    maps["interp"] = pg.interp_maps(prefix, genes, shape8, tissue8)
    excluded8 = np.zeros_like(tissue8)
    support = {}  # every model is scored on the common support: genes each kept, superpixels each predicted
    for name, pre in models.items():
        have = {g for g in genes if (Path(pre) / "cnts-super" / f"{g}.pickle").exists()}
        with open(Path(pre) / "cnts-super" / f"{min(have)}.pickle", "rb") as f:
            predicted = np.isfinite(pickle.load(f)).ravel()
        support[name] = {"genes_missing": sorted(set(genes) - have),
                         "tissue_superpixels_without_prediction": int((tissue8 & ~predicted).sum())}
        excluded8 |= tissue8 & ~predicted
        tissue8 = tissue8 & predicted
        maps[name] = pg.istar_maps(Path(pre), [g if g in have else min(have) for g in genes], shape8)
    missing = {g for v in support.values() for g in v["genes_missing"]}
    keep = [k for k, g in enumerate(genes) if maps["truth"][tissue8, k].sum() > 0 and g not in missing]
    print(f"{tissue8.sum()} tissue superpixels, {len(keep)} genes", flush=True)

    rows = []
    for res in (8, 16, 32):
        f = int(res / pg.SUPER_UM)
        if f == 1:
            mm, shape, tissue = maps, shape8, tissue8
        else:
            mm = {k: pg.coarsen(v, shape8, f)[0] for k, v in maps.items()}
            shape = pg.coarsen(maps["truth"][:, :1], shape8, f)[1]
            tissue = pg.coarsen(tissue8[:, None].astype(np.float32), shape8, f)[0].ravel() > f * f / 2
            tissue &= pg.coarsen(excluded8[:, None].astype(np.float32), shape8, f)[0].ravel() == 0
        for k in keep:
            pairs = {"istar": ("istar", "truth"), "interp": ("interp", "truth"), "floor": ("h1", "h2"),
                     **{name: (name, "truth") for name in models}}
            for label, (p, t) in pairs.items():
                rows.append({"res_um": res, "gene": genes[k], "comparison": label,
                             **scores(mm[p][:, k].astype(np.float64), mm[t][:, k].astype(np.float64), tissue, shape)})
        print(f"res {res} done", flush=True)
    out = pd.DataFrame(rows)
    out.to_csv(args.out / "paper_metric_by_gene.csv", index=False)

    rng = np.random.default_rng(ps.SEED)
    summ, verdict = [], {}
    for res in (8, 16, 32):
        w = out[out.res_um == res].pivot(index="gene", columns="comparison")
        idx = rng.integers(0, len(w), (N_BOOT, len(w)))
        sig = {}
        for m in ("rmse", "ssim", "rel_l1"):
            for c in ("istar", "interp", "floor", *models):
                summ.append({"res_um": res, "metric": m, "comparison": c, "median": w[(m, c)].median(), "mean": w[(m, c)].mean()})
            for name in models:
                for ref in ("interp", "istar"):
                    e = (w[(m, name)] - w[(m, ref)]).to_numpy()
                    elo, ehi = np.percentile(e[idx].mean(1), [2.5, 97.5])
                    summ.append({"res_um": res, "metric": m, "comparison": f"{name}_minus_{ref}", "mean": e.mean(),
                                 "ci_lo": elo, "ci_hi": ehi,
                                 f"frac_genes_{name}_better": ((e < 0) if m != "ssim" else (e > 0)).mean()})
            d = (w[(m, "istar")] - w[(m, "interp")]).to_numpy()
            lo, hi = np.percentile(d[idx].mean(1), [2.5, 97.5])
            better = (d < 0) if m != "ssim" else (d > 0)
            summ.append({"res_um": res, "metric": m, "comparison": "istar_minus_interp", "mean": d.mean(),
                         "ci_lo": lo, "ci_hi": hi, "frac_genes_istar_better": better.mean()})
            sig[m] = (hi < 0) if m != "ssim" else (lo > 0)
        verdict[f"{res}um"] = {"paper_metric_istar_better": bool(sig["rmse"] or sig["ssim"]),
                               "rel_l1_istar_better": bool(sig["rel_l1"]),
                               "masked": bool((sig["rmse"] or sig["ssim"]) and not sig["rel_l1"])}
    summ = pd.DataFrame(summ)
    summ.to_csv(args.out / "paper_metric_summary.csv", index=False)
    (args.out / "paper_metric_verdict.json").write_text(json.dumps({**verdict, "support": support}, indent=2))
    pd.set_option("display.width", 200)
    print(summ.round(4).to_string(index=False))
    print(json.dumps(verdict, indent=2))


if __name__ == "__main__":
    main()
