#!/usr/bin/env python
"""E2 for XFuse (report, "E2-X"): the spot-visible share v = V / T of XFuse's 8 um error, as in
scripts/phase1_visible_error.py, but only where XFuse predicts. XFuse drops spots under blank H&E (Breast Rep2, report
limitation 19) and filters a few genes (Colon RPS4Y1), so every region is intersected with XFuse's support: tissue
superpixels with a finite prediction, and spots whose whole disc has one. iStar and the sigma = 25 um interpolation are
scored on the same support and genes for reference; xfuse_scaled (per-gene rescaling to the training-spot totals) is
descriptive. R2 (review): also the aggregate share A / T, A = sum_i |S_i (p - g)|.
Output: results/phase1/visible_error/xfuse_visible_error.csv (+ per-gene .csv.gz)."""
import argparse
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import phase1_aggregate as pg  # noqa: E402
import phase1_interp_sensitivity as pis  # noqa: E402
import phase1_rescale as pr  # noqa: E402
from phase1_visible_error import B, FLOOR, parts  # noqa: E402


def xfuse_maps(prefix, genes, shape):
    out = np.full((shape[0] * shape[1], len(genes)), np.nan, np.float32)
    for k, g in enumerate(genes):
        f = prefix / "cnts-super" / f"{g}.pickle"
        if f.exists():
            with open(f, "rb") as fh:
                out[:, k] = pickle.load(fh).ravel()
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--section", action="append", required=True, help="name=data_dir=formal_dir")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    rng = np.random.default_rng(0)
    rows, genes_rows = [], []
    for name, data, formal in (x.split("=") for x in args.section):
        data = Path(data)
        s = pr.Section(name, data, Path(formal))
        s.h1 = s.h2 = s.interp = None
        spots = pd.read_csv(data / "istar" / "spots.csv").set_index("spot").loc[
            pd.read_csv(data / "istar" / "cnts.tsv", sep="\t", index_col=0).index]
        xf = xfuse_maps(data / "xfuse", s.genes, s.shape)
        have = [k for k in range(len(s.genes)) if np.isfinite(xf[:, k]).any()]
        fin = np.isfinite(xf[:, have]).all(1)
        sup_px = s.tissue & fin
        sup_sp = np.asarray(s.S @ (~fin).astype(np.float64)).ravel() == 0
        keep = [k for k in have if s.truth[sup_px, k].sum() > 0]
        print(name, "genes", len(keep), "of", len(s.genes), "; support superpixels", sup_px.sum(), "of",
              s.tissue.sum(), "; spots", sup_sp.sum(), "of", sup_sp.size, flush=True)
        inside = s.owner >= 0
        regions = {"whole": (sup_sp, sup_px)}
        test = s.rois[s.rois.role == "test"]
        w = pr.NB8 * pg.SUPER_UM
        for kind, rset in (("floor", FLOOR.get(name, ())),
                           ("other_test", tuple(set(test.roi) - set(FLOOR.get(name, ()))))):
            sp_m, px_m = np.zeros(len(spots), bool), np.zeros(s.tissue.size, bool)
            for r in test[test.roi.isin(rset)].itertuples():
                sp_m |= spots.x_um.between(r.x0, r.x0 + w).to_numpy() & spots.y_um.between(r.y0, r.y0 + w).to_numpy()
                r0, c0 = int(r.y0 / pg.SUPER_UM), int(r.x0 / pg.SUPER_UM)
                idx = ((np.arange(r0, r0 + pr.NB8)[:, None]) * s.shape[1] + np.arange(c0, c0 + pr.NB8)[None, :]).ravel()
                px_m[idx] = True
            # a region enters only if XFuse predicts at least half of its spots
            if sp_m.any() and (sp_m & sup_sp).sum() >= 0.5 * sp_m.sum():
                regions[kind] = (sp_m & sup_sp, px_m & sup_px)
        loaders = {"xfuse": lambda: xf,
                   "xfuse_scaled": lambda: xfuse_maps(data / "xfuse_scaled", s.genes, s.shape),
                   "istar": lambda: s.istar,
                   "interp_25": lambda: pis.interp(data / "istar", s.genes, s.shape, s.tissue, 25)}
        res0 = parts(s.truth, s, regions, inside, keep)
        boot = rng.integers(0, len(keep), (B, len(keep)))
        for m, load in loaders.items():
            if m == "xfuse_scaled" and not (data / "xfuse_scaled" / "cnts-super").exists():
                continue
            res = parts(load(), s, regions, inside, keep)
            for reg, (sp_m, px_m) in regions.items():
                T, I, V, Vo, A = res[reg]
                V0 = res0[reg][2]
                ok = T > 0
                v = np.where(ok, V / np.maximum(T, 1e-12), np.nan)
                ub = np.where(ok, (V + V0) / np.maximum(T, 1e-12), np.nan)
                vb = np.nanmedian(v[boot], 1)
                ag = np.where(ok, A / np.maximum(T, 1e-12), np.nan)
                ab = np.nanmedian(ag[boot], 1)
                rows.append({"section": name, "region": reg, "model": m, "n_genes": int(ok.sum()),
                             "n_spots": int(sp_m.sum()), "visible_share": float(np.nanmedian(v)),
                             "vis_lo": float(np.quantile(vb, 0.025)), "vis_hi": float(np.quantile(vb, 0.975)),
                             "upper_bound": float(np.nanmedian(ub)),
                             "aggregate_share": float(np.nanmedian(ag)),
                             "agg_lo": float(np.quantile(ab, 0.025)), "agg_hi": float(np.quantile(ab, 0.975)),
                             "gap_share": float(np.nanmedian(np.where(ok, 1 - I / np.maximum(T, 1e-12), np.nan))),
                             "over_share_of_V": float(Vo.sum() / max(V.sum(), 1e-12))})
                genes_rows += [{"section": name, "region": reg, "model": m, "gene": s.genes[keep[j]], "T": T[j],
                                "I": I[j], "V": V[j], "V0": V0[j], "A": A[j]} for j in range(len(keep))]
            print(name, m, "done", flush=True)
        del s, xf
    args.out.mkdir(parents=True, exist_ok=True)
    R = pd.DataFrame(rows)
    R.to_csv(args.out / "xfuse_visible_error.csv", index=False)
    pd.DataFrame(genes_rows).to_csv(args.out / "xfuse_visible_error_genes.csv.gz", index=False)
    pd.set_option("display.width", 240)
    print(R.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
