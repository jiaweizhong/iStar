#!/usr/bin/env python
"""Tests of the ambiguity / noise scaling propositions (pre-registered in the report, "理论命题"): relative
ambiguity D of the feasible alternatives should not depend on depth lambda, the split-half floor should fall as
N(lambda) = 2 exp(-lambda) [I0 + I1](lambda), and D should grow with the number of superpixels per spot k."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import i0e, i1e

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import phase0_audits as pa  # noqa: E402
import phase0_smoke as ps  # noqa: E402
import phase0_stats as st  # noqa: E402

RES = (8, 16, 32)
N_BOOT = 2000
SPOT_AREA = np.pi * ps.SPOT_RADIUS ** 2


def noise_floor(lam):
    """Expected relative L1 between two independent Poisson(lam / 2) halves (exponentially scaled Bessel)."""
    return 2 * (i0e(lam) + i1e(lam))


def depth_table(data, formal):
    """Mean true count per inside superpixel for each test ROI x dense gene x resolution."""
    genes, gene, x, y, _ = ps.load_transcripts(data / "outs")
    rois = pd.read_csv(formal / "rois.csv")
    panel = pd.read_csv(formal / "genes.csv")
    panel = panel[panel.stratum.isin(pa.DENSE)]
    lab = ps.spot_raster(ps.spot_centers(ps.ROI_SIZE), ps.ROI_SIZE)
    m = int(lab.max()) + 1
    rows = []
    for r in rois[rois.role == "test"].itertuples():
        crop = ps.crop(gene, x, y, (r.x0, r.y0))
        for res in RES:
            A = ps.aggregation_operator(lab, res, m)
            inside = np.asarray(A.sum(axis=0)).ravel() > 0
            maps = ps.superpixel_maps(*crop, res, len(genes))
            for row in panel.itertuples():
                rows.append({"roi": r.roi, "res_um": res, "gene": row.gene, "lam": maps[row.code][inside].mean()})
    return pd.DataFrame(rows)


def slope(df, col, rng):
    """Slope of log(col) on log(lam) with resolution fixed effects; bootstrap over genes."""
    def fit(d):
        X = np.column_stack([np.log(d.lam)] + [(d.res_um == r).astype(float) for r in RES])
        return np.linalg.lstsq(X, np.log(d[col]), rcond=None)[0][0]
    est = fit(df)
    genes = df.gene.unique()
    by = {g: df[df.gene == g] for g in genes}
    draws = [fit(pd.concat([by[g] for g in rng.choice(genes, genes.size)])) for _ in range(N_BOOT)]
    return est, *np.percentile(draws, [2.5, 97.5])


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--run", action="append", required=True, help="name=data_dir=formal_dir")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(st.SEED)
    summ, verdict, all_rows = [], {}, []
    for name, data, formal in (s.split("=") for s in args.run):
        v = pd.read_csv(Path(formal) / "verdict.csv")
        v = v[(v.constraints == "+upper+TV") & v.res_um.isin(RES) & v.stratum.isin(pa.DENSE)]
        d = v.merge(depth_table(Path(data), Path(formal)), on=["roi", "res_um", "gene"])
        d = d[(d.lam > 0) & (d.rel_l1 > 0) & (d.rel_l1_floor > 0)].copy()
        d["k"] = SPOT_AREA / d.res_um ** 2
        d["floor_pred"] = noise_floor(d.lam)
        d["ratio"] = d.rel_l1 / d.rel_l1_floor
        d["run"] = name
        all_rows.append(d)
        bD, bD_lo, bD_hi = slope(d, "rel_l1", rng)
        bF, bF_lo, bF_hi = slope(d, "rel_l1_floor", rng)
        med = d.groupby("res_um").rel_l1.median()
        rec = {"run": name, "n_rows": len(d), "slope_D": bD, "slope_D_lo": bD_lo, "slope_D_hi": bD_hi,
               "slope_floor": bF, "slope_floor_lo": bF_lo, "slope_floor_hi": bF_hi,
               **{f"median_D_{r}um": med.get(r, np.nan) for r in RES},
               **{f"median_floor_over_pred_{r}um": (d[d.res_um == r].rel_l1_floor / d[d.res_um == r].floor_pred).median() for r in RES},
               **{f"median_lam_{r}um": d[d.res_um == r].lam.median() for r in RES},
               **{f"frac_ratio_gt_1_{r}um": (d[d.res_um == r].ratio > 1).mean() for r in RES}}
        summ.append(rec)
        verdict[name] = {"T2_depth_invariant": bool(abs(bD) < 0.25 and bD_lo > bF_hi),
                         "T3_increases_with_k": bool(med.get(8) > med.get(16) > med.get(32))}
        print(f"{name} done", flush=True)
    rows = pd.concat(all_rows)
    rows.to_csv(args.out / "theory_rows.csv", index=False)
    # collapse check: does resolution still matter once log lambda is in the model?
    X = np.column_stack([np.log(rows.lam), np.ones(len(rows))] + [(rows.res_um == r).astype(float) for r in (8, 16)])
    coef = np.linalg.lstsq(X, np.log(rows.ratio), rcond=None)[0]
    collapse = {"slope_log_ratio_on_log_lam": coef[0], "res8_vs_32": coef[2], "res16_vs_32": coef[3]}
    summ = pd.DataFrame(summ)
    summ.to_csv(args.out / "theory_summary.csv", index=False)
    (args.out / "theory_verdict.json").write_text(json.dumps({"runs": verdict, "collapse": collapse}, indent=2))
    pd.set_option("display.width", 250)
    print(summ.round(3).T.to_string())
    print(json.dumps({"runs": verdict, "collapse": collapse}, indent=2))


if __name__ == "__main__":
    main()
