#!/usr/bin/env python
"""Our conformal intervals vs iStar's own uncertainty (pre-registered in the report, "我们的方法 vs iStar"):
interval coverage against seed-ensemble and Poisson intervals, and FDR / recall of high-expression calls."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import poisson

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import istar_audit as ia  # noqa: E402
import phase0_audits as pa  # noqa: E402
import phase0_stats as st  # noqa: E402
import phase1_prototypes as pp  # noqa: E402

Z90 = 1.645
TOP = 0.90  # tau: 90th percentile of truth per gene x resolution


def seed_table(data, formal, genes):
    """Per-seed iStar predictions on every test ROI, summarised per (roi, res, gene, sp) as in conformal.parquet."""
    rois = pd.read_csv(formal / "rois.csv")
    rois = rois[rois.role == "test"]
    parts = []
    for r in rois.itertuples():
        r0, c0 = int(r.y0 / pp.SUPER_UM), int(r.x0 / pp.SUPER_UM)
        rr, cc = np.meshgrid(np.arange(r0, r0 + pp.NB8), np.arange(c0, c0 + pp.NB8), indexing="ij")
        s = ia.state_predictions(data / "istar", genes, rr.ravel(), cc.ravel())  # (seeds, 128*128, genes)
        for res in pp.RES:
            f = res // 8
            for k, g in enumerate(genes):
                b = np.stack([pp.block(s[i, :, k].reshape(pp.NB8, pp.NB8), f) for i in range(s.shape[0])])
                parts.append(pd.DataFrame({"roi": r.roi, "res_um": res, "gene": g, "sp": np.arange(b.shape[1]),
                                           "s_min": b.min(0), "s_max": b.max(0), "s_mean": b.mean(0),
                                           "s_sd": b.std(0, ddof=1)}))
        print(f"{r.roi} seeds done", flush=True)
    return pd.concat(parts, ignore_index=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--conformal", type=Path, required=True, help="dir with conformal.parquet (iStar predictor)")
    ap.add_argument("--test-data", type=Path, required=True)
    ap.add_argument("--test-formal", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    d = pd.read_parquet(args.conformal / "conformal.parquet",
                        columns=["roi", "res_um", "gene", "inside", "p", "g", "lo", "hi"])
    d["sp"] = d.groupby(["roi", "res_um", "gene"]).cumcount()
    genes = sorted(d.gene.unique())
    d = d.merge(seed_table(args.test_data, args.test_formal, genes), on=["roi", "res_um", "gene", "sp"], how="left")
    assert d.s_mean.notna().all()
    print("corr(p, seed mean) at 8 um:", round(np.corrcoef(d.p[d.res_um == 8], d.s_mean[d.res_um == 8])[0, 1], 4), flush=True)

    intervals = {
        "ours_conformal": (d.lo, d.hi),
        "istar_seed_range": (d.s_min, d.s_max),
        "istar_seed_mean_sd": (np.maximum(d.s_mean - Z90 * d.s_sd, 0), d.s_mean + Z90 * d.s_sd),
        "poisson_around_istar": (poisson.ppf(0.05, np.maximum(d.p, 1e-9)), poisson.ppf(0.95, np.maximum(d.p, 1e-9))),
    }
    tau = d.groupby(["gene", "res_um"]).g.transform(lambda v: np.quantile(v, TOP))
    pos = d.g > tau
    calls = {"ours_lower_gt_tau": d.lo > tau, "istar_pred_gt_tau": d.p > tau, "istar_seedmin_gt_tau": d.s_min > tau}
    # iStar at the same number of calls as ours, per gene x resolution
    k = calls["ours_lower_gt_tau"].groupby([d.gene, d.res_um]).transform("sum")
    rank = d.groupby(["gene", "res_um"]).p.rank(ascending=False, method="first")
    calls["istar_topk_matched"] = rank <= k

    rng = np.random.default_rng(st.SEED)
    rows = []
    for name, (lo, hi) in intervals.items():
        d["v"] = ((d.g >= lo) & (d.g <= hi)).astype(float)
        d["w"] = hi - lo
        for res in pp.RES:
            rows.append({"comparison": "coverage", "method": name, "res_um": res,
                         **dict(zip(("estimate", "ci_lo", "ci_hi"), pa.boot(d, "v", rng, res))),
                         "median_width": d.w[d.res_um == res].median()})
    for name, c in calls.items():
        d["fd"] = np.where(c, (~pos).astype(float), np.nan)
        d["tp"] = np.where(pos, c.astype(float), np.nan)
        for res in pp.RES:
            n = int(c[d.res_um == res].sum())
            rows.append({"comparison": "fdr", "method": name, "res_um": res, "n_calls": n,
                         **dict(zip(("estimate", "ci_lo", "ci_hi"), pa.boot(d.dropna(subset=["fd"]), "fd", rng, res)))})
            rows.append({"comparison": "recall", "method": name, "res_um": res, "n_calls": n,
                         **dict(zip(("estimate", "ci_lo", "ci_hi"), pa.boot(d.dropna(subset=["tp"]), "tp", rng, res)))})
    out = pd.DataFrame(rows)
    out.to_csv(args.out / "vs_istar_summary.csv", index=False)

    def get(comp, method, res):
        return out[(out.comparison == comp) & (out.method == method) & (out.res_um == res)].iloc[0]

    verdict = {}
    for res in pp.RES:
        ours = get("coverage", "ours_conformal", res)
        ok = 0.85 <= ours.estimate <= 0.95
        for m in ("istar_seed_range", "istar_seed_mean_sd", "poisson_around_istar"):
            b = get("coverage", m, res)
            verdict[f"calibration_better_than_{m}_{res}um"] = bool(ok and (b.ci_hi < 0.85 or b.ci_lo > 0.95))
        fo, fi = get("fdr", "ours_lower_gt_tau", res), get("fdr", "istar_pred_gt_tau", res)
        verdict[f"fdr_better_than_istar_{res}um"] = bool(fo.n_calls > 0 and fo.ci_hi < fi.ci_lo)
    (args.out / "vs_istar_verdict.json").write_text(json.dumps(verdict, indent=2))
    pd.set_option("display.width", 200)
    print(out.round(3).to_string(index=False))
    print(json.dumps(verdict, indent=2))


if __name__ == "__main__":
    main()
