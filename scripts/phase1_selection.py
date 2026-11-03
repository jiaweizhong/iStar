#!/usr/bin/env python
"""Conformal selection of high-expression positions with BH FDR control (pre-registered in the report,
"有保证的 FDR 控制"), against the interval lower-bound rule and iStar's raw prediction, with the same threshold."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import phase0_audits as pa  # noqa: E402
import phase0_stats as st  # noqa: E402
import phase1_prototypes as pp  # noqa: E402

TOP = 0.90
LEVELS = (0.1, 0.2)


def conformal_pvalues(cal, test):
    """p_j = (1 + #{null calibration i with p_i >= p_j}) / (n + 1) within gene x resolution."""
    out = np.full(len(test), np.nan)
    for (g, res), c in cal.groupby(["gene", "res_um"]):
        idx = np.flatnonzero((test.gene == g).to_numpy() & (test.res_um == res).to_numpy())
        null_p = np.sort(c.p[c.g <= c.tau].to_numpy())
        ge = null_p.size - np.searchsorted(null_p, test.p.to_numpy()[idx], side="left")
        out[idx] = (1 + ge) / (len(c) + 1)
    return out


def bh(pv, q):
    m = pv.size
    order = np.argsort(pv)
    ok = np.flatnonzero(pv[order] <= q * np.arange(1, m + 1) / m)
    sel = np.zeros(m, bool)
    if ok.size:
        sel[order[:ok[-1] + 1]] = True
    return sel


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cal-residuals", type=Path, required=True, help="residual parquet of the calibration section")
    ap.add_argument("--cal-rois", choices=("calibration", "all"), required=True)
    ap.add_argument("--conformal", type=Path, required=True, help="dir with the iStar-centred conformal.parquet")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    cal = pd.read_parquet(args.cal_residuals, columns=["roi", "res_um", "gene", "p", "g"])
    if args.cal_rois == "calibration":
        cal = cal[cal.roi.str.startswith("calibration")]
    test = pd.read_parquet(args.conformal / "conformal.parquet", columns=["roi", "res_um", "gene", "p", "g", "lo"])
    genes = sorted(set(cal.gene) & set(test.gene))
    cal = cal[cal.gene.isin(genes)].reset_index(drop=True)
    test = test[test.gene.isin(genes)].reset_index(drop=True)
    cal["tau"] = cal.groupby(["gene", "res_um"]).g.transform(lambda v: np.quantile(v, TOP))
    tau = cal.groupby(["gene", "res_um"]).tau.first()
    test["tau"] = tau.reindex(pd.MultiIndex.from_arrays([test.gene, test.res_um])).to_numpy()
    test["pos"] = test.g > test.tau
    test["pval"] = conformal_pvalues(cal, test)
    print(f"{len(genes)} genes; positives per res:", test.groupby("res_um").pos.mean().round(3).to_dict(), flush=True)

    calls = {"ours_lower_gt_tau": test.lo > test.tau, "istar_pred_gt_tau": test.p > test.tau}
    for q in LEVELS:
        sel = np.zeros(len(test), bool)
        for res in pp.RES:
            m = (test.res_um == res).to_numpy()
            sel[m] = bh(test.pval.to_numpy()[m], q)
        calls[f"conformal_bh_q{q}"] = pd.Series(sel)

    rng = np.random.default_rng(st.SEED)
    rows, verdict = [], {}
    for name, c in calls.items():
        c = c.to_numpy()
        test["fd"] = np.where(c, (~test.pos).astype(float), np.nan)
        test["tp"] = np.where(test.pos, c.astype(float), np.nan)
        for res in pp.RES:
            m = (test.res_um == res).to_numpy()
            n_calls = int(c[m].sum())
            fdr = float((c[m] & ~test.pos.to_numpy()[m]).sum() / max(n_calls, 1))
            recall = float((c[m] & test.pos.to_numpy()[m]).sum() / max(test.pos.to_numpy()[m].sum(), 1))
            _, flo, fhi = pa.boot(test.dropna(subset=["fd"]), "fd", rng, res)
            _, rlo, rhi = pa.boot(test.dropna(subset=["tp"]), "tp", rng, res)
            rows.append({"method": name, "res_um": res, "n_calls": n_calls, "fdr": fdr, "fdr_cellmean_ci": f"[{flo:.3f}, {fhi:.3f}]",
                         "recall": recall, "recall_cellmean_ci": f"[{rlo:.3f}, {rhi:.3f}]"})
            if name.startswith("conformal_bh"):
                q = float(name.split("q")[-1])
                verdict[f"{name}_{res}um_fdr_le_q"] = bool(fdr <= q)
    out = pd.DataFrame(rows)
    out.to_csv(args.out / "selection_summary.csv", index=False)
    (args.out / "selection_verdict.json").write_text(json.dumps(verdict, indent=2))
    pd.set_option("display.width", 200)
    print(out.round(3).to_string(index=False))
    print(json.dumps(verdict, indent=2))


if __name__ == "__main__":
    main()
