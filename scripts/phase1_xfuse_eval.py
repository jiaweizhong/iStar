#!/usr/bin/env python
"""XFuse as a second super-resolution method (rules in the report, "第二个超分辨率方法：XFuse"): verdicts V1-V3
from the istar_audit.py evaluate output run with --variant xfuse=<prefix>, next to iStar ("hipt") on the same
test ROIs and dense genes."""
import argparse
import json
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import phase0_audits as pa  # noqa: E402
import phase0_stats as st  # noqa: E402

RES = (8, 16, 32)
SUPER_UM, ROI_UM = 8, 1024
MUSCLE = ("test_boundary", "test_homogeneous")  # Colon ROIs without epithelium (report, Colon iStar row)


def unpredicted_rois(data, formal, max_frac=0.01):
    """Test ROIs where XFuse left more than max_frac of iStar's tissue superpixels without a prediction (NaN)."""
    gene = sorted((data / "xfuse" / "cnts-super").glob("*.pickle"))[0].name
    with open(data / "xfuse" / "cnts-super" / gene, "rb") as f:
        x = pickle.load(f)
    with open(data / "istar" / "cnts-super" / gene, "rb") as f:
        tissue = np.nan_to_num(pickle.load(f)) > 0
    rois = pd.read_csv(formal / "rois.csv")
    out = []
    for r in rois[rois.role == "test"].itertuples():
        sl = np.s_[int(r.y0 // SUPER_UM):int((r.y0 + ROI_UM) // SUPER_UM), int(r.x0 // SUPER_UM):int((r.x0 + ROI_UM) // SUPER_UM)]
        t = tissue[sl]
        if t.any() and np.isnan(x[sl])[t].mean() > max_frac:
            out.append(r.roi)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--audit", action="append", required=True, help="section=audit_dir:data_dir:formal_dir")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(st.SEED)
    summ, roi_rows, verdict = [], [], {}
    for section, spec in (a.split("=") for a in args.audit):
        d, data, formal = spec.split(":")
        ev = pd.read_csv(Path(d) / "istar_eval.csv")
        t = ev[(ev.kind == "vs_truth") & ev.variant.isin(["hipt", "xfuse", "xfuse_scaled"])].copy()
        # XFuse's GrabCut drops spots under blank H&E (Breast Rep2, report limitation 19): no prediction there, so
        # those ROIs leave both models' comparison
        no_pred = set(unpredicted_rois(Path(data), Path(formal)))
        verdict[f"{section}_rois_without_xfuse_prediction"] = sorted(no_pred)
        t = t[~t.roi.isin(no_pred)]
        ev = ev[~ev.roi.isin(no_pred)]
        t["F"] = (t.interp_rel_l1 - t.rel_l1) / (t.interp_rel_l1 - t.floor_rel_l1)
        t["F_full"] = (t.interp_rel_l1 - t.rel_l1) / (t.interp_rel_l1 - t.floor_rel_l1 / np.sqrt(2))  # descriptive
        t["ratio"] = t.rel_l1 / t.interp_rel_l1
        w = t.pivot_table(index=["roi", "gene", "res_um"], columns="variant", values="rel_l1").reset_index()
        w["diff"] = w.xfuse - w.hipt
        pair = ev[(ev.kind == "vs_hipt") & (ev.variant == "xfuse")]
        for res in RES:
            row = {"section": section, "res_um": res}
            for v in ("hipt", "xfuse", "xfuse_scaled"):  # xfuse_scaled is descriptive only
                tv = t[t.variant == v]
                row[f"F_{v}"], row[f"F_{v}_lo"], row[f"F_{v}_hi"] = pa.boot(tv, "F", rng, res)
                row[f"Ffull_{v}"], row[f"Ffull_{v}_lo"], row[f"Ffull_{v}_hi"] = pa.boot(tv, "F_full", rng, res)
                row[f"rel_l1_{v}"] = tv[tv.res_um == res].rel_l1.median()
            row["diff_xfuse_minus_istar"], row["diff_lo"], row["diff_hi"] = pa.boot(w, "diff", rng, res)
            row["rel_l1_xfuse_vs_istar"] = pair[pair.res_um == res].rel_l1.median()
            summ.append(row)
            verdict[f"{section}_{res}um_V3_models_agree_more_than_truth"] = bool(
                row["rel_l1_xfuse_vs_istar"] < min(row["rel_l1_hipt"], row["rel_l1_xfuse"]))
        f8 = summ[-3]
        verdict[f"{section}_V1_xfuse_F8_hi_lt_0.75"] = bool(f8["F_xfuse_hi"] < 0.75)
        r = t[t.res_um == 8].groupby(["variant", "roi"]).ratio.median().unstack(0).reset_index()
        r["section"] = section
        roi_rows.append(r)
        if section == "colon":
            m = r.set_index("roi").loc[list(MUSCLE), "xfuse"]
            verdict["colon_V2_muscle_ratio"] = ("XFuse 也有" if (m > 1.5).all() else
                                                "iStar 特有" if (m <= 1.5).all() else "部分")
    summ = pd.DataFrame(summ)
    summ.to_csv(args.out / "xfuse_summary.csv", index=False)
    pd.concat(roi_rows).to_csv(args.out / "xfuse_roi_ratio_8um.csv", index=False)
    (args.out / "xfuse_verdict.json").write_text(json.dumps(verdict, indent=2, ensure_ascii=False))
    pd.set_option("display.width", 250)
    print(summ.round(3).to_string(index=False))
    print(pd.concat(roi_rows).round(2).to_string(index=False))
    print(json.dumps(verdict, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
