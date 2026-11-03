#!/usr/bin/env python
"""Cross-tissue calibration (pre-registered in the report, "跨组织校准"): gene-agnostic Mondrian conformal around
iStar, calibrated on other tissues (leave-one-tissue-out and pairwise) or within the section as a control."""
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


def gene_agnostic_conformal(cal, test):
    """Split conformal with strata res x inside x quintile of prediction; quintile edges from the pooled calibration."""
    test = test.copy()
    test["q"] = np.nan
    score = np.abs(cal.p - cal.g).to_numpy()
    for (res, inside), c in cal.groupby(["res_um", "inside"]):
        edges = np.unique(np.quantile(c.p, np.linspace(0, 1, pp.N_QUANTILE_BINS + 1)[1:-1]))
        cb = np.searchsorted(edges, c.p.to_numpy(), side="right")
        s_all = score[c.index]
        t_idx = test.index[(test.res_um == res) & (test.inside == inside)]
        tb = np.searchsorted(edges, test.loc[t_idx, "p"].to_numpy(), side="right")
        for b in np.unique(tb):
            s = np.sort(s_all[cb == b])
            k = int(np.ceil((len(s) + 1) * (1 - pp.ALPHA))) - 1
            test.loc[t_idx[tb == b], "q"] = s[min(k, len(s) - 1)]
    test["lo"] = np.maximum(test.p - test.q, 0)
    test["hi"] = test.p + test.q
    test["covered"] = ((test.g >= test.lo) & (test.g <= test.hi)).astype(float)
    test["width"] = test.hi - test.lo
    return test


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--section", action="append", required=True, help="name=data_dir=formal_dir")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    sec = {}
    for s in args.section:
        name, data, formal = s.split("=")
        data, formal = Path(data), Path(formal)
        cache = args.out / f"residuals_{name}.parquet"
        if cache.exists():
            t = pd.read_parquet(cache)
        else:
            panel = pd.read_csv(formal / "genes.csv")
            genes = panel[panel.stratum.isin(pa.DENSE)].gene.tolist()
            t = pp.residual_table(data, formal, "all", genes, "istar")
            t.to_parquet(cache)
        ctx = pa.setup(data, formal)
        code = dict(zip(ctx["panel"].gene, ctx["panel"].code))
        upper = {(r, g): ctx["calib"][r][1][code[g]] for r in pp.RES for g in t.gene.unique()}
        sec[name] = (t, upper)
        print(f"{name}: {len(t)} rows", flush=True)

    names = list(sec)
    runs = {f"loto_to_{n}": ([m for m in names if m != n], n, "all") for n in names}
    runs |= {f"pair_{a}_to_{b}": ([a], b, "all") for a in names for b in names if a != b}
    runs |= {f"within_{n}": ([n], n, "calibration") for n in names}

    rng = np.random.default_rng(st.SEED)
    rows, verdict = [], {}
    for run, (srcs, tgt, role) in runs.items():
        cal = pd.concat([sec[s][0] if role == "all" else sec[s][0][sec[s][0].roi.str.startswith("calibration")]
                         for s in srcs], ignore_index=True)
        tt, upper = sec[tgt]
        out = gene_agnostic_conformal(cal, tt[tt.roi.str.startswith("test")].reset_index(drop=True))
        out["width_over_upper"] = out.width / np.array([upper[(r, g)] for r, g in zip(out.res_um, out.gene)])
        cells = out.groupby(["roi", "gene", "res_um"]).covered.mean()
        rec = {"run": run, "target": tgt, "calibration": "+".join(srcs), "coverage": out.covered.mean(),
               "median_width_over_upper": out.width_over_upper.median(),
               "frac_roi_gene_coverage_lt_0.8": float((cells < 0.8).mean())}
        for res in pp.RES:
            est, lo, hi = pa.boot(out, "covered", rng, res)
            rec |= {f"coverage_{res}um": est, f"coverage_{res}um_ci": f"[{lo:.3f}, {hi:.3f}]"}
        rows.append(rec)
        if run.startswith("loto"):
            verdict[run] = {"coverage": rec["coverage"], "coverage_in_0.85_0.95": bool(0.85 <= rec["coverage"] <= 0.95),
                            "sharpness_le_0.5": bool(rec["median_width_over_upper"] <= 0.5)}
        print(f"{run} done", flush=True)
    res = pd.DataFrame(rows)
    res.to_csv(args.out / "transfer_summary.csv", index=False)
    (args.out / "transfer_verdict.json").write_text(json.dumps(verdict, indent=2))
    pd.set_option("display.width", 250)
    print(res.round(3).to_string(index=False))
    print(json.dumps(verdict, indent=2))


if __name__ == "__main__":
    main()
