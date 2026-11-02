#!/usr/bin/env python
"""Method prototypes on iStar predictions (pre-registered in the report, "方法原型的预注册规则").

project    direction 3: project iStar's map onto the formal-run feasible set (gaps free) and compare with truth
conformal  directions 1 + 4: stratified split-conformal intervals around iStar, calibrated on one set of ROIs
           (same or another section) and tested on formal test ROIs
"""
import argparse
import json
import multiprocessing as mp
import pickle
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
import phase0_audits as pa  # noqa: E402
import phase0_smoke as ps  # noqa: E402
import phase0_stats as st  # noqa: E402

RES = (8, 16, 32)
SUPER_UM = 8.0
NB8 = int(ps.ROI_SIZE / SUPER_UM)
ALPHA = 0.10
N_QUANTILE_BINS = 5


def istar_roi(data, gene, x0, y0):
    """iStar's 8 um prediction for one gene inside a 1024 um ROI, shape (128, 128)."""
    with open(data / "istar" / "cnts-super" / f"{gene}.pickle", "rb") as f:
        pred = pickle.load(f)
    r0, c0 = int(y0 / SUPER_UM), int(x0 / SUPER_UM)
    return np.nan_to_num(pred[r0:r0 + NB8, c0:c0 + NB8])


def interp_roi(data, genes, x0, y0, sigma=50.0):
    """No-H&E predictor: Gaussian interpolation of whole-slide spot densities onto a ROI's 8 um grid, (len(genes), 128, 128)."""
    spots = pd.read_csv(data / "istar" / "spots.csv")[["x_um", "y_um"]].to_numpy()
    dens = pd.read_csv(data / "istar" / "cnts.tsv", sep="\t", index_col=0)[genes].to_numpy(float) / (np.pi * ps.SPOT_RADIUS ** 2)
    near = ((spots[:, 0] > x0 - 3 * sigma) & (spots[:, 0] < x0 + ps.ROI_SIZE + 3 * sigma)
            & (spots[:, 1] > y0 - 3 * sigma) & (spots[:, 1] < y0 + ps.ROI_SIZE + 3 * sigma))
    spots, dens = spots[near], dens[near]
    rr, cc = np.meshgrid(np.arange(NB8), np.arange(NB8), indexing="ij")
    centers = np.c_[x0 + (cc.ravel() + 0.5) * SUPER_UM, y0 + (rr.ravel() + 0.5) * SUPER_UM]
    d2 = ((centers[:, None, :] - spots[None, :, :]) ** 2).sum(-1)
    w = np.exp(-d2 / (2 * sigma ** 2)) * (d2 <= (3 * sigma) ** 2)
    pred = (w @ dens) / np.maximum(w.sum(1), 1e-12)[:, None] * SUPER_UM ** 2
    return pred.T.reshape(len(genes), NB8, NB8)


def block(v, f):
    return v.reshape(NB8 // f, f, NB8 // f, f).sum((1, 3)).ravel()


def inside_fraction(data, x0, y0):
    """Fraction of each 8 um superpixel's centre inside a whole-slide spot (iStar's training grid), (128, 128)."""
    spots = pd.read_csv(data / "istar" / "spots.csv")[["x_um", "y_um"]].to_numpy()
    rr, cc = np.meshgrid(np.arange(NB8), np.arange(NB8), indexing="ij")
    centers = np.c_[x0 + (cc.ravel() + 0.5) * SUPER_UM, y0 + (rr.ravel() + 0.5) * SUPER_UM]
    return np.isfinite(cKDTree(spots).query(centers, distance_upper_bound=ps.SPOT_RADIUS)[0]).reshape(NB8, NB8).astype(float)


# ---------------------------------------------------------------- direction 3: projection

def project_roi(job):
    roi, roi_xy, data, crop, ctx = job
    G, lab, m, panel = ctx["G"], ctx["lab"], ctx["m"], ctx["panel"]
    Y = ps.spot_counts(*crop, lab, m, G)
    rows = []
    for res in RES:
        A, nb = ctx["ops"][res], ps.ROI_SIZE // res
        cover = np.asarray(A.sum(axis=0)).ravel()
        measured = cover > 0
        pairs, D = ps.grid_edges(nb)
        maps = ps.superpixel_maps(*crop, res, G)
        kappa, upper, rho = ctx["calib"][res]
        for row in panel.itertuples():
            c = row.code
            g, yv = maps[c], Y[c]
            p = block(istar_roi(data, row.gene, *roi_xy), res // 8)
            eps, u, tau = kappa[c] * np.sqrt(yv + 1), upper[c], rho[c] * yv.sum() / ctx["spot_frac"]
            fs = pa.feasible_set(A, yv, eps, D, g, measured, u, tau, gaps_fixed=False)
            lp = pa.with_l1(fs, p, np.ones(g.size), np.ones(g.size, bool))
            r = pa.solve(lp, np.r_[np.zeros(len(fs[2])), np.ones(g.size)])
            rec = {"roi": roi, "res_um": res, "gene": row.gene, "stratum": row.stratum, "status": r.status,
                   "p_spot_rel_err": float(np.abs(A @ p - yv).sum() / max(yv.sum(), 1)),
                   "p_within_eps": float((np.abs(A @ p - yv) <= eps).mean())}
            for support, mask in (("all", np.ones(g.size, bool)), ("inside", measured), ("gap", ~measured)):
                den = max(g[mask].sum(), 1e-12)
                rec[f"istar_rel_l1_{support}"] = np.abs(p - g)[mask].sum() / den
                if r.status == 0:
                    rec[f"proj_rel_l1_{support}"] = np.abs(r.x[:g.size] - g)[mask].sum() / den
            rows.append(rec)
    return rows


def cmd_project(args):
    ctx = pa.setup(args.data, args.formal)
    shared = {k: v for k, v in ctx.items() if k != "crops"}
    rois = ctx["rois"].set_index("roi")
    jobs = [(r, (rois.loc[r, "x0"], rois.loc[r, "y0"]), args.data, ctx["crops"][r], shared) for r in ctx["test_ids"]]
    with ProcessPoolExecutor(max_workers=len(jobs), mp_context=mp.get_context("fork")) as pool:
        out = pd.DataFrame([row for res in pool.map(project_roi, jobs) for row in res])
    args.out.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.out / "projection.csv", index=False)
    rng = np.random.default_rng(st.SEED)
    summ = []
    for support in ("all", "inside", "gap"):
        out[f"diff_{support}"] = out[f"proj_rel_l1_{support}"] - out[f"istar_rel_l1_{support}"]
        for res in RES:
            for col in (f"istar_rel_l1_{support}", f"proj_rel_l1_{support}", f"diff_{support}"):
                summ.append({"quantity": col, "res_um": res, **dict(zip(("estimate", "ci_lo", "ci_hi"), pa.boot(out, col, rng, res)))})
    summ = pd.DataFrame(summ)
    summ.to_csv(args.out / "projection_summary.csv", index=False)
    d8 = summ[(summ.quantity == "diff_all") & (summ.res_um == 8)].iloc[0]
    verdict = {"projection_helps_8um": bool(d8.ci_hi < 0), "lp_solved": int((out.status == 0).sum()), "lp_total": len(out),
               "istar_median_spot_rel_err": float(out.p_spot_rel_err.median()), "istar_mean_within_eps": float(out.p_within_eps.mean())}
    (args.out / "projection_verdict.json").write_text(json.dumps(verdict, indent=2))
    pd.set_option("display.width", 200)
    print(summ.round(3).to_string(index=False))
    print(json.dumps(verdict, indent=2))


# ---------------------------------------------------------------- directions 1 + 4: conformal intervals

def residual_table(data, formal, roi_role, genes, predictor="istar"):
    """Long table of prediction, truth, split-half truths (h1, h2) and support per (ROI, gene, resolution, superpixel)."""
    rois = pd.read_csv(formal / "rois.csv")
    rois = rois if roi_role == "all" else rois[rois.role == roi_role]
    gnames, gene, x, y, _ = ps.load_transcripts(data / "outs")
    code = {g: i for i, g in enumerate(gnames)}
    parts = []
    for r in rois.itertuples():
        crop = ps.crop(gene, x, y, (r.x0, r.y0))
        truth = ps.superpixel_maps(*crop, 8, len(gnames))
        half = np.random.default_rng(ps.SEED).random(crop[0].size) < 0.5
        h1 = ps.superpixel_maps(*(a[half] for a in crop), 8, len(gnames))
        h2 = ps.superpixel_maps(*(a[~half] for a in crop), 8, len(gnames))
        ins8 = inside_fraction(data, r.x0, r.y0)
        if predictor == "interp":
            pred = dict(zip(genes, interp_roi(data, genes, r.x0, r.y0)))
        else:
            pred = {g: istar_roi(data, g, r.x0, r.y0) for g in genes}
        for res in RES:
            f = res // 8
            inside = block(ins8, f) / f ** 2 > 0.5
            for g in genes:
                k = code[g]
                parts.append(pd.DataFrame({"roi": r.roi, "res_um": res, "gene": g, "sp": np.arange(inside.size), "inside": inside,
                                           "p": block(pred[g], f),
                                           "g": block(truth[k].reshape(NB8, NB8), f),
                                           "h1": block(h1[k].reshape(NB8, NB8), f),
                                           "h2": block(h2[k].reshape(NB8, NB8), f)}))
    return pd.concat(parts, ignore_index=True)


def conformal(cal, test, poisson_scaled=False):
    """Mondrian split-conformal: strata gene x res x inside x quintile of prediction (edges from calibration).

    With poisson_scaled the score is |g - p| / sqrt(p + 1), so the interval half-width grows with sqrt(p).
    """
    cal, test = cal.copy(), test.copy()
    scale_cal = np.sqrt(np.maximum(cal.p, 0) + 1) if poisson_scaled else 1.0
    scale_test = np.sqrt(np.maximum(test.p, 0) + 1) if poisson_scaled else 1.0
    cal["score"] = np.abs(cal.p - cal.g) / scale_cal
    test["q"] = np.nan
    test["bin"] = -1
    for (gene, res, inside), c in cal.groupby(["gene", "res_um", "inside"]):
        edges = np.unique(np.quantile(c.p, np.linspace(0, 1, N_QUANTILE_BINS + 1)[1:-1]))
        cb = np.searchsorted(edges, c.p.to_numpy(), side="right")
        t_idx = test.index[(test.gene == gene) & (test.res_um == res) & (test.inside == inside)]
        tb = np.searchsorted(edges, test.loc[t_idx, "p"].to_numpy(), side="right")
        test.loc[t_idx, "bin"] = tb
        for b in np.unique(tb):
            s = np.sort(c.score.to_numpy()[cb == b])
            k = int(np.ceil((len(s) + 1) * (1 - ALPHA))) - 1
            test.loc[t_idx[tb == b], "q"] = s[min(k, len(s) - 1)] if len(s) else np.nan
    half_width = test.q * scale_test
    test["lo"] = np.maximum(test.p - half_width, 0)
    test["hi"] = test.p + half_width
    test["covered"] = ((test.g >= test.lo) & (test.g <= test.hi)).astype(float)
    test["width"] = test.hi - test.lo
    return test


def cmd_conformal(args):
    test_formal = pd.read_csv(args.test_formal / "genes.csv")
    genes = test_formal[test_formal.stratum.isin(pa.DENSE)].gene.tolist()
    cal = residual_table(args.cal_data, args.cal_formal, args.cal_rois, genes, args.predictor)
    test = residual_table(args.test_data, args.test_formal, "test", genes, args.predictor)
    out = conformal(cal, test)
    # width normalised by the test section's calibration upper bound, as in H4
    ctx = pa.setup(args.test_data, args.test_formal)
    code = dict(zip(ctx["panel"].gene, ctx["panel"].code))
    out["upper"] = [ctx["calib"][r][1][code[g]] for r, g in zip(out.res_um, out.gene)]
    out["width_over_upper"] = out.width / out.upper
    out["reportable"] = (out.width <= np.maximum(out.p, 1e-12)).astype(float)
    args.out.mkdir(parents=True, exist_ok=True)
    out.to_parquet(args.out / "conformal.parquet")
    rng = np.random.default_rng(st.SEED)
    summ = []
    agg = out.groupby(["roi", "gene", "res_um", "inside"])[["covered", "reportable"]].mean().reset_index()
    for res in RES:
        for support in ("all", True, False):
            sub = agg if support == "all" else agg[agg.inside == support]
            name = {"all": "all", True: "inside", False: "gap"}[support]
            for col in ("covered", "reportable"):
                summ.append({"quantity": f"{col}_{name}", "res_um": res, **dict(zip(("estimate", "ci_lo", "ci_hi"), pa.boot(sub, col, rng, res)))})
            o = out[out.res_um == res] if support == "all" else out[(out.res_um == res) & (out.inside == support)]
            summ.append({"quantity": f"median_width_over_upper_{name}", "res_um": res, "estimate": o.width_over_upper.median()})
    summ = pd.DataFrame(summ)
    summ.to_csv(args.out / "conformal_summary.csv", index=False)
    cov = out.covered.mean()
    verdict = {"coverage_overall": cov, "coverage_in_0.85_0.95": bool(0.85 <= cov <= 0.95),
               "median_width_over_upper": float(out.width_over_upper.median()),
               "sharpness_le_0.5": bool(out.width_over_upper.median() <= 0.5)}
    (args.out / "conformal_verdict.json").write_text(json.dumps(verdict, indent=2))
    pd.set_option("display.width", 200)
    print(summ.round(3).to_string(index=False))
    print(json.dumps(verdict, indent=2))


def cmd_oracle(args):
    """Split the iStar conformal width into measurement noise and model error (A: Poisson floor, B: split-half replicate)."""
    from scipy.stats import poisson
    test_formal = pd.read_csv(args.test_formal / "genes.csv")
    genes = test_formal[test_formal.stratum.isin(pa.DENSE)].gene.tolist()
    cal = residual_table(args.cal_data, args.cal_formal, args.cal_rois, genes, args.predictor)
    test = residual_table(args.test_data, args.test_formal, "test", genes, args.predictor)
    keys = ["roi", "res_um", "gene", "inside"]

    full = conformal(cal, test)  # A: iStar at full depth against the Poisson width at lambda = p
    lam = np.maximum(full.p.to_numpy(), 0)
    full["w_noise"] = poisson.ppf(0.95, lam) - poisson.ppf(0.05, lam)
    full["oracle_reportable"] = (full.w_noise <= lam).astype(float)

    def as_predictor(df, col, scale):
        out = df[keys].copy()
        out["p"], out["g"] = df[col] * scale, df["h2"]
        return out

    rep = conformal(as_predictor(cal, "h1", 1.0), as_predictor(test, "h1", 1.0))  # B: replicate measurement
    ist = conformal(as_predictor(cal, "p", 0.5), as_predictor(test, "p", 0.5))    # B: iStar at half depth
    rep["w_oracle"] = rep.width / np.sqrt(2)
    rep["oracle_reportable"] = (rep.w_oracle <= np.maximum(rep.p, 1e-12)).astype(float)

    group = ["roi", "gene", "res_um"]
    a = full.groupby(group).agg(w_conf=("width", "sum"), w_noise=("w_noise", "sum"),
                                oracle_reportable_A=("oracle_reportable", "mean"))
    a["R_A"] = a.w_conf / a.w_noise.replace(0, np.nan)
    b = pd.DataFrame({"w_istar": ist.groupby(group).width.sum(), "w_oracle": rep.groupby(group).w_oracle.sum(),
                      "oracle_reportable_B": rep.groupby(group).oracle_reportable.mean(),
                      "istar_half_reportable": (ist.width <= np.maximum(ist.p, 1e-12)).groupby([ist[c] for c in group]).mean()})
    b["R_B"] = b.w_istar / b.w_oracle.replace(0, np.nan)
    table = a.join(b).reset_index()
    table["istar_reportable"] = (full.width <= np.maximum(full.p, 1e-12)).groupby([full[c] for c in group]).mean().to_numpy()
    args.out.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.out / "oracle_by_roi_gene.csv", index=False)

    rng = np.random.default_rng(st.SEED)
    summ, verdict = [], {}
    for res in RES:
        for col in ("R_A", "R_B", "istar_reportable", "oracle_reportable_A", "istar_half_reportable", "oracle_reportable_B"):
            est, lo, hi = pa.boot(table, col, rng, res)
            summ.append({"quantity": col, "res_um": res, "estimate": est, "ci_lo": lo, "ci_hi": hi})
            if col in ("R_A", "R_B"):
                verdict[f"{col}_{res}um"] = "以模型为主" if lo >= 2 else "以噪声为主" if hi <= 1.25 else "混合"
    summ = pd.DataFrame(summ)
    summ.to_csv(args.out / "oracle_summary.csv", index=False)
    (args.out / "oracle_verdict.json").write_text(json.dumps(verdict, indent=2, ensure_ascii=False))
    pd.set_option("display.width", 200)
    print(summ.round(3).to_string(index=False))
    print(json.dumps(verdict, indent=2, ensure_ascii=False))


def adaptive_resolution(iv):
    """Finest reportable resolution per 8 um position (8, 16, 32, or 0 = none) and coverage of the chosen interval."""
    rows = []
    for (roi, gene), d in iv.groupby(["roi", "gene"]):
        rep, cov = {}, {}
        for res in RES:
            r = d[d.res_um == res].sort_values("sp")
            n = NB8 // (res // 8)
            rep[res] = (r.width <= np.maximum(r.p, 1e-12)).to_numpy().reshape(n, n)
            cov[res] = r.covered.to_numpy().reshape(n, n)
        ii, jj = np.indices((NB8, NB8))
        choice = np.zeros((NB8, NB8), int)
        covered = np.full((NB8, NB8), np.nan)
        for res in reversed(RES):  # coarse first, finer choices overwrite
            f = res // 8
            ok = rep[res][ii // f, jj // f]
            choice[ok] = res
            covered[ok] = cov[res][ii // f, jj // f][ok]
        rows.append({"roi": roi, "gene": gene, "res_um": 8, **{f"area_{r}um": (choice == r).mean() for r in RES},
                     "area_none": (choice == 0).mean(), "coverage_chosen": np.nanmean(covered) if (choice > 0).any() else np.nan})
    return pd.DataFrame(rows)


def cmd_adaptive(args):
    """Poisson-scaled (locally adaptive) conformal versus constant width, plus adaptive resolution."""
    from scipy.stats import poisson
    test_formal = pd.read_csv(args.test_formal / "genes.csv")
    genes = test_formal[test_formal.stratum.isin(pa.DENSE)].gene.tolist()
    cal = residual_table(args.cal_data, args.cal_formal, args.cal_rois, genes, args.predictor)
    test = residual_table(args.test_data, args.test_formal, "test", genes, args.predictor)
    group = ["roi", "gene", "res_um"]
    per = {}
    for name, scaled in (("constant", False), ("poisson", True)):
        iv = conformal(cal, test, poisson_scaled=scaled)
        iv["reportable"] = (iv.width <= np.maximum(iv.p, 1e-12)).astype(float)
        per[name] = iv
    lam = np.maximum(per["constant"].p.to_numpy(), 0)
    oracle = pd.Series(((poisson.ppf(0.95, lam) - poisson.ppf(0.05, lam)) <= lam).astype(float), index=per["constant"].index)
    table = pd.DataFrame({
        "cov_constant": per["constant"].groupby(group).covered.mean(),
        "cov_poisson": per["poisson"].groupby(group).covered.mean(),
        "rep_constant": per["constant"].groupby(group).reportable.mean(),
        "rep_poisson": per["poisson"].groupby(group).reportable.mean(),
        "rep_oracle_A": oracle.groupby([per["constant"][c] for c in group]).mean(),
        "width_constant": per["constant"].groupby(group).width.sum(),
        "width_poisson": per["poisson"].groupby(group).width.sum()}).reset_index()
    table["rep_gain"] = table.rep_poisson - table.rep_constant
    table["width_ratio"] = table.width_poisson / table.width_constant.replace(0, np.nan)
    by_bin = per["poisson"].groupby(["res_um", "bin"]).covered.mean().unstack().round(3)
    adapt = adaptive_resolution(per["poisson"])
    args.out.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.out / "adaptive_by_roi_gene.csv", index=False)
    adapt.to_csv(args.out / "adaptive_resolution.csv", index=False)
    by_bin.to_csv(args.out / "coverage_by_quintile_poisson.csv")

    rng = np.random.default_rng(st.SEED)
    summ = []
    for res in RES:
        for col in ("cov_constant", "cov_poisson", "rep_constant", "rep_poisson", "rep_oracle_A", "rep_gain", "width_ratio"):
            summ.append({"quantity": col, "res_um": res, **dict(zip(("estimate", "ci_lo", "ci_hi"), pa.boot(table, col, rng, res)))})
    for col in ("area_8um", "area_16um", "area_32um", "area_none", "coverage_chosen"):
        summ.append({"quantity": f"adaptive_{col}", "res_um": 8, **dict(zip(("estimate", "ci_lo", "ci_hi"), pa.boot(adapt, col, rng)))})
    summ = pd.DataFrame(summ)
    summ.to_csv(args.out / "adaptive_summary.csv", index=False)
    cov = per["poisson"].covered.mean()
    gain8 = summ[(summ.quantity == "rep_gain") & (summ.res_um == 8)].iloc[0]
    verdict = {"coverage_poisson": cov, "coverage_in_0.85_0.95": bool(0.85 <= cov <= 0.95),
               "reportable_gain_8um_lo_gt_0": bool(gain8.ci_lo > 0)}
    (args.out / "adaptive_verdict.json").write_text(json.dumps(verdict, indent=2))
    pd.set_option("display.width", 200)
    print(summ.round(3).to_string(index=False))
    print("coverage by Mondrian quintile bin (poisson-scaled):\n" + by_bin.to_string())
    print(json.dumps(verdict, indent=2))


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("project")
    p.add_argument("--data", type=Path, required=True)
    p.add_argument("--formal", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    c = sub.add_parser("conformal")
    c.add_argument("--cal-data", type=Path, required=True)
    c.add_argument("--cal-formal", type=Path, required=True)
    c.add_argument("--cal-rois", choices=("calibration", "all"), required=True)
    c.add_argument("--test-data", type=Path, required=True)
    c.add_argument("--test-formal", type=Path, required=True)
    c.add_argument("--out", type=Path, required=True)
    c.add_argument("--predictor", choices=("istar", "interp"), default="istar")
    for cmd in ("oracle", "adaptive"):
        o = sub.add_parser(cmd)
        for name in ("--cal-data", "--cal-formal", "--test-data", "--test-formal", "--out"):
            o.add_argument(name, type=Path, required=True)
        o.add_argument("--cal-rois", choices=("calibration", "all"), required=True)
        o.add_argument("--predictor", choices=("istar", "interp"), default="istar")
    args = ap.parse_args()
    {"project": cmd_project, "conformal": cmd_conformal, "oracle": cmd_oracle, "adaptive": cmd_adaptive}[args.cmd](args)


if __name__ == "__main__":
    main()
