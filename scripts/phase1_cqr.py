#!/usr/bin/env python
"""Direction B (pre-registered in the report, "方向 B"): conformalized quantile regression on gene-agnostic features
available at inference, leave-one-tissue-out, against the gene-agnostic Mondrian conformal on the same calibration."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.spatial import cKDTree
from sklearn.ensemble import HistGradientBoostingRegressor

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import istar_audit as ia  # noqa: E402
import phase0_audits as pa  # noqa: E402
import phase0_smoke as ps  # noqa: E402
import phase0_stats as st  # noqa: E402
import phase1_prototypes as pp  # noqa: E402
import phase1_transfer as pt  # noqa: E402

SIGMA = 50.0
N_TRAIN = 500_000
FEATURES = ["log_p", "log_seed_sd", "log_interp", "log_spot_near", "dist_near", "log_spot_sd", "inside_frac"]
TOP = 0.90


def roi_features(data, x0, y0, genes, cnts, spots):
    """Feature rows for one ROI in the (res, gene, sp) order of residual_table."""
    dens = cnts[genes].to_numpy(float) / (np.pi * ps.SPOT_RADIUS ** 2)
    r0, c0 = int(y0 / pp.SUPER_UM), int(x0 / pp.SUPER_UM)
    rr, cc = np.meshgrid(np.arange(r0, r0 + pp.NB8), np.arange(c0, c0 + pp.NB8), indexing="ij")
    seeds = ia.state_predictions(data / "istar", genes, rr.ravel(), cc.ravel())  # (seeds, 128*128, genes)
    interp = pp.interp_roi(data, genes, x0, y0)
    ins8 = pp.inside_fraction(data, x0, y0)
    tree = cKDTree(spots)
    parts = []
    for res in pp.RES:
        f = res // 8
        nb = pp.NB8 // f
        bc = np.stack(np.meshgrid(np.arange(nb), np.arange(nb), indexing="ij"), -1).reshape(-1, 2)
        centers = np.c_[x0 + (bc[:, 1] + 0.5) * res, y0 + (bc[:, 0] + 0.5) * res]
        dist, near = tree.query(centers)
        D = cKDTree(centers).sparse_distance_matrix(tree, 3 * SIGMA, output_type="coo_matrix")
        W = sp.csr_matrix((np.exp(-D.data ** 2 / (2 * SIGMA ** 2)), (D.row, D.col)), shape=(len(centers), len(spots)))
        W = sp.diags(1 / np.maximum(np.asarray(W.sum(1)).ravel(), 1e-12)) @ W
        mean, second = W @ dens, W @ dens ** 2
        spot_sd_all = np.sqrt(np.maximum(second - mean ** 2, 0))
        area = res ** 2
        inside_frac = pp.block(ins8, f) / f ** 2
        for k, g in enumerate(genes):
            sd_seed = np.stack([pp.block(seeds[i, :, k].reshape(pp.NB8, pp.NB8), f) for i in range(seeds.shape[0])]).std(0, ddof=1)
            spot_sd = spot_sd_all[:, k]
            parts.append(pd.DataFrame({"res_um": res, "gene": g, "sp": np.arange(nb * nb),
                                       "log_seed_sd": np.log1p(sd_seed),
                                       "log_interp": np.log1p(pp.block(interp[k], f)),
                                       "log_spot_near": np.log1p(dens[near, k] * area),
                                       "dist_near": dist, "log_spot_sd": np.log1p(spot_sd * area),
                                       "inside_frac": inside_frac}))
    return pd.concat(parts, ignore_index=True)


def section_table(name, data, formal, cache_dir):
    cache = cache_dir / f"features_{name}.parquet"
    if cache.exists():
        return pd.read_parquet(cache)
    res = pd.read_parquet(cache_dir.parent / "transfer" / f"residuals_{name}.parquet")
    genes = sorted(res.gene.unique())
    cnts = pd.read_csv(data / "istar" / "cnts.tsv", sep="\t", index_col=0)
    spots = pd.read_csv(data / "istar" / "spots.csv").set_index("spot").loc[cnts.index][["x_um", "y_um"]].to_numpy()
    rois = pd.read_csv(formal / "rois.csv").set_index("roi")
    parts = []
    for roi in res.roi.unique():
        feat = roi_features(data, rois.loc[roi, "x0"], rois.loc[roi, "y0"], genes, cnts, spots)
        parts.append(feat.assign(roi=roi))
        print(f"{name} {roi} features done", flush=True)
    feat = pd.concat(parts, ignore_index=True)
    out = res.merge(feat, on=["roi", "res_um", "gene", "sp"], how="left")
    assert out.log_seed_sd.notna().all()
    out["log_p"] = np.log1p(np.maximum(out.p, 0))
    out.to_parquet(cache)
    return out


def cqr(train, cal, test, rng):
    test = test.copy()
    test["q_lo"], test["q_hi"] = np.nan, np.nan
    for res in pp.RES:
        tr = train[train.res_um == res]
        tr = tr.iloc[rng.choice(len(tr), min(N_TRAIN, len(tr)), replace=False)]
        models = {}
        for name, q in (("q_lo", 0.05), ("q_hi", 0.95)):
            models[name] = HistGradientBoostingRegressor(loss="quantile", quantile=q, max_iter=300, learning_rate=0.05,
                                                         min_samples_leaf=200, random_state=0).fit(tr[FEATURES], tr.g)
        c = cal[cal.res_um == res]
        clo, chi = models["q_lo"].predict(c[FEATURES]), models["q_hi"].predict(c[FEATURES])
        m = (test.res_um == res).to_numpy()
        tlo, thi = models["q_lo"].predict(test.loc[m, FEATURES]), models["q_hi"].predict(test.loc[m, FEATURES])
        test.loc[m, "q_lo"], test.loc[m, "q_hi"] = tlo, thi
        score = np.maximum(clo - c.g.to_numpy(), c.g.to_numpy() - chi)
        for inside in (False, True):
            s = np.sort(score[(c.inside == inside).to_numpy()])
            k = int(np.ceil((len(s) + 1) * (1 - pp.ALPHA))) - 1
            mm = m & (test.inside == inside).to_numpy()
            Q = s[min(k, len(s) - 1)]
            test.loc[mm, "lo"] = np.maximum(test.loc[mm, "q_lo"] - Q, 0)
            test.loc[mm, "hi"] = test.loc[mm, "q_hi"] + Q
        print(f"  res {res} fitted", flush=True)
    test["covered"] = ((test.g >= test.lo) & (test.g <= test.hi)).astype(float)
    test["width"] = test.hi - test.lo
    return test


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--section", action="append", required=True, help="name=data_dir=formal_dir")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    tabs = {n: section_table(n, Path(d), Path(f), args.out) for n, d, f in (s.split("=") for s in args.section)}

    def split(t, role):
        return t[t.roi.str.startswith(role)].reset_index(drop=True)

    rng = np.random.default_rng(st.SEED)
    rows, verdict = [], {}
    for tgt in tabs:
        src = [n for n in tabs if n != tgt]
        train = pd.concat([split(tabs[n], "test") for n in src], ignore_index=True)
        cal = pd.concat([split(tabs[n], "calibration") for n in src], ignore_index=True)
        test = split(tabs[tgt], "test")
        print(f"target {tgt}", flush=True)
        ours = cqr(train, cal, test, rng)
        base = pt.gene_agnostic_conformal(cal, test)
        ours.to_parquet(args.out / f"cqr_{tgt}.parquet")
        tau = test.groupby(["gene", "res_um"]).g.transform(lambda v: np.quantile(v, TOP))
        pos = test.g > tau
        d = test[["roi", "gene", "res_um"]].copy()
        d["w_ratio"] = ours.width / np.maximum(base.width, 1e-12)
        cells = d.groupby(["roi", "gene", "res_um"]).w_ratio.mean().reset_index()
        cells["w_ratio_m1"] = cells.w_ratio - 1
        rec_all = {}
        for name, o in (("cqr", ours), ("baseline", base)):
            o = o.copy()
            o["rep"] = np.where(o.p >= 1, (o.width <= o.p).astype(float), np.nan)
            call = o.lo > tau
            o["fd"] = np.where(call, (~pos).astype(float), np.nan)
            o["tp"] = np.where(pos, call.astype(float), np.nan)
            for res in pp.RES:
                m = (o.res_um == res).to_numpy()
                n_calls = int(call[m].sum())
                rec = {"target": tgt, "method": name, "res_um": res,
                       **dict(zip(("coverage", "cov_lo", "cov_hi"), pa.boot(o, "covered", rng, res))),
                       "mean_width": o.width[m].mean(), "median_width": o.width[m].median(),
                       "reportable_p_ge_1": float(np.nanmean(o.rep[m])), "n_calls": n_calls,
                       "fdr": float((call[m] & ~pos[m]).sum() / max(n_calls, 1)),
                       "recall": float((call[m] & pos[m]).sum() / max(pos[m].sum(), 1))}
                if name == "cqr":
                    est, lo, hi = pa.boot(cells, "w_ratio_m1", rng, res)
                    rec |= {"width_ratio_m1": est, "wr_lo": lo, "wr_hi": hi}
                rows.append(rec)
                rec_all[(name, res)] = rec
        cov = ours.covered.mean()
        valid = bool(0.85 <= cov <= 0.95)
        verdict[tgt] = {"coverage": cov, "valid": valid,
                        "better": bool(valid and all(rec_all[("cqr", r)]["wr_hi"] < 0 for r in (16, 32)))}
    out = pd.DataFrame(rows)
    out.to_csv(args.out / "cqr_summary.csv", index=False)
    (args.out / "cqr_verdict.json").write_text(json.dumps(verdict, indent=2))
    pd.set_option("display.width", 250)
    print(out.round(3).to_string(index=False))
    print(json.dumps(verdict, indent=2))


if __name__ == "__main__":
    main()
