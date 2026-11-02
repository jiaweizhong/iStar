#!/usr/bin/env python
"""Phase 0 remaining audits on the formal-run ROIs and dense genes (pre-registered in the report, §3).

--audit core: Audit 3 (gaps not fixed), Moran's I constrained alternatives, Audit 4 bounds (H4).
--audit he:   H&E prior audit (H3), morphology-consistency constraint, H&E registration check.
"""
import argparse
import json
import multiprocessing as mp
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
import tifffile
from scipy.ndimage import sobel
from scipy.optimize import linprog
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parent))
import phase0_formal as pf  # noqa: E402
import phase0_smoke as ps  # noqa: E402
import phase0_stats as st  # noqa: E402

MAIN_RES = (32, 16, 8)
DENSE = ("marker", "high", "spatially_variable")
N_BOUND_INSIDE, N_BOUND_GAP = 8, 4
MORAN_STEP = 0.05
TOL = 1e-6
HE_LEVEL = 1
HE_STEP_UM = 2.0
RIDGE = 1.0
# Ruifrok & Johnston stain vectors (rows: hematoxylin, eosin, DAB)
RGB_FROM_HED = np.array([[0.65, 0.70, 0.29], [0.07, 0.99, 0.11], [0.27, 0.57, 0.78]])
HED_FROM_RGB = np.linalg.inv(RGB_FROM_HED / np.linalg.norm(RGB_FROM_HED, axis=1, keepdims=True))
METRICS = ("rel_l1", "nrmse", "ssim", "topk_overlap")


# ---------------------------------------------------------------- shared setup and LP helpers

def setup(data, formal_dir):
    genes, gene_all, x, y, _ = ps.load_transcripts(data / "outs")
    G = len(genes)
    rois = pd.read_csv(formal_dir / "rois.csv")
    panel = pd.read_csv(formal_dir / "genes.csv")
    panel = panel[panel.stratum.isin(DENSE)].reset_index(drop=True)
    crops = {r.roi: ps.crop(gene_all, x, y, (r.x0, r.y0)) for r in rois.itertuples()}
    centers = ps.spot_centers(ps.ROI_SIZE)
    lab = ps.spot_raster(centers, ps.ROI_SIZE)
    m = len(centers)
    ops = {res: ps.aggregation_operator(lab, res, m) for res in MAIN_RES}
    cal_ids = rois.roi[rois.role == "calibration"].tolist()
    cal_Y = [ps.spot_counts(*crops[r], lab, m, G) for r in cal_ids]
    calib, moran_range, cal_maps = {}, {}, {}
    for res in MAIN_RES:
        pairs, D = ps.grid_edges(ps.ROI_SIZE // res)
        maps = [ps.superpixel_maps(*crops[r], res, G) for r in cal_ids]
        calib[res] = pf.pooled_calibration(maps, cal_Y, ops[res], D, panel.code)
        moran_range[res] = {c: (min(ps.morans_i(mp_[c], pairs) for mp_ in maps),
                                max(ps.morans_i(mp_[c], pairs) for mp_ in maps)) for c in panel.code}
        cal_maps[res] = {c: [mp_[c] for mp_ in maps] for c in panel.code}
    return {"G": G, "rois": rois, "panel": panel, "crops": crops, "lab": lab, "m": m, "ops": ops,
            "calib": calib, "moran_range": moran_range, "cal_maps": cal_maps, "cal_ids": cal_ids,
            "test_ids": rois.roi[rois.role == "test"].tolist(), "spot_frac": float((lab >= 0).mean())}


def feasible_set(A, y, eps, D, g, measured, upper, tau, gaps_fixed):
    """|Ax-y|<=eps, 0<=x<=upper, TV(x)<=tau over variables [x, t]; gaps optionally fixed to x_GT."""
    n, m, E = g.size, A.shape[0], D.shape[0]
    Z, eye = sp.csr_matrix((m, E)), sp.identity(E, format="csr")
    A_ub = sp.vstack([sp.hstack([A, Z]), sp.hstack([-A, Z]), sp.hstack([D, -eye]), sp.hstack([-D, -eye]),
                      sp.hstack([sp.csr_matrix((1, n)), sp.csr_matrix(np.ones((1, E)))])], format="csr")
    b_ub = np.r_[y + eps, eps - y, np.zeros(2 * E), tau]
    lo, hi = np.zeros(n + E), np.r_[np.full(n, upper), np.full(E, np.inf)]
    if gaps_fixed:
        lo[:n][~measured] = hi[:n][~measured] = g[~measured]
    return A_ub, b_ub, lo, hi


def with_l1(fs, p, cover, measured, radius=None):
    """Add d_j >= |x_j - p_j| on measured superpixels, optionally sum(cover * d) <= radius."""
    A_ub, b_ub, lo, hi = fs
    N, idx = len(lo), np.flatnonzero(measured)
    k = idx.size
    S, eye = sp.csr_matrix((np.ones(k), (np.arange(k), idx)), shape=(k, N)), sp.identity(k, format="csr")
    rows = [sp.hstack([A_ub, sp.csr_matrix((A_ub.shape[0], k))]), sp.hstack([S, -eye]), sp.hstack([-S, -eye])]
    b = [b_ub, p[idx], -p[idx]]
    if radius is not None:
        rows.append(sp.hstack([sp.csr_matrix((1, N)), sp.csr_matrix(cover[idx][None, :])]))
        b.append([radius])
    return sp.vstack(rows, format="csr"), np.concatenate(b), np.r_[lo, np.zeros(k)], np.r_[hi, np.full(k, np.inf)]


def solve(fs, c_head):
    A_ub, b_ub, lo, hi = fs
    c = np.r_[c_head, np.zeros(len(lo) - len(c_head))]
    return linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=np.c_[lo, hi], method="highs")


def satisfies(x, A, y, eps, D, upper, tau, measured):
    return bool((np.abs(A @ x - y) <= eps + TOL).all() and (x >= -TOL).all()
                and (x[measured] <= upper + TOL).all() and np.abs(D @ x).sum() <= tau + TOL * max(tau, 1))


def inside_metrics(x, ref, cover, nb, measured, pairs, D, A, y, eps, support="inside"):
    mask = measured if support == "inside" else ~measured
    row = ps.compare(x, ref, cover, nb, {support: mask}, pairs, D, A, y, eps)[0]
    return {k: row.get(k, np.nan) for k in (*METRICS, "spot_within_eps", "moran_x")}


def substantial(row, fl):
    if any(np.isnan(row.get(k, np.nan)) for k in ("ssim", "topk_overlap", "nrmse")):
        return np.nan
    return float((fl["ssim"] - row["ssim"] >= ps.SUBSTANTIAL) or (fl["topk_overlap"] - row["topk_overlap"] >= ps.SUBSTANTIAL)
                 or (row["nrmse"] >= (1 + ps.SUBSTANTIAL) * fl["nrmse"]))


def roi_context(job_data, G, lab, m):
    Y = ps.spot_counts(*job_data, lab, m, G)
    half = np.random.default_rng(ps.SEED).random(job_data[0].size) < 0.5
    return Y, tuple(a[half] for a in job_data), tuple(a[~half] for a in job_data)


def uniform_prediction(A, y, cover, measured, mass_per_superpixel):
    """No-prior baseline: spread each spot's count evenly over its superpixels; gaps get the mean density."""
    primary = np.asarray(A.T.tocsr().argmax(axis=1)).ravel()
    spot_cover = np.bincount(primary[measured], weights=cover[measured], minlength=A.shape[0])
    xhat = np.full(cover.size, mass_per_superpixel)
    xhat[measured] = y[primary[measured]] / np.maximum(spot_cover[primary[measured]], 1e-12)
    return xhat


# ---------------------------------------------------------------- core audits: gaps, Moran, bounds

def run_core(job):
    roi, roi_idx, data, ctx = job
    G, lab, m, panel = ctx["G"], ctx["lab"], ctx["m"], ctx["panel"]
    Y, h1, h2 = roi_context(data, G, lab, m)
    rng = np.random.default_rng([ps.SEED, roi_idx])
    gaps, moran, bounds, floor = [], [], [], []
    for res in MAIN_RES:
        A, nb = ctx["ops"][res], ps.ROI_SIZE // res
        n = nb * nb
        cover = np.asarray(A.sum(axis=0)).ravel()
        measured = cover > 0
        pairs, D = ps.grid_edges(nb)
        maps, maps_h1, maps_h2 = (ps.superpixel_maps(*d, res, G) for d in (data, h1, h2))
        kappa, upper, rho = ctx["calib"][res]
        for row in panel.itertuples():
            c = row.code
            g, yv = maps[c], Y[c]
            eps, u, tau = kappa[c] * np.sqrt(yv + 1), upper[c], rho[c] * yv.sum() / ctx["spot_frac"]
            key = {"roi": roi, "res_um": res, "gene": row.gene, "stratum": row.stratum}
            for support in ("inside", "gap"):
                fl = inside_metrics(maps_h1[c], maps_h2[c], cover, nb, measured, pairs, D, A, A @ maps_h2[c],
                                    np.zeros(m), support)
                floor.append({**key, "support": support, **{k: fl[k] for k in METRICS}})
            fl_in, fl_gap = floor[-2], floor[-1]

            # Moran's I: blend the main alternative toward x_GT until Moran's I is in the calibration range
            s = ps.push_signs(A, g, measured)
            fs_fixed = feasible_set(A, yv, eps, D, g, measured, u, tau, gaps_fixed=True)
            r0 = solve(fs_fixed, -s * cover)
            lo_i, hi_i = ctx["moran_range"][res][c]
            rec = {**key, "moran_lo": lo_i, "moran_hi": hi_i, "moran_gt": ps.morans_i(g, pairs), "status": r0.status}
            if r0.status == 0:
                x_alt, lam = r0.x[:n], np.nan
                for step in np.arange(0, 1 + 1e-9, MORAN_STEP):
                    x_lam = (1 - step) * x_alt + step * g
                    if lo_i <= ps.morans_i(x_lam, pairs) <= hi_i:
                        lam = step
                        break
                rec["lambda"] = lam
                if not np.isnan(lam):
                    met = inside_metrics(x_lam, g, cover, nb, measured, pairs, D, A, yv, eps)
                    rec.update(met, feasible=satisfies(x_lam, A, yv, eps, D, u, tau, measured),
                               substantial=substantial(met, fl_in))
            moran.append(rec)

            # Audit 3: gaps free within [0, upper], pushed away from x_GT as well
            fs_free = feasible_set(A, yv, eps, D, g, measured, u, tau, gaps_fixed=False)
            s_gap = np.where(g <= g[~measured].mean(), 1.0, -1.0) * ~measured
            r3 = solve(fs_free, -(s * cover + s_gap))
            for support, fl in (("inside", fl_in), ("gap", fl_gap)):
                rec = {**key, "support": support, "status": r3.status}
                if r3.status == 0:
                    met = inside_metrics(r3.x[:n], g, cover, nb, measured, pairs, D, A, yv, eps, support)
                    rec.update(met, substantial=substantial(met, fl))
                gaps.append(rec)

            # Audit 4: min / max of sampled superpixels over the gaps-free feasible set
            xhat = uniform_prediction(A, yv, cover, measured, yv.sum() / ctx["spot_frac"] / n)
            pts = np.r_[rng.choice(np.flatnonzero(measured), N_BOUND_INSIDE, replace=False),
                        rng.choice(np.flatnonzero(~measured), N_BOUND_GAP, replace=False)]
            for j in pts:
                e = np.zeros(n)
                e[j] = 1.0
                r_lo, r_hi = solve(fs_free, e), solve(fs_free, -e)
                ok = r_lo.status == 0 and r_hi.status == 0
                bounds.append({**key, "superpixel": int(j), "support": "inside" if measured[j] else "gap",
                               "cover": cover[j], "gt": g[j], "upper": u, "xhat": xhat[j],
                               "lo": r_lo.x[j] if ok else np.nan, "hi": r_hi.x[j] if ok else np.nan,
                               "status_lo": r_lo.status, "status_hi": r_hi.status})
    return gaps, moran, bounds, floor


# ---------------------------------------------------------------- H&E prior audit

def load_he(data):
    with tifffile.TiffFile(next(data.glob("*he_image.ome.tif"))) as tf:
        img = tf.series[0].levels[HE_LEVEL].asarray()
        scale = tf.series[0].levels[0].shape[1] / img.shape[1]
    M = np.loadtxt(next(data.glob("*he_imagealignment.csv")), delimiter=",")
    pixel = json.loads((data / "outs" / "experiment.xenium").read_text())["pixel_size"]
    return img, np.linalg.inv(M), scale, pixel


def sample_he(he, origin):
    """RGB on a 2 um grid over the ROI in Xenium um (row = y), nearest neighbour; NaN outside the image."""
    img, Minv, scale, pixel = he
    k = int(ps.ROI_SIZE / HE_STEP_UM)
    c = (np.arange(k) + 0.5) * HE_STEP_UM
    X, Yg = np.meshgrid(origin[0] + c, origin[1] + c)
    u, v, _ = Minv @ np.stack([X.ravel() / pixel, Yg.ravel() / pixel, np.ones(X.size)])
    ui, vi = np.round(u / scale).astype(int), np.round(v / scale).astype(int)
    ok = (ui >= 0) & (vi >= 0) & (ui < img.shape[1]) & (vi < img.shape[0])
    out = np.full((X.size, 3), np.nan)
    out[ok] = img[vi[ok], ui[ok]]
    return out.reshape(k, k, 3)


def reinhard(rgb, mu, sd):
    m_, s_ = np.nanmean(rgb, axis=(0, 1)), np.nanstd(rgb, axis=(0, 1))
    return np.clip((rgb - m_) / np.maximum(s_, 1e-6) * sd + mu, 0, 255)


def pixel_channels(rgb):
    od = -np.log10(np.clip(rgb, 1, 255) / 255)
    hed = od @ HED_FROM_RGB
    h = hed[..., 0]
    grad = np.hypot(sobel(np.nan_to_num(h), 0), sobel(np.nan_to_num(h), 1))
    grad[np.isnan(h)] = np.nan
    return {"h": h, "e": hed[..., 1], "grad": grad, "r": rgb[..., 0] / 255, "g": rgb[..., 1] / 255,
            "b": rgb[..., 2] / 255}


def superpixel_features(ch, res, nuc_thr):
    """Block means of H&E channels per superpixel, shape (n, 8)."""
    b = int(res / HE_STEP_UM)
    k = ch["h"].shape[0] // b

    def block(a):
        return np.nanmean(a.reshape(k, b, k, b).transpose(0, 2, 1, 3).reshape(k * k, b * b), axis=1)

    h_mean = block(ch["h"])
    nuc = np.where(np.isnan(ch["h"]), np.nan, (ch["h"] > nuc_thr).astype(float))
    return np.column_stack([h_mean, block(ch["e"]), np.sqrt(np.maximum(block(ch["h"] ** 2) - h_mean ** 2, 0)),
                            block(nuc), block(ch["grad"]), block(ch["r"]), block(ch["g"]), block(ch["b"])])


def ridge_fit(Xs, ys):
    X, y = np.vstack(Xs), np.concatenate(ys)
    mu, sd = np.nanmean(X, axis=0), np.nanstd(X, axis=0) + 1e-9
    Z = np.c_[np.ones(len(X)), np.nan_to_num((X - mu) / sd)]
    beta = np.linalg.solve(Z.T @ Z + RIDGE * np.eye(Z.shape[1]), Z.T @ y)
    return mu, sd, beta


def ridge_predict(model, X):
    mu, sd, beta = model
    return np.maximum(np.c_[np.ones(len(X)), np.nan_to_num((X - mu) / sd)] @ beta, 0)


def he_priors(ctx, he, cells_xy):
    """Registration QC, per-(ROI, res, gene) priors for each variant, and morphology radii from cal-ROI leave-one-out."""
    rois, panel = ctx["rois"], ctx["panel"]
    cal_ids, test_ids = ctx["cal_ids"], ctx["test_ids"]
    rgb = {r.roi: sample_he(he, (r.x0, r.y0)) for r in rois.itertuples()}
    wrong = {}
    for r in rois[rois.role == "test"].itertuples():
        for dx, dy in ((ps.ROI_SIZE, 0), (-ps.ROI_SIZE, 0), (0, ps.ROI_SIZE), (0, -ps.ROI_SIZE)):
            cand = sample_he(he, (r.x0 + dx, r.y0 + dy))
            if np.isnan(cand[..., 0]).mean() < 0.5:
                wrong[r.roi] = cand
                break
    cal_px = np.concatenate([rgb[r].reshape(-1, 3) for r in cal_ids])
    mu, sd = np.nanmean(cal_px, axis=0), np.nanstd(cal_px, axis=0)
    pipelines = {
        "orig": ({k: pixel_channels(v) for k, v in rgb.items()}, {k: pixel_channels(v) for k, v in wrong.items()}),
        "norm": ({k: pixel_channels(reinhard(v, mu, sd)) for k, v in rgb.items()}, {}),
    }
    nuc_thr = {name: np.nanpercentile(np.concatenate([ch[r]["h"].ravel() for r in cal_ids]), 75)
               for name, (ch, _) in pipelines.items()}

    qc = []
    for r in rois.itertuples():
        f = superpixel_features(pipelines["orig"][0][r.roi], 32, nuc_thr["orig"])[:, 3]
        cx, cy = cells_xy[:, 0] - r.x0, cells_xy[:, 1] - r.y0
        keep = (cx >= 0) & (cy >= 0) & (cx < ps.ROI_SIZE) & (cy < ps.ROI_SIZE)
        dens = np.bincount((cy[keep] // 32).astype(int) * 32 + (cx[keep] // 32).astype(int), minlength=1024)
        ok = ~np.isnan(f)
        qc.append({"roi": r.roi, "pearson_nuclear_vs_cells_32um": float(np.corrcoef(f[ok], dens[ok])[0, 1]),
                   "frac_outside_he": float(np.isnan(f).mean())})

    priors, radius = {}, {}
    for res in MAIN_RES:
        feats = {name: {r: superpixel_features(ch[r], res, nuc_thr[name]) for r in ch}
                 for name, (ch, _) in pipelines.items()}
        wrong_feats = {r: superpixel_features(ch, res, nuc_thr["orig"]) for r, ch in pipelines["orig"][1].items()}
        A = ctx["ops"][res]
        cover = np.asarray(A.sum(axis=0)).ravel()
        measured = cover > 0
        for c in panel.code:
            ys = ctx["cal_maps"][res][c]
            models = {name: ridge_fit([feats[name][r] for r in cal_ids], ys) for name in pipelines}
            ratios = []
            for k in range(len(cal_ids)):
                keep = [i for i in range(len(cal_ids)) if i != k]
                loo = ridge_fit([feats["orig"][cal_ids[i]] for i in keep], [ys[i] for i in keep])
                p = ridge_predict(loo, feats["orig"][cal_ids[k]])
                g = ys[k]
                ratios.append((cover * np.abs(g - p))[measured].sum() / max((cover * g)[measured].sum(), 1e-12))
            radius[(res, c)] = max(ratios)
            for r in test_ids:
                perm = np.random.default_rng([ps.SEED, res, c]).permutation(len(feats["orig"][r]))
                priors[(r, res, c)] = {
                    "he": ridge_predict(models["orig"], feats["orig"][r]),
                    "shuffled": ridge_predict(models["orig"], feats["orig"][r][perm]),
                    "wrong_region": ridge_predict(models["orig"], wrong_feats[r]),
                    "stain_norm": ridge_predict(models["norm"], feats["norm"][r]),
                }
    return pd.DataFrame(qc), priors, radius


def run_he(job):
    roi, data, ctx, priors, radius = job
    G, lab, m, panel = ctx["G"], ctx["lab"], ctx["m"], ctx["panel"]
    Y, h1, h2 = roi_context(data, G, lab, m)
    acc, sens, morph = [], [], []
    for res in MAIN_RES:
        A, nb = ctx["ops"][res], ps.ROI_SIZE // res
        n = nb * nb
        cover = np.asarray(A.sum(axis=0)).ravel()
        measured = cover > 0
        pairs, D = ps.grid_edges(nb)
        maps, maps_h1, maps_h2 = (ps.superpixel_maps(*d, res, G) for d in (data, h1, h2))
        kappa, upper, rho = ctx["calib"][res]
        for row in panel.itertuples():
            c = row.code
            g, yv = maps[c], Y[c]
            eps, u, tau = kappa[c] * np.sqrt(yv + 1), upper[c], rho[c] * yv.sum() / ctx["spot_frac"]
            key = {"roi": roi, "res_um": res, "gene": row.gene, "stratum": row.stratum}
            fl = inside_metrics(maps_h1[c], maps_h2[c], cover, nb, measured, pairs, D, A, A @ maps_h2[c], np.zeros(m))
            fs = feasible_set(A, yv, eps, D, g, measured, u, tau, gaps_fixed=True)
            variants = {**priors[(roi, res, c)],
                        "uniform": uniform_prediction(A, yv, cover, measured, yv.sum() / ctx["spot_frac"] / n)}
            sols = {}
            for name, p in variants.items():
                lp = with_l1(fs, p, cover, measured)
                r = solve(lp, np.r_[np.zeros(len(fs[2])), cover[measured]])
                rec = {**key, "prior": name, "status": r.status}
                if r.status == 0:
                    sols[name] = r.x[:n]
                    met = inside_metrics(sols[name], g, cover, nb, measured, pairs, D, A, yv, eps)
                    rec.update(met, substantial_vs_truth=substantial(met, fl))
                acc.append(rec)
            for name in ("shuffled", "wrong_region", "stain_norm", "uniform"):
                rec = {**key, "contrast": f"he_vs_{name}"}
                if "he" in sols and name in sols:
                    met = inside_metrics(sols[name], sols["he"], cover, nb, measured, pairs, D, A, yv, eps)
                    rec.update(met, substantial=substantial(met, fl))
                sens.append(rec)

            p = variants["he"]
            rad = radius[(res, c)] * yv.sum()
            lp = with_l1(fs, p, cover, measured, radius=rad)
            s = ps.push_signs(A, g, measured)
            r = solve(lp, -s * cover)
            gt_ratio = (cover * np.abs(g - p))[measured].sum() / max((cover * g)[measured].sum(), 1e-12)
            rec = {**key, "status": r.status, "radius_ratio": radius[(res, c)], "gt_ratio": gt_ratio}
            if r.status == 0:
                met = inside_metrics(r.x[:n], g, cover, nb, measured, pairs, D, A, yv, eps)
                rec.update(met, substantial=substantial(met, fl))
            morph.append(rec)
    return acc, sens, morph


# ---------------------------------------------------------------- summaries against the pre-registered rules

def boot(df, value, rng, res=None):
    sub = df if res is None else df[df.res_um == res]
    M = sub.pivot_table(index="roi", columns="gene", values=value, aggfunc="mean")
    if M.empty:
        return np.nan, np.nan, np.nan
    return st.two_way_bootstrap(M.to_numpy(float), rng)


def summarize_core(out, label, rng):
    gaps, moran, bounds = (pd.read_csv(out / f) for f in ("gaps.csv", "moran.csv", "bounds.csv"))
    rows = []

    def add(name, est_lo_hi, res="all"):
        rows.append({"run": label, "quantity": name, "res_um": res, "estimate": est_lo_hi[0],
                     "ci_lo": est_lo_hi[1], "ci_hi": est_lo_hi[2]})

    moran = moran.reindex(columns=[*moran.columns.union(["feasible", "substantial"])])
    moran["substantial_ok"] = moran.substantial.where(moran.feasible.fillna(False).astype(bool))
    for res in MAIN_RES:
        add("moran_frac_substantial", boot(moran, "substantial_ok", rng, res), res)
        add("moran_frac_substantial_worst", boot(moran.assign(v=moran.substantial_ok.fillna(0)), "v", rng, res), res)
        for support in ("inside", "gap"):
            g_ = gaps[gaps.support == support]
            add(f"gaps_{support}_rel_l1", boot(g_, "rel_l1", rng, res), res)
            add(f"gaps_{support}_frac_substantial", boot(g_, "substantial", rng, res), res)
    b = bounds.dropna(subset=["lo", "hi"]).copy()
    b["covered"] = ((b["gt"] >= b.lo - 1e-6) & (b["gt"] <= b.hi + 1e-6)).astype(float)
    b["u_norm"] = (b.hi - b.lo) / b["upper"]
    b["err"] = np.abs(b.xhat - b["gt"])
    for support in ("inside", "gap"):
        add(f"bounds_{support}_coverage", boot(b[b.support == support], "covered", rng))
        add(f"bounds_{support}_median_u_norm", (b[b.support == support].u_norm.median(), np.nan, np.nan))
    sp_rows = [{"roi": k[0], "res_um": k[1], "gene": k[2],
                "rho": spearmanr(v.hi - v.lo, v.err).statistic if v.err.nunique() > 1 and (v.hi - v.lo).nunique() > 1 else np.nan}
               for k, v in b.groupby(["roi", "res_um", "gene"])]
    add("bounds_spearman_U_vs_uniform_error", boot(pd.DataFrame(sp_rows), "rho", rng))
    return pd.DataFrame(rows), {
        "moran_dense_lo_ge_0.5": all(r["ci_lo"] >= 0.5 for r in rows if r["quantity"] == "moran_frac_substantial"),
        "h4_coverage_ge_0.9": all(r["estimate"] >= 0.9 for r in rows if r["quantity"].endswith("_coverage")),
        "h4_inside_median_u_le_0.5": next(r for r in rows if r["quantity"] == "bounds_inside_median_u_norm")["estimate"] <= 0.5,
        "h4_spearman_lo_gt_0": next(r for r in rows if r["quantity"] == "bounds_spearman_U_vs_uniform_error")["ci_lo"] > 0,
    }


def summarize_he(out, rng):
    acc, sens, morph, qc = (pd.read_csv(out / f) for f in ("he_accuracy.csv", "he_sensitivity.csv",
                                                             "he_morph.csv", "he_qc.csv"))
    rows = []

    def add(name, v, res):
        rows.append({"quantity": name, "res_um": res, "estimate": v[0], "ci_lo": v[1], "ci_hi": v[2]})

    for res in MAIN_RES:
        for contrast in sens.contrast.unique():
            add(f"h3_frac_substantial_{contrast}", boot(sens[sens.contrast == contrast], "substantial", rng, res), res)
        for prior in acc.prior.unique():
            add(f"accuracy_rel_l1_{prior}", boot(acc[acc.prior == prior], "rel_l1", rng, res), res)
        add("morph_frac_substantial", boot(morph, "substantial", rng, res), res)
        add("morph_frac_substantial_worst", boot(morph.assign(v=morph.substantial.fillna(0)), "v", rng, res), res)
    rows = pd.DataFrame(rows)

    def lo(q, res):
        return rows[(rows.quantity == q) & (rows.res_um == res)].ci_lo.iloc[0]

    return rows, {
        "registration_all_r_gt_0.3": bool((qc.pearson_nuclear_vs_cells_32um > 0.3).all()),
        "h3_he_vs_shuffled_8um_lo_ge_0.5": lo("h3_frac_substantial_he_vs_shuffled", 8) >= 0.5,
        "morph_dense_lo_ge_0.5": all(lo("morph_frac_substantial", r) >= 0.5 for r in MAIN_RES),
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data", type=Path, required=True)
    ap.add_argument("--formal", type=Path, required=True, help="formal run dir with rois.csv and genes.csv")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--audit", choices=("core", "he"), required=True)
    ap.add_argument("--summarize-only", action="store_true", help="recompute summary from saved CSVs")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()
    label = args.formal.name
    rng = np.random.default_rng(st.SEED)
    if args.summarize_only:
        summary, verdict = summarize_core(args.out, label, rng) if args.audit == "core" else summarize_he(args.out, rng)
        summary.to_csv(args.out / "summary.csv", index=False)
        (args.out / "verdict.json").write_text(json.dumps(verdict, indent=2, default=str))
        print(summary.round(3).to_string(index=False))
        print(json.dumps(verdict, indent=2, default=str))
        return
    ctx = setup(args.data, args.formal)
    pool_kw = {"max_workers": len(ctx["test_ids"]), "mp_context": mp.get_context("fork")}
    shared = {k: v for k, v in ctx.items() if k != "crops"}

    if args.audit == "core":
        jobs = [(r, i, ctx["crops"][r], shared) for i, r in enumerate(ctx["test_ids"])]
        with ProcessPoolExecutor(**pool_kw) as pool:
            results = list(pool.map(run_core, jobs))
        for i, name in enumerate(("gaps", "moran", "bounds", "floor")):
            pd.DataFrame([row for res in results for row in res[i]]).to_csv(args.out / f"{name}.csv", index=False)
        summary, verdict = summarize_core(args.out, label, rng)
    else:
        cells = pd.read_parquet(args.data / "outs" / "cells.parquet", columns=["x_centroid", "y_centroid"])
        qc, priors, radius = he_priors(ctx, load_he(args.data), cells.to_numpy())
        qc.to_csv(args.out / "he_qc.csv", index=False)
        print(qc.round(3).to_string(index=False))
        jobs = [(r, ctx["crops"][r], shared, {k: v for k, v in priors.items() if k[0] == r}, radius)
                for r in ctx["test_ids"]]
        with ProcessPoolExecutor(**pool_kw) as pool:
            results = list(pool.map(run_he, jobs))
        for i, name in enumerate(("he_accuracy", "he_sensitivity", "he_morph")):
            pd.DataFrame([row for res in results for row in res[i]]).to_csv(args.out / f"{name}.csv", index=False)
        summary, verdict = summarize_he(args.out, rng)

    summary.to_csv(args.out / "summary.csv", index=False)
    verdict = {**verdict, "runtime_s": round(time.perf_counter() - t0, 1)}
    (args.out / "verdict.json").write_text(json.dumps(verdict, indent=2, default=str))
    pd.set_option("display.width", 200)
    print(summary.round(3).to_string(index=False))
    print(json.dumps(verdict, indent=2, default=str))


if __name__ == "__main__":
    main()
