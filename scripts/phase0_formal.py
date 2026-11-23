#!/usr/bin/env python
"""Phase 0 formal run (protocol §5, §13): five typed test ROIs x 37 genes on one Xenium section.

Reuses the frozen smoke-test pipeline (phase0_smoke.py) and adds the pre-registered ROI and
gene selection, calibration pooled over three calibration ROIs, and the two layout
sensitivities. All rules are frozen in reference/iStar-Identifiability-Phase0-实验记录.md §4.1.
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

sys.path.insert(0, str(Path(__file__).resolve().parent))
import phase0_smoke as ps  # noqa: E402

BIN = 64
TEST_TYPES = ("high_density", "low_density", "boundary", "homogeneous", "heterogeneous")
CAL_QUANTILES = (0.25, 0.50, 0.75)
LOW_DENSITY_QUANTILE = 0.10
BOUNDARY_RANGE = (0.5, 0.8)
N_PER_STRATUM = 8
EQUAL = False  # R5: equal expected spot counts A x' = A x, x' <= max x, TV(x') <= TV(x), +upper+TV only
FPLUS = False  # R4: relax eps, upper, tau to the truth's own values (truth-compatible set F+), +upper+TV only


def window_features(x, y, cell_xy, cell_cluster):
    """Tissue fraction, transcript count and cell-composition entropy for every 1024 um window on the 64 um grid."""
    ok = (x >= 0) & (y >= 0)
    ix, iy = (x[ok] // BIN).astype(int), (y[ok] // BIN).astype(int)
    nx, ny = ix.max() + 1, iy.max() + 1
    H = np.bincount(iy * nx + ix, minlength=nx * ny).reshape(ny, nx)
    tissue = H >= 0.25 * np.median(H[H > 0])
    k = ps.ROI_SIZE // BIN

    def window_sum(a):
        c = np.pad(a.cumsum(0).cumsum(1), ((1, 0), (1, 0)) + ((0, 0),) * (a.ndim - 2))
        return c[k:, k:] - c[:-k, k:] - c[k:, :-k] + c[:-k, :-k]

    codes, _ = pd.factorize(cell_cluster)
    cx, cy = (cell_xy[:, 0] // BIN).astype(int), (cell_xy[:, 1] // BIN).astype(int)
    keep = (cx >= 0) & (cy >= 0) & (cx < nx) & (cy < ny)
    C = codes.max() + 1
    comp = np.bincount((cy[keep] * nx + cx[keep]) * C + codes[keep], minlength=ny * nx * C).reshape(ny, nx, C)
    comp = window_sum(comp).astype(float)
    n_cells = comp.sum(-1)
    p = comp / np.maximum(n_cells, 1)[..., None]
    entropy = -(np.where(p > 0, p * np.log(np.where(p > 0, p, 1)), 0)).sum(-1)

    a, b = np.indices(n_cells.shape)
    return pd.DataFrame({"x0": (b * BIN).ravel().astype(float), "y0": (a * BIN).ravel().astype(float),
                         "tissue_frac": (window_sum(tissue.astype(int)) / k ** 2).ravel(),
                         "n_tx": window_sum(H).ravel(), "n_cells": n_cells.ravel().astype(int),
                         "entropy": entropy.ravel()})


def select_rois(feat, exclude):
    """Greedy, non-overlapping ROI choice following the frozen rules (§4.1)."""
    chosen = []
    full = feat[feat.tissue_frac == 1]
    if full.empty:
        raise RuntimeError("no window is fully covered by tissue")

    def free(df):
        mask = np.ones(len(df), bool)
        for x0, y0 in [*exclude, *[(r["x0"], r["y0"]) for r in chosen]]:
            mask &= ~((np.abs(df.x0 - x0) < ps.ROI_SIZE) & (np.abs(df.y0 - y0) < ps.ROI_SIZE)).to_numpy()
        if not mask.any():
            raise RuntimeError("ran out of non-overlapping candidate windows")
        return df[mask]

    def closest(df, col, target):
        return df.loc[(df[col] - target).abs().idxmin()]

    rules = {
        "high_density": lambda: free(full).nlargest(1, "n_tx").iloc[0],
        "low_density": lambda: closest(free(full), "n_tx", full.n_tx.quantile(LOW_DENSITY_QUANTILE)),
        "boundary": lambda: closest(
            free(feat[feat.tissue_frac.between(*BOUNDARY_RANGE)]), "n_tx",
            feat[feat.tissue_frac.between(*BOUNDARY_RANGE)].n_tx.median()),
        "homogeneous": lambda: free(full).nsmallest(1, "entropy").iloc[0],
        "heterogeneous": lambda: free(full).nlargest(1, "entropy").iloc[0],
    }
    for roi_type in TEST_TYPES:
        chosen.append({**rules[roi_type]().to_dict(), "role": "test", "roi_type": roi_type})
    for q in CAL_QUANTILES:
        chosen.append({**closest(free(full), "n_tx", full.n_tx.quantile(q)).to_dict(),
                       "role": "calibration", "roi_type": f"cal_q{int(q * 100)}"})
    rois = pd.DataFrame(chosen)
    rois.insert(0, "roi", [f"{r}_{t}" for r, t in zip(rois.role, rois.roi_type)])
    return rois


def select_genes(genes, cal_sets, markers):
    """Markers plus 8 high / medium / sparse / spatially variable genes from the pooled calibration ROIs."""
    G = len(genes)
    counts = sum(np.bincount(g, minlength=G) for g, _, _ in cal_sets)
    per_roi = counts / len(cal_sets)
    pairs, _ = ps.grid_edges(ps.ROI_SIZE // 32)
    moran = np.mean([[ps.morans_i(v, pairs) for v in ps.superpixel_maps(*s, 32, G)] for s in cal_sets], axis=0)

    missing = [m for m in markers if m not in genes]
    if missing:
        raise ValueError(f"marker genes not in panel: {missing}")
    strata = {int(np.flatnonzero(genes == m)[0]): "marker" for m in markers}
    order = [k for k in np.argsort(-counts, kind="stable") if counts[k] > 0 and k not in strata]
    mid = len(order) // 2
    for stratum, cand in (("high", order[:N_PER_STRATUM]),
                          ("medium", order[mid - N_PER_STRATUM // 2:mid + N_PER_STRATUM // 2]),
                          ("sparse", [k for k in order if per_roi[k] >= 100][-N_PER_STRATUM:])):
        for k in cand:
            strata.setdefault(int(k), stratum)
    svg = [k for k in order if per_roi[k] >= 500 and k not in strata]
    for k in sorted(svg, key=lambda k: -moran[k])[:N_PER_STRATUM]:
        strata[int(k)] = "spatially_variable"
    return pd.DataFrame([{"stratum": s, "gene": genes[k], "code": k, "cal_count_per_roi": per_roi[k],
                          "cal_moran_i_32um": moran[k]} for k, s in strata.items()])


def center_operator(lab, res, m):
    """Center assignment: superpixel j belongs to spot i (weight 1) if its center lies inside spot i."""
    f = int(round(res / ps.FINE))
    nb = lab.shape[0] // f
    center_lab = lab[f // 2::f, f // 2::f].ravel()
    j = np.flatnonzero(center_lab >= 0)
    return sp.csr_matrix((np.ones(j.size), (center_lab[j], j)), shape=(m, nb * nb))


def pooled_calibration(cal_maps, cal_Y, A, D, codes):
    """Per-gene kappa from residuals pooled over calibration ROIs; upper bound and TV-per-mass take the max."""
    kappa, upper, rho = {}, {}, {}
    for c in codes:
        resid = np.concatenate([np.abs(A @ maps[c] - Y[c]) / np.sqrt(Y[c] + 1) for maps, Y in zip(cal_maps, cal_Y)])
        kappa[c] = float(np.quantile(resid, ps.EPS_QUANTILE))
        upper[c] = float(max(maps[c].max() for maps in cal_maps))
        rho[c] = float(max(np.abs(D @ maps[c]).sum() / maps[c].sum() for maps in cal_maps if maps[c].sum() > 0))
    return kappa, upper, rho


def run_test_roi(job):
    """All resolutions x genes x constraint levels for one test ROI."""
    roi, data, G, panel, lab, ops, calib, spot_frac = job
    m = ops[ps.RESOLUTIONS[0]].shape[0]
    Y = ps.spot_counts(*data, lab, m, G)
    half = np.random.default_rng(ps.SEED).random(data[0].size) < 0.5
    h1, h2 = tuple(a[half] for a in data), tuple(a[~half] for a in data)
    metrics, floor, solver, diag = [], [], [], []
    for res in ps.RESOLUTIONS:
        A = ops[res]
        nb = ps.ROI_SIZE // res
        cover = np.asarray(A.sum(axis=0)).ravel()
        measured, full = cover > 0, cover >= ps.FULL_COVER
        supports = {"inside": measured, "full": full, "partial": measured & ~full}
        pairs, D = ps.grid_edges(nb)
        maps, maps_h1, maps_h2 = (ps.superpixel_maps(*d, res, G) for d in (data, h1, h2))
        kappa, upper, rho = calib[res]
        for row in panel.itertuples():
            c = row.code
            g, yv = maps[c], Y[c]
            eps = kappa[c] * np.sqrt(yv + 1)
            tau = rho[c] * yv.sum() / spot_frac
            key = {"roi": roi, "res_um": res, "gene": row.gene, "stratum": row.stratum}
            gt_err = np.abs(A @ g - yv)
            diag.append({**key, "kappa": kappa[c], "upper": upper[c], "tv_budget": tau,
                         "gt_frac_le_upper": float((g[measured] <= upper[c]).mean()),
                         "gt_tv_over_budget": float(np.abs(D @ g).sum() / tau) if tau > 0 else np.nan,
                         "gt_spots_within_eps": float((gt_err <= eps).mean()), "y_total": yv.sum()})
            nf = ps.compare(maps_h1[c], maps_h2[c], cover, nb, {"inside": measured},
                            pairs, D, A, A @ maps_h2[c], np.zeros(m))[0]
            floor.append({**key, **{k: nf.get(k, np.nan) for k in ("rel_l1", "nrmse", "ssim", "topk_overlap")}})
            s = ps.push_signs(A, g, measured)
            u_c, levels = upper[c], ps.LEVELS
            if EQUAL:
                yv_lp, eps = A @ g, 1e-9 * (A @ g + 1)
                u_c, tau, levels = float(g.max()) * (1 + 1e-9), float(np.abs(D @ g).sum()) * (1 + 1e-9), {3: ps.LEVELS[3]}
            else:
                yv_lp = yv
            if FPLUS:
                eps = np.maximum(eps, gt_err) * (1 + 1e-9) + 1e-12
                u_c = max(u_c, float(g.max())) * (1 + 1e-9)
                tau = max(tau, float(np.abs(D @ g).sum())) * (1 + 1e-9)
                levels = {3: ps.LEVELS[3]}
            for level, label in levels.items():
                res_lp, secs = ps.solve_alternative(A, yv_lp, eps, g, D, s, cover, u_c, tau, level)
                row = {**key, "constraints": label, "status": res_lp.status, "seconds": round(secs, 3)}
                if res_lp.status == 0:  # R5 check: residuals of the returned solution on the full map
                    xs = res_lp.x[:g.size]
                    row.update(spot_resid_max=float(np.abs(A @ xs - yv_lp).max()),
                               spot_resid_rel_max=float((np.abs(A @ xs - yv_lp) / (yv_lp + 1)).max()),
                               tv_over_budget=float(np.abs(D @ xs).sum() / tau) if tau > 0 else np.nan,
                               upper_viol=float(max(xs.max() - u_c, 0.0)), min_x=float(xs.min()))
                solver.append(row)
                if res_lp.status == 0:
                    for r in ps.compare(res_lp.x[:g.size], g, cover, nb, supports, pairs, D, A, yv, eps):
                        metrics.append({**key, "constraints": label, **r})
    return metrics, floor, solver, diag


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data", type=Path, required=True, help="dataset dir containing outs/")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--markers", required=True, help="comma-separated marker genes, fixed before seeing results")
    ap.add_argument("--exclude-roi", action="append", default=[], help="x0,y0 of a development ROI to keep out")
    ap.add_argument("--layout", choices=("standard", "offset"), default="standard")
    ap.add_argument("--assign", choices=("area", "center"), default="area")
    ap.add_argument("--fplus", action="store_true", help="R4: truth-compatible constraints F+, +upper+TV only")
    ap.add_argument("--equal", action="store_true", help="R5: equal expected spot counts A x' = A x")
    args = ap.parse_args()
    global FPLUS, EQUAL
    FPLUS, EQUAL = args.fplus, args.equal
    args.out.mkdir(parents=True, exist_ok=True)
    t_start = time.perf_counter()

    genes, gene_all, x, y, filter_counts = ps.load_transcripts(args.data / "outs")
    G = len(genes)
    cells = pd.read_parquet(args.data / "outs" / "cells.parquet", columns=["cell_id", "x_centroid", "y_centroid"])
    clusters = pd.read_csv(args.data / "outs/analysis/clustering/gene_expression_graphclust/clusters.csv")
    cells = cells.merge(clusters, left_on="cell_id", right_on="Barcode")
    feat = window_features(x, y, cells[["x_centroid", "y_centroid"]].to_numpy(), cells.Cluster.to_numpy())
    exclude = [tuple(float(v) for v in e.split(",")) for e in args.exclude_roi]
    rois = select_rois(feat, exclude)
    rois.to_csv(args.out / "rois.csv", index=False)
    print(rois[["roi", "x0", "y0", "tissue_frac", "n_tx", "n_cells", "entropy"]].round(3).to_string(index=False))

    crops = {r.roi: ps.crop(gene_all, x, y, (r.x0, r.y0)) for r in rois.itertuples()}
    cal_ids = rois.roi[rois.role == "calibration"].tolist()
    test_ids = rois.roi[rois.role == "test"].tolist()
    panel = select_genes(genes, [crops[r] for r in cal_ids], args.markers.split(","))
    panel.to_csv(args.out / "genes.csv", index=False)
    print(panel.groupby("stratum").gene.apply(list).to_string())

    offset = (ps.SPOT_PITCH / 2, ps.SPOT_PITCH * np.sqrt(3) / 4) if args.layout == "offset" else (0.0, 0.0)
    centers = ps.spot_centers(ps.ROI_SIZE, offset)
    lab = ps.spot_raster(centers, ps.ROI_SIZE)
    m = len(centers)
    spot_frac = float((lab >= 0).mean())
    build = ps.aggregation_operator if args.assign == "area" else center_operator
    ops = {res: build(lab, res, m) for res in ps.RESOLUTIONS}
    print(f"layout={args.layout} assign={args.assign}: {m} spots, spot area fraction {spot_frac:.3f}")

    cal_Y = [ps.spot_counts(*crops[r], lab, m, G) for r in cal_ids]
    calib = {}
    for res in ps.RESOLUTIONS:
        _, D = ps.grid_edges(ps.ROI_SIZE // res)
        cal_maps = [ps.superpixel_maps(*crops[r], res, G) for r in cal_ids]
        calib[res] = pooled_calibration(cal_maps, cal_Y, ops[res], D, panel.code)

    jobs = [(r, crops[r], G, panel, lab, ops, calib, spot_frac) for r in test_ids]
    with ProcessPoolExecutor(max_workers=len(jobs), mp_context=mp.get_context("fork")) as pool:
        results = list(pool.map(run_test_roi, jobs))
    tables = {name: pd.DataFrame([row for res in results for row in res[i]])
              for i, name in enumerate(("metrics", "noise_floor", "solver", "calibration"))}

    inside = tables["metrics"][tables["metrics"].support == "inside"]
    verdict = inside.merge(tables["noise_floor"], on=["roi", "res_um", "gene", "stratum"], suffixes=("", "_floor"))
    verdict["ssim_drop_vs_floor"] = verdict.ssim_floor - verdict.ssim
    verdict["topk_drop_vs_floor"] = verdict.topk_overlap_floor - verdict.topk_overlap
    verdict["nrmse_over_floor"] = verdict.nrmse / verdict.nrmse_floor
    verdict["l1_over_floor"] = verdict.rel_l1 / verdict.rel_l1_floor
    verdict["substantial_vs_floor"] = ((verdict.ssim_drop_vs_floor >= ps.SUBSTANTIAL)
                                       | (verdict.topk_drop_vs_floor >= ps.SUBSTANTIAL)
                                       | (verdict.nrmse_over_floor >= 1 + ps.SUBSTANTIAL))
    verdict = verdict.merge(rois[["roi", "roi_type"]], on="roi")
    tables["verdict"] = verdict
    for name, table in tables.items():
        table.to_csv(args.out / f"{name}.csv", index=False)

    meta = {"data": str(args.data), "markers": args.markers, "fplus": FPLUS, "equal": EQUAL, "exclude_roi": exclude, "layout": args.layout,
            "assign": args.assign, "n_spots": m, "spot_area_fraction": spot_frac, "filter_counts": filter_counts,
            "n_genes": len(panel), "runtime_s": round(time.perf_counter() - t_start, 1)}
    (args.out / "run_meta.json").write_text(json.dumps(meta, indent=2, default=str))

    solver = tables["solver"]
    print(f"\nLPs solved: {(solver.status == 0).sum()} / {len(solver)}; runtime {meta['runtime_s']} s")
    main_v = verdict[(verdict.constraints == "+upper+TV") & verdict.res_um.isin([32, 16, 8])]
    print(main_v.pivot_table(index="stratum", columns="res_um", values="substantial_vs_floor").round(2).to_string())
    print(main_v.pivot_table(index="stratum", columns="res_um", values="rel_l1").round(3).to_string())


if __name__ == "__main__":
    main()
