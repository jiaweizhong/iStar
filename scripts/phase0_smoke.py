#!/usr/bin/env python
"""Phase 0 smoke test (protocol §17): one test ROI x five genes on a Xenium section.

Pipeline: filtered transcripts -> superpixel ground truth x_GT per resolution ->
simulated Visium spots -> area-weighted sparse A -> observed spot counts y ->
alternatives that keep |A x - y| within tolerance but move away from x_GT, under
increasing constraints (§8).

Frozen decisions (reference/iStar-Identifiability-Phase0-实验记录.md):
- y is the direct transcript count inside each spot disk, identical at every resolution;
- spot tolerance, upper bounds, TV budget and gene choice come from a separate calibration ROI;
- the main metric compares only the in-spot share cover_j * x_j of each superpixel;
- every metric is judged against a split-half Poisson noise floor.
Gap superpixels are fixed to x_GT, so all disagreement comes from inside spots (§10).
"""
import argparse
import json
import platform
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
import scipy
import scipy.sparse as sp
from scipy.ndimage import uniform_filter
from scipy.optimize import linprog

CONTROL_PREFIXES = ("BLANK_", "NegControlCodeword_", "NegControlProbe_", "antisense_")
QV_MIN = 20
ROI_SIZE = 1024  # um; divisible by every resolution so the grids nest
RESOLUTIONS = (64, 32, 16, 8)  # 64 um is the sanity check, not a main resolution
SPOT_RADIUS = 27.5  # Visium spot diameter 55 um
SPOT_PITCH = 100.0  # center-to-center distance
FINE = 0.25  # um; raster used to compute spot/superpixel overlap areas
FULL_COVER = 0.999
EPS_QUANTILE = 0.95  # per-gene spot tolerance: quantile of |A x_GT - y| / sqrt(y + 1) on the calibration ROI
SUBSTANTIAL = 0.20  # §14.1 thresholds, measured from the split-half floor instead of a perfect score
SEED = 0
LEVELS = {1: "nonneg", 2: "+upper", 3: "+upper+TV"}


def load_transcripts(outs):
    t = pq.read_table(outs / "transcripts.parquet",
                      columns=["feature_name", "x_location", "y_location", "qv"])
    name = t["feature_name"].cast(pa.string())
    qv_ok = pc.greater_equal(t["qv"], QV_MIN)
    keep = qv_ok
    for p in CONTROL_PREFIXES:
        keep = pc.and_(keep, pc.invert(pc.starts_with(name, p)))
    enc = name.filter(keep).combine_chunks().dictionary_encode()
    counts = {"total": t.num_rows, "qv_ge_20": pc.sum(qv_ok).as_py(), "kept": len(enc)}
    x = t["x_location"].filter(keep).to_numpy().astype(np.float64)
    y = t["y_location"].filter(keep).to_numpy().astype(np.float64)
    return np.asarray(enc.dictionary.to_pylist()), enc.indices.to_numpy(), x, y, counts


def choose_rois(x, y, n_rois=2, size=ROI_SIZE, bin_=64):
    """Densest non-overlapping windows whose 64 um bins are all tissue (>= 25% of the median non-empty bin)."""
    ok = (x >= 0) & (y >= 0)
    ix, iy = (x[ok] // bin_).astype(int), (y[ok] // bin_).astype(int)
    nx, ny = ix.max() + 1, iy.max() + 1
    H = np.bincount(iy * nx + ix, minlength=nx * ny).reshape(ny, nx)
    tissue = H >= 0.25 * np.median(H[H > 0])
    k = size // bin_

    def window_sum(a):
        c = np.pad(a.cumsum(0).cumsum(1), ((1, 0), (1, 0)))
        return c[k:, k:] - c[:-k, k:] - c[k:, :-k] + c[:-k, :-k]

    dens = np.where(window_sum(tissue.astype(int)) == k * k, window_sum(H), -1)
    origins = []
    for _ in range(n_rois):
        if dens.max() < 0:
            raise RuntimeError("not enough non-overlapping windows fully covered by tissue")
        a, b = np.unravel_index(dens.argmax(), dens.shape)
        origins.append((float(b * bin_), float(a * bin_)))
        dens[max(a - k + 1, 0):a + k, max(b - k + 1, 0):b + k] = -1
    return origins


def crop(gene, x, y, origin):
    x0, y0 = origin
    keep = (x >= x0) & (x < x0 + ROI_SIZE) & (y >= y0) & (y < y0 + ROI_SIZE)
    return gene[keep], x[keep] - x0, y[keep] - y0


def spot_centers(size, offset=(0.0, 0.0)):
    """Hexagonal Visium-like layout, keeping only spots that lie fully inside the ROI."""
    dy = SPOT_PITCH * np.sqrt(3) / 2
    out = []
    for k in range(int(size // dy) + 1):
        cy = SPOT_PITCH / 2 + offset[1] + k * dy
        for cx in np.arange(SPOT_PITCH / 2 * (1 + k % 2) + offset[0], size, SPOT_PITCH):
            if cx <= size - SPOT_RADIUS and cy <= size - SPOT_RADIUS:
                out.append((cx, cy))
    return np.array(out)


def spot_raster(centers, size):
    """Label each FINE x FINE cell with the spot covering its center (-1 = gap)."""
    n = int(round(size / FINE))
    lab = np.full((n, n), -1, np.int32)
    c = (np.arange(n) + 0.5) * FINE
    for i, (cx, cy) in enumerate(centers):
        xs = slice(int((cx - SPOT_RADIUS) / FINE), int(np.ceil((cx + SPOT_RADIUS) / FINE)))
        ys = slice(int((cy - SPOT_RADIUS) / FINE), int(np.ceil((cy + SPOT_RADIUS) / FINE)))
        inside = (c[ys, None] - cy) ** 2 + (c[None, xs] - cx) ** 2 <= SPOT_RADIUS ** 2
        lab[ys, xs][inside] = i
    return lab


def aggregation_operator(lab, res, m):
    """A[i, j] = fraction of superpixel j's area that lies inside spot i (§7.2)."""
    f = int(round(res / FINE))
    nb = lab.shape[0] // f
    iy, ix = np.nonzero(lab >= 0)
    return sp.csr_matrix((np.full(iy.size, 1.0 / f ** 2), (lab[iy, ix], (iy // f) * nb + ix // f)),
                         shape=(m, nb * nb))


def grid_edges(nb):
    idx = np.arange(nb * nb).reshape(nb, nb)
    pairs = np.concatenate([np.stack([idx[:, :-1].ravel(), idx[:, 1:].ravel()], 1),
                            np.stack([idx[:-1, :].ravel(), idx[1:, :].ravel()], 1)])
    e = np.arange(len(pairs))
    D = sp.csr_matrix((np.r_[np.ones(e.size), -np.ones(e.size)], (np.r_[e, e], pairs.T.ravel())),
                      shape=(e.size, nb * nb))
    return pairs, D


def superpixel_maps(gene, lx, ly, res, n_genes):
    """Raw counts per gene and superpixel, shape (n_genes, nb * nb)."""
    nb = ROI_SIZE // res
    bins = (ly // res).astype(int) * nb + (lx // res).astype(int)
    return np.bincount(gene * nb * nb + bins, minlength=n_genes * nb * nb).reshape(n_genes, nb * nb).astype(float)


def spot_counts(gene, lx, ly, lab, m, n_genes):
    """Observed y: transcripts whose position falls inside each spot disk, shape (n_genes, m)."""
    spot = lab[(ly / FINE).astype(int), (lx / FINE).astype(int)]
    ok = spot >= 0
    return np.bincount(gene[ok] * m + spot[ok], minlength=n_genes * m).reshape(n_genes, m).astype(float)


def morans_i(v, pairs):
    z = v - v.mean()
    ss = (z ** 2).sum()
    return np.nan if ss == 0 else v.size * (z[pairs[:, 0]] * z[pairs[:, 1]]).sum() / (len(pairs) * ss)


def ssim_map(a, b, data_range, win=7):
    c1, c2 = (0.01 * data_range) ** 2, (0.03 * data_range) ** 2
    mu_a, mu_b = uniform_filter(a, win), uniform_filter(b, win)
    norm = win ** 2 / (win ** 2 - 1)
    va = norm * (uniform_filter(a * a, win) - mu_a ** 2)
    vb = norm * (uniform_filter(b * b, win) - mu_b ** 2)
    cab = norm * (uniform_filter(a * b, win) - mu_a * mu_b)
    return (2 * mu_a * mu_b + c1) * (2 * cab + c2) / ((mu_a ** 2 + mu_b ** 2 + c1) * (va + vb + c2))


def topk_overlap(x, g, frac=0.1):
    k = min(int(np.ceil(frac * g.size)), int((g > 0).sum()))
    if k == 0:
        return np.nan
    top_x = np.argsort(-x, kind="stable")[:k]
    top_g = np.argsort(-g, kind="stable")[:k]
    return np.intersect1d(top_x, top_g).size / k


def compare(x, g, cover, nb, supports, pairs, D, A, y, eps):
    """Metrics per support; "inside" compares only the in-spot share cover_j * x_j of each superpixel."""
    spot_err = np.abs(A @ x - y)
    common = {
        "spot_rmse": float(np.sqrt((spot_err ** 2).mean())),
        "spot_rel_err": float(spot_err.sum() / max(y.sum(), 1e-12)),
        "spot_within_eps": float((spot_err <= eps + 1e-7).mean()),
        "tv_ratio": float(np.abs(D @ x).sum() / max(np.abs(D @ g).sum(), 1e-12)),
        "moran_x": morans_i(x, pairs),
        "moran_gt": morans_i(g, pairs),
    }
    rows = []
    for name, mask in supports.items():
        xv, gv = (cover * x, cover * g) if name == "inside" else (x, g)
        ssim = ssim_map(xv.reshape(nb, nb), gv.reshape(nb, nb), max(gv.max() - gv.min(), 1.0)).ravel()
        xs, gs = xv[mask], gv[mask]
        row = {"support": name, "n_superpixels": int(mask.sum()), **common}
        if gs.sum() > 0:
            row.update(
                rel_l1=np.abs(xs - gs).sum() / gs.sum(),
                nrmse=np.sqrt(((xs - gs) ** 2).sum() / (gs ** 2).sum()),
                pcc=np.corrcoef(xs, gs)[0, 1] if xs.std() > 0 and gs.std() > 0 else np.nan,
                ssim=ssim[mask].mean(),
                topk_overlap=topk_overlap(xs, gs),
            )
        rows.append(row)
    return rows


def concentrate(A, g):
    """§8.1 analytic check: in each spot, move all mass of single-spot superpixels onto one of them."""
    At = A.T.tocsr()
    single = np.diff(At.indptr) == 1
    owner = np.full(g.size, -1)
    owner[single] = At.indices[At.indptr[:-1][single]]
    x = g.copy()
    for i in range(A.shape[0]):
        cols = np.flatnonzero(owner == i)
        if cols.size < 2:
            continue
        w = A[i, cols].toarray().ravel()
        j = np.lexsort((g[cols], -w))[0]  # largest overlap, then lowest x_GT
        mass = (w * g[cols]).sum()
        x[cols] = 0.0
        x[cols[j]] = mass / w[j]
    return x


def push_signs(A, g, measured):
    """+1 where x_GT is at or below its spot's mean, -1 above: the LP moves mass toward low-x_GT superpixels."""
    primary = np.asarray(A.T.tocsr().argmax(axis=1)).ravel()
    s = np.zeros(g.size)
    for i in np.unique(primary[measured]):
        cols = np.flatnonzero(measured & (primary == i))
        s[cols] = np.where(g[cols] <= g[cols].mean(), 1.0, -1.0)
    return s


def solve_alternative(A, y, eps, g, D, s, cover, upper, tau, level):
    """max sum s*cover*x  s.t.  |A x - y| <= eps, x >= 0, gaps fixed to x_GT, [x <= upper], [TV(x) <= tau].

    Weighting by cover stops the LP from inflating barely covered superpixels, whose
    extra mass would sit outside the spot rather than be redistributed inside it.
    """
    n, m, E = g.size, A.shape[0], D.shape[0]
    measured = cover > 0
    lo, hi = np.zeros(n), np.full(n, np.inf)
    if level >= 2:
        hi[:] = upper
    lo[~measured] = hi[~measured] = g[~measured]
    c = -s * cover
    rows, b = [A, -A], [y + eps, eps - y]
    if level >= 3:
        Z, eye = sp.csr_matrix((m, E)), sp.identity(E, format="csr")
        rows = [sp.hstack([A, Z]), sp.hstack([-A, Z]), sp.hstack([D, -eye]), sp.hstack([-D, -eye]),
                sp.hstack([sp.csr_matrix((1, n)), sp.csr_matrix(np.ones((1, E)))])]
        b += [np.zeros(2 * E), [tau]]
        c = np.r_[c, np.zeros(E)]
        lo, hi = np.r_[lo, np.zeros(E)], np.r_[hi, np.full(E, np.inf)]
    t0 = time.perf_counter()
    res = linprog(c, A_ub=sp.vstack(rows, format="csr"), b_ub=np.concatenate(b),
                  bounds=np.c_[lo, hi], method="highs")
    return res, time.perf_counter() - t0


def select_genes(genes, gene, lx, ly, n_roi, marker):
    """Marker / high / medium / sparse / spatially variable, from counts and Moran's I in the ROI (§5.2)."""
    G = len(genes)
    counts = np.bincount(gene, minlength=G)
    maps = superpixel_maps(gene, lx, ly, 32, G)
    pairs, _ = grid_edges(ROI_SIZE // 32)
    moran = np.array([morans_i(v, pairs) for v in maps])

    if marker not in genes:
        raise ValueError(f"marker gene {marker!r} is not in the panel")
    picked = {"marker": int(np.flatnonzero(genes == marker)[0])}
    order = [k for k in np.argsort(-counts, kind="stable") if counts[k] > 0 and k not in picked.values()]
    picked.update(high=order[0], medium=order[len(order) // 2])
    picked["sparse"] = [k for k in order if counts[k] >= 100][-1]
    cand = [k for k in order if counts[k] >= 500 and k not in picked.values()]
    picked["spatially_variable"] = max(cand, key=lambda k: moran[k])
    return pd.DataFrame([{"stratum": s, "gene": genes[k], "code": int(k), "cal_roi_count": int(counts[k]),
                          "cal_roi_count_frac": counts[k] / n_roi, "cal_moran_i_32um": moran[k]}
                         for s, k in picked.items()])


def calibrate(maps, Y, A, D, codes):
    """Per-gene spot tolerance scale, upper bound and TV-per-mass budget from the calibration ROI.

    The tolerance is per gene because a pooled quantile is dominated by the many sparse
    genes: too tight for dense genes and too loose for sparse ones.
    """
    codes = list(codes)
    resid = np.abs((A @ maps[codes].T).T - Y[codes]) / np.sqrt(Y[codes] + 1)
    kappa = {c: float(np.quantile(r, EPS_QUANTILE)) for c, r in zip(codes, resid)}
    upper = {c: float(maps[c].max()) for c in codes}
    rho = {c: float(np.abs(D @ maps[c]).sum() / maps[c].sum()) for c in codes}
    return kappa, upper, rho


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data", type=Path, required=True, help="dataset dir containing outs/")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--marker", default="ERBB2", help="tissue marker gene, fixed before seeing results")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    t_start = time.perf_counter()
    genes, gene_all, x, y, filter_counts = load_transcripts(args.data / "outs")
    G = len(genes)
    print(f"transcripts: {filter_counts}; genes after filtering: {G}")

    test_origin, cal_origin = choose_rois(x, y)
    test, cal = crop(gene_all, x, y, test_origin), crop(gene_all, x, y, cal_origin)
    print(f"test ROI origin {test_origin} ({test[0].size} tx); calibration ROI origin {cal_origin} ({cal[0].size} tx)")

    panel = select_genes(genes, *cal, cal[0].size, args.marker)
    panel.to_csv(args.out / "genes.csv", index=False)
    print(panel.to_string(index=False))

    centers = spot_centers(ROI_SIZE)
    lab = spot_raster(centers, ROI_SIZE)
    m = len(centers)
    spot_frac = float((lab >= 0).mean())
    Y_test, Y_cal = spot_counts(*test, lab, m, G), spot_counts(*cal, lab, m, G)
    half = np.random.default_rng(SEED).random(test[0].size) < 0.5
    test_h1 = tuple(a[half] for a in test)
    test_h2 = tuple(a[~half] for a in test)
    print(f"spots: {m}; spot area fraction of ROI: {spot_frac:.3f}")

    structure, calib, metrics, floor, solver, maps_out = [], [], [], [], [], {}
    for res in RESOLUTIONS:
        A = aggregation_operator(lab, res, m)
        nb = ROI_SIZE // res
        n = nb * nb
        cover = np.asarray(A.sum(axis=0)).ravel()
        measured, full = cover > 0, cover >= FULL_COVER
        supports = {"inside": measured, "full": full, "partial": measured & ~full}
        pairs, D = grid_edges(nb)
        rank = np.linalg.matrix_rank((A @ A.T).toarray())

        kappa, upper, rho = calibrate(superpixel_maps(*cal, res, G), Y_cal, A, D, panel.code)
        maps_test = superpixel_maps(*test, res, G)
        maps_h1, maps_h2 = superpixel_maps(*test_h1, res, G), superpixel_maps(*test_h2, res, G)
        structure.append({"res_um": res, "n": n, "m": m, "n_over_m": n / m, "rank_A": int(rank),
                          "nullity": n - int(rank), "nullity_frac": (n - rank) / n,
                          "n_measured": int(measured.sum()), "n_full": int(full.sum()),
                          "n_partial": int((measured & ~full).sum()), "n_gap": int((~measured).sum()),
                          "spot_area_check": float(A.sum() * res ** 2 / m / (np.pi * SPOT_RADIUS ** 2))})

        for row in panel.itertuples():
            g, yv = maps_test[row.code], Y_test[row.code]
            assert g.sum() == (test[0] == row.code).sum(), "superpixel binning must conserve raw counts"
            eps = kappa[row.code] * np.sqrt(yv + 1)
            tau = rho[row.code] * yv.sum() / spot_frac  # TV-per-mass budget x mass estimated from y
            gt_err = np.abs(A @ g - yv)
            calib.append({"res_um": res, "gene": row.gene, "kappa": kappa[row.code], "upper": upper[row.code],
                          "gt_max": g.max(), "gt_frac_le_upper": float((g[measured] <= upper[row.code]).mean()),
                          "tv_budget": tau, "gt_tv_over_budget": float(np.abs(D @ g).sum() / tau),
                          "gt_spots_within_eps": float((gt_err <= eps).mean()),
                          "y_total": yv.sum(), "Ax_gt_total": float((A @ g).sum()),
                          "gt_spot_rel_err": float(gt_err.sum() / max(yv.sum(), 1)),
                          "gap_mass_frac": float(g[~measured].sum() / g.sum())})

            nf = compare(maps_h1[row.code], maps_h2[row.code], cover, nb, {"inside": measured},
                         pairs, D, A, A @ maps_h2[row.code], np.zeros(m))[0]
            floor.append({"res_um": res, "gene": row.gene,
                          **{k: nf.get(k, np.nan) for k in ("rel_l1", "nrmse", "ssim", "topk_overlap")}})

            alternatives = {"analytic_concentrate": concentrate(A, g)}
            s = push_signs(A, g, measured)
            for level, label in LEVELS.items():
                res_lp, secs = solve_alternative(A, yv, eps, g, D, s, cover, upper[row.code], tau, level)
                solver.append({"res_um": res, "gene": row.gene, "constraints": label, "status": res_lp.status,
                               "message": res_lp.message, "seconds": round(secs, 3),
                               "iterations": getattr(res_lp, "nit", None)})
                if res_lp.status == 0:
                    alternatives[label] = res_lp.x[:n]
            maps_out[f"{row.gene}_{res}_gt"] = g.reshape(nb, nb)
            for label, xa in alternatives.items():
                maps_out[f"{row.gene}_{res}_{label}"] = xa.reshape(nb, nb)
                for r in compare(xa, g, cover, nb, supports, pairs, D, A, yv, eps):
                    metrics.append({"res_um": res, "gene": row.gene, "stratum": row.stratum,
                                    "constraints": label, **r})
        print(f"res {res:>2} um done ({time.perf_counter() - t_start:.0f}s elapsed)")

    df, floor_df = pd.DataFrame(metrics), pd.DataFrame(floor)
    verdict = df[df.support == "inside"].merge(floor_df, on=["res_um", "gene"], suffixes=("", "_floor"))
    verdict["ssim_drop_vs_floor"] = verdict.ssim_floor - verdict.ssim
    verdict["topk_drop_vs_floor"] = verdict.topk_overlap_floor - verdict.topk_overlap
    verdict["nrmse_over_floor"] = verdict.nrmse / verdict.nrmse_floor
    verdict["substantial_vs_floor"] = ((verdict.ssim_drop_vs_floor >= SUBSTANTIAL)
                                       | (verdict.topk_drop_vs_floor >= SUBSTANTIAL)
                                       | (verdict.nrmse_over_floor >= 1 + SUBSTANTIAL))
    tables = {"structure": pd.DataFrame(structure), "calibration": pd.DataFrame(calib), "metrics": df,
              "noise_floor": floor_df, "verdict": verdict, "solver": pd.DataFrame(solver)}
    for name, table in tables.items():
        table.to_csv(args.out / f"{name}.csv", index=False)
    np.savez_compressed(args.out / "maps.npz", centers=centers, **maps_out)
    meta = {
        "data": str(args.data), "test_roi_origin_um": test_origin, "calibration_roi_origin_um": cal_origin,
        "roi_size_um": ROI_SIZE, "resolutions_um": RESOLUTIONS, "spot_radius_um": SPOT_RADIUS,
        "spot_pitch_um": SPOT_PITCH, "fine_raster_um": FINE, "qv_min": QV_MIN, "marker": args.marker,
        "control_prefixes": CONTROL_PREFIXES, "filter_counts": filter_counts, "eps_quantile": EPS_QUANTILE,
        "substantial": SUBSTANTIAL, "seed": SEED, "gaps": "fixed to x_GT (main analysis)",
        "versions": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__,
                     "pandas": pd.__version__, "pyarrow": pa.__version__},
        "runtime_s": round(time.perf_counter() - t_start, 1),
    }
    (args.out / "run_meta.json").write_text(json.dumps(meta, indent=2, default=str))

    pd.set_option("display.width", 200)
    main_v = verdict[verdict.constraints == "+upper+TV"]
    for col in ("rel_l1", "ssim", "topk_overlap"):
        print(f"\n== {col} of in-spot mass, +upper+TV  [alternative | split-half floor]")
        print(main_v.pivot_table(index="gene", columns="res_um", values=[col, f"{col}_floor"]).round(3).to_string())
    print("\n== substantial difference vs noise floor (§14.1 thresholds)")
    print(verdict.pivot_table(index=["gene", "constraints"], columns="res_um",
                              values="substantial_vs_floor", aggfunc="first").to_string())
    print("\n== truth inside the calibrated feasible set")
    print(tables["calibration"].pivot_table(index="gene", columns="res_um",
                                            values=["gt_spots_within_eps", "gt_frac_le_upper",
                                                    "gt_tv_over_budget"]).round(3).to_string())
    print(tables["structure"].to_string(index=False))
    print(tables["solver"].groupby(["res_um", "constraints"]).agg(
        ok=("status", lambda v: (v == 0).sum()), max_s=("seconds", "max")).to_string())


if __name__ == "__main__":
    main()
