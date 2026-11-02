#!/usr/bin/env python
"""Multi-gene aggregate readouts (pre-registered in the report, "多 gene 聚合读出"): tissue segmentation and
marker-score cell-type annotation from iStar, interpolation and split-half maps, compared with Xenium truth."""
import argparse
import json
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.metrics import adjusted_rand_score, f1_score

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import istar_audit as ia  # noqa: E402
import phase0_smoke as ps  # noqa: E402

SUPER_UM, SIGMA_UM, N_PCS, K, BLOCK_UM, N_BOOT, MIN_MARKERS, CELLTYPE_THRESHOLD = 8.0, 16.0, 20, 10, 512, 200, 5, 0.1


def whole_slide_maps(data, shape):
    """Truth and split halves (n_superpixels, n_genes) on iStar's 8 um grid, genes in load order."""
    genes, gene, x, y, _ = ps.load_transcripts(data / "outs")
    r, c = (y // SUPER_UM).astype(int), (x // SUPER_UM).astype(int)
    ok = (r >= 0) & (c >= 0) & (r < shape[0]) & (c < shape[1])
    flat, g = r[ok] * shape[1] + c[ok], gene[ok]
    half = np.random.default_rng(ps.SEED).random(flat.size) < 0.5
    n, G = shape[0] * shape[1], len(genes)
    maps = {}
    for name, m in (("truth", np.ones(flat.size, bool)), ("h1", half), ("h2", ~half)):
        maps[name] = np.bincount(flat[m] * G + g[m], minlength=n * G).reshape(n, G).astype(np.float32)
    return list(genes), maps


def istar_maps(prefix, genes, shape):
    out = np.zeros((shape[0] * shape[1], len(genes)), np.float32)
    for k, g in enumerate(genes):
        with open(prefix / "cnts-super" / f"{g}.pickle", "rb") as f:
            out[:, k] = np.nan_to_num(pickle.load(f)).ravel()
    return out


def interp_maps(prefix, genes, shape, tissue):
    """Gaussian (sigma 50 um) interpolation of spot densities to every tissue superpixel, as a sparse weighted mean."""
    spots = pd.read_csv(prefix / "spots.csv")[["x_um", "y_um"]].to_numpy()
    cnts = pd.read_csv(prefix / "cnts.tsv", sep="\t", index_col=0)[genes].to_numpy(np.float64)
    dens = cnts / (np.pi * ps.SPOT_RADIUS ** 2)
    idx = np.flatnonzero(tissue)
    rr, cc = np.divmod(idx, shape[1])
    centers = np.c_[(cc + 0.5) * SUPER_UM, (rr + 0.5) * SUPER_UM]
    D = cKDTree(centers).sparse_distance_matrix(cKDTree(spots), 3 * ia.INTERP_SIGMA, output_type="coo_matrix")
    W = sp.csr_matrix((np.exp(-D.data ** 2 / (2 * ia.INTERP_SIGMA ** 2)), (D.row, D.col)), shape=(len(idx), len(spots)))
    norm = np.asarray(W.sum(1)).ravel()
    out = np.zeros((shape[0] * shape[1], len(genes)), np.float32)
    out[idx] = (W @ dens) / np.maximum(norm, 1e-12)[:, None] * SUPER_UM ** 2
    return out


def coarsen(m, shape, f):
    H, W = shape[0] // f * f, shape[1] // f * f
    G = m.shape[1]
    return m.reshape(shape[0], shape[1], G)[:H, :W].reshape(H // f, f, W // f, f, G).sum((1, 3)).reshape(-1, G), (H // f, W // f)


def segment(m, shape, tissue, res):
    """iStar-like segmentation: log1p, standardise, PCA, Gaussian smoothing of component maps, k-means."""
    x = np.log1p(np.maximum(m[tissue], 0))
    x = (x - x.mean(0)) / (x.std(0) + 1e-9)
    z = PCA(N_PCS, random_state=0).fit_transform(x)
    img = np.zeros((shape[0] * shape[1], N_PCS), np.float32)
    img[tissue] = z
    w = gaussian_filter(tissue.reshape(shape).astype(np.float32), SIGMA_UM / res)
    sm = np.stack([gaussian_filter(img[:, i].reshape(shape), SIGMA_UM / res) for i in range(N_PCS)], -1).reshape(-1, N_PCS)
    sm = sm[tissue] / np.maximum(w.ravel()[tissue], 1e-6)[:, None]
    return KMeans(K, n_init=10, random_state=0).fit_predict(sm)


def annotate(m, tissue, groups, genes):
    """iStar's marker scoring: min-max per gene, mean over each cell type's markers, argmax, unclassified below 0.1."""
    x = m[tissue]
    x = (x - x.min(0)) / np.maximum(x.max(0) - x.min(0), 1e-12)
    scores = np.stack([x[:, [genes.index(g) for g in gs]].mean(1) for gs in groups.values()], 1)
    lab = scores.argmax(1)
    lab[scores.max(1) < CELLTYPE_THRESHOLD] = -1
    return lab


def block_boot(fn, blocks, rng):
    ids = np.unique(blocks)
    pos = {b: np.flatnonzero(blocks == b) for b in ids}
    est = fn(np.arange(blocks.size))
    draws = [fn(np.concatenate([pos[b] for b in rng.choice(ids, ids.size)])) for _ in range(N_BOOT)]
    lo, hi = np.percentile(draws, [2.5, 97.5])
    return est, lo, hi, np.asarray(draws)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data", type=Path, required=True)
    ap.add_argument("--panel-tsv", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    prefix = args.data / "istar"
    with open(prefix / "cnts-super" / "ERBB2.pickle", "rb") as f:
        shape8 = pickle.load(f).shape
    genes, maps = whole_slide_maps(args.data, shape8)
    tissue8 = ia.tissue_mask_superpixels(args.data, shape8).ravel()
    maps["istar"] = istar_maps(prefix, genes, shape8)
    maps["interp"] = interp_maps(prefix, genes, shape8, tissue8)
    panel = pd.read_csv(args.panel_tsv, sep="\t")
    groups = {t: [g for g in d.Name if g in genes] for t, d in panel.groupby("Annotation") if t != "Custom"}
    groups = {t: gs for t, gs in groups.items() if len(gs) >= MIN_MARKERS}
    print(f"{tissue8.sum()} tissue superpixels; cell types: {list(groups)}", flush=True)

    rows, verdict = [], {}
    for res in (8, 32):
        f = int(res / SUPER_UM)
        if f == 1:
            mm, shape, tissue = maps, shape8, tissue8
        else:
            mm = {k: coarsen(v, shape8, f)[0] for k, v in maps.items()}
            shape = coarsen(maps["truth"][:, :1], shape8, f)[1]
            tissue = coarsen(tissue8[:, None].astype(np.float32), shape8, f)[0].ravel() > f * f / 2
        seg = {k: segment(mm[k], shape, tissue, res) for k in ("truth", "istar", "interp", "h1", "h2")}
        ann = {k: annotate(mm[k], tissue, groups, genes) for k in ("truth", "istar", "interp", "h1", "h2")}
        rr, cc = np.divmod(np.flatnonzero(tissue), shape[1])
        blocks = (rr * res // BLOCK_UM) * 10000 + (cc * res // BLOCK_UM)
        metrics = {
            "seg_ARI": lambda a, b: (lambda i: adjusted_rand_score(seg[a][i], seg[b][i])),
            "celltype_agreement": lambda a, b: (lambda i: float((ann[a][i] == ann[b][i]).mean())),
            "celltype_macroF1": lambda a, b: (lambda i: f1_score(ann[b][i], ann[a][i], average="macro")),
        }
        for mname, mk in metrics.items():
            res_draws = {}
            for label, (a, b) in {"istar": ("istar", "truth"), "interp": ("interp", "truth"), "floor": ("h1", "h2")}.items():
                est, lo, hi, d = block_boot(mk(a, b), blocks, np.random.default_rng(ps.SEED))
                res_draws[label] = d
                rows.append({"res_um": res, "metric": mname, "comparison": label, "estimate": est, "ci_lo": lo, "ci_hi": hi})
            diff = res_draws["istar"] - res_draws["interp"]
            gap = res_draws["istar"] - res_draws["floor"]
            rows.append({"res_um": res, "metric": mname, "comparison": "istar_minus_interp", "estimate": float(np.mean(diff)),
                         "ci_lo": float(np.percentile(diff, 2.5)), "ci_hi": float(np.percentile(diff, 97.5))})
            rows.append({"res_um": res, "metric": mname, "comparison": "istar_minus_floor", "estimate": float(np.mean(gap)),
                         "ci_lo": float(np.percentile(gap, 2.5)), "ci_hi": float(np.percentile(gap, 97.5))})
            better_interp = np.percentile(diff, 2.5) > 0
            at_floor = np.mean(gap) >= 0
            verdict[f"{mname}_{res}um"] = "可靠" if better_interp and at_floor else "有用但不可靠" if better_interp else "不优于插值"
        print(f"res {res} done", flush=True)
    out = pd.DataFrame(rows)
    out.to_csv(args.out / "aggregate_summary.csv", index=False)
    (args.out / "aggregate_verdict.json").write_text(json.dumps(verdict, indent=2, ensure_ascii=False))
    pd.set_option("display.width", 200)
    print(out.round(3).to_string(index=False))
    print(json.dumps(verdict, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
