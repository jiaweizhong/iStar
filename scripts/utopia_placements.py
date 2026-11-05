#!/usr/bin/env python
"""Original UTOPIA with the calibration ROIs moved (rules in the report, "原版 UTOPIA：校准区位置对 FDR 的影响").
Whole-slide steps (tissue mask, features, PCA, histology clustering) run once in a base directory; each placement
gets its own directory with those outputs symlinked and reruns UTOPIA's ROI-dependent steps with UTOPIA's own code.
The one step done here is cropping ROI embeddings from the whole-slide PCA embeddings, equal to UTOPIA's crop of
raw features followed by the same PCA when ROI corners sit on the coarsest scale's grid (`check` verifies this)."""
import argparse
import configparser
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image

ROOT = Path(__file__).resolve().parent.parent
PY = sys.executable
SCALES = (1, 2, 4)
GRID = 8  # ROI corners on multiples of 8 superpixels, so every scale's windows align with the slide's
N_CLUSTERS, MIN_TISSUE, Q = 15, 0.9, 0.1
TIMEOUT = 6 * 3600  # seconds per UTOPIA step
ENV = {**os.environ, "PYTHONPATH": str(ROOT / "utopia"), "OMP_NUM_THREADS": "4"}


def utopia(*args, cwd):
    # UTOPIA's calibration waits on a result queue: a fold worker that dies (e.g. CUDA OOM) hangs it for good
    subprocess.run([PY, "-m", *map(str, args)], cwd=cwd, env=ENV, check=True, timeout=TIMEOUT)


def load_mask(path):
    return np.array(Image.open(path)) > 0


def roi_args(rois, size):
    return ["--roi-top-left", ";".join(f"{r},{c}" for r, c in rois), "--roi-width", f"{size},{size}",
            "--roi-height", f"{size},{size}"]


def write_config(base, d, rois, size):
    cfg = configparser.ConfigParser()
    cfg.read(base / "utopia_config")
    cfg["global"]["data_dir"] = "./"
    cfg["roi"]["num_roi"] = str(len(rois))
    cfg["roi"]["top_left"] = ";".join(f"{r},{c}" for r, c in rois)
    cfg["roi"]["width"] = cfg["roi"]["height"] = f"{size},{size}"
    cfg["calibration"]["roi_train_indices"] = cfg["calibration"]["roi_calib_indices"] = "0 1"
    cfg["calibration"]["parallel_processes"] = "4"
    cfg["predict"]["cell_type"] = "false"
    with open(d / "utopia_config", "w") as f:
        cfg.write(f)


def roi_embeddings(base, d, rois, size):
    """embeddings_roi_<i>_scale_<s>.npy cropped from the whole-slide PCA embeddings at each scale."""
    for s in SCALES:
        wsi_mask = load_mask(base / "mask" / f"mask-small_scale_{s}.png")
        emb = np.load(base / "embeddings" / f"embeddings_scale_{s}.npy", mmap_mode="r")
        idx = np.full(wsi_mask.shape, -1, np.int64)
        idx[wsi_mask] = np.arange(wsi_mask.sum())
        for i, (r, c) in enumerate(rois):
            roi_mask = load_mask(d / "mask" / f"mask-small_roi_{i}_scale_{s}.png")
            crop = idx[r // s:r // s + roi_mask.shape[0], c // s:c // s + roi_mask.shape[1]]
            assert crop.shape == roi_mask.shape and (crop[roi_mask] >= 0).all()
            np.save(d / "embeddings" / f"embeddings_roi_{i}_scale_{s}.npy", np.asarray(emb[crop[roi_mask]]))


def cmd_base(args):
    """Whole-slide UTOPIA steps for one of our sections (prepared by utopia_prepare.py, DINOv3 parts present)."""
    d = args.dir
    # the base needs some ROIs for UTOPIA's ROI-level steps; they only serve `check`. UTOPIA's tissue mask does
    # not exist yet, so pick them on superpixels with any transcript
    tr = np.load(d / "transcripts" / "tr_image_scale_1.npy", mmap_mode="r")
    rois = sample_placements(np.asarray(tr.sum(-1)) > 0, args.size, 1, seed=1)[0]
    cfg = configparser.ConfigParser()
    cfg.read(ROOT / "utopia" / "demo" / "utopia_config")
    cfg["global"]["data_dir"] = "./"
    cfg["roi"]["num_roi"] = str(len(rois))
    cfg["roi"]["top_left"] = ";".join(f"{r},{c}" for r, c in rois)
    cfg["roi"]["width"] = cfg["roi"]["height"] = f"{args.size},{args.size}"
    cfg["predict"]["cell_type"] = "false"
    with open(d / "utopia_config", "w") as f:
        cfg.write(f)
    for step in ("--get_tissue_mask", "--process_roi_data", "--histology_clustering"):
        if step == "--process_roi_data":  # feature steps of cli.py after UNI extraction (parts already written)
            utopia("UTOPIA.utils.crop_roi", "--data_path", "./", "--emb", *roi_args(rois, args.size), cwd=d)
            utopia("UTOPIA.img_process.scaling_image_features", "--data_path", "./", "--scale", 2, 4, "--emb",
                   "--wsi", "--roi", "--num_roi", len(rois), cwd=d)
            utopia("UTOPIA.img_process.reduce_dimensions", "--data_paths", "./", "--scale", *SCALES, "--wsi",
                   "--roi", "--clean", cwd=d)
        utopia("UTOPIA.cli", "--config", "utopia_config", step, cwd=d)


def cmd_check(args):
    """Our ROI crops must equal UTOPIA's own ROI embeddings for the base directory's placement."""
    cfg = configparser.ConfigParser()
    cfg.read(args.dir / "utopia_config")
    rois = [tuple(map(int, p.split(","))) for p in cfg["roi"]["top_left"].split(";")]
    tmp = args.dir / "_check"
    (tmp / "mask").mkdir(parents=True, exist_ok=True)
    (tmp / "embeddings").mkdir(exist_ok=True)
    for i in range(len(rois)):
        for s in SCALES:
            (tmp / "mask" / f"mask-small_roi_{i}_scale_{s}.png").write_bytes(
                (args.dir / "mask" / f"mask-small_roi_{i}_scale_{s}.png").read_bytes())
    size = int(cfg["roi"]["width"].split(",")[0])
    roi_embeddings(args.dir, tmp, rois, size)
    for i in range(len(rois)):
        for s in SCALES:
            a = np.load(tmp / "embeddings" / f"embeddings_roi_{i}_scale_{s}.npy")
            b = np.load(args.dir / "embeddings" / f"embeddings_roi_{i}_scale_{s}.npy")
            print(f"roi {i} scale {s}: shape {a.shape} vs {b.shape}, max |diff| {np.abs(a - b).max():.2e}")


def sample_placements(mask, n, k, seed, min_tissue=MIN_TISSUE):
    """k random pairs of non-overlapping n x n ROIs, corners on the GRID, each >= min_tissue tissue."""
    integral = np.pad(mask.cumsum(0).cumsum(1), ((1, 0), (1, 0)))
    rr, cc = np.mgrid[0:mask.shape[0] - n + 1:GRID, 0:mask.shape[1] - n + 1:GRID]
    frac = (integral[rr + n, cc + n] - integral[rr, cc + n] - integral[rr + n, cc] + integral[rr, cc]) / n ** 2
    ok = np.c_[rr[frac >= min_tissue], cc[frac >= min_tissue]]
    d = np.abs(ok[:, None] - ok[None])
    if not ((d[..., 0] >= n) | (d[..., 1] >= n)).any():
        raise ValueError(f"no two non-overlapping {n} x {n} ROIs with >= {min_tissue:.0%} tissue")
    rng = np.random.default_rng(seed)
    out = []
    while len(out) < k:
        a, b = ok[rng.choice(len(ok), 2, replace=False)]
        if abs(a[0] - b[0]) >= n or abs(a[1] - b[1]) >= n:
            out.append([a.tolist(), b.tolist()])
    print(f"{len(ok)} candidate corners with >= {min_tissue:.0%} tissue")
    return out


def cmd_sample(args):
    mask = load_mask(args.dir / "mask" / "mask-small_scale_1.png")  # UTOPIA's own tissue mask
    out = sample_placements(mask, args.size, args.n, args.seed, args.min_tissue)
    args.out.write_text(json.dumps({"size": args.size, "placements": out}, indent=1))


def cmd_run(args):
    spec = json.loads(args.placements.read_text())
    rois, size, base = [tuple(p) for p in spec["placements"][args.index]], spec["size"], args.dir.resolve()
    d = args.work / f"p{args.index}"
    if (d / "done.json").exists():
        return
    for sub in ("mask", "embeddings", "transcripts", "histology_clustering"):
        (d / sub).mkdir(parents=True, exist_ok=True)
    links = ["transcripts/tr_image_scale_1.npy", "transcripts/idx_to_gene.pickle", "mask/mask-small.png"]
    for s in SCALES:
        links += [f"mask/mask-small_scale_{s}.png", f"embeddings/embeddings_scale_{s}.npy",
                  f"histology_clustering/he_clusters_image_scale_{s}_num_{N_CLUSTERS}.npy",
                  f"histology_clustering/pca_dim_80_scale_{s}.pkl",
                  f"histology_clustering/kmeans_dim_80_scale_{s}_num_cls_{N_CLUSTERS}.pkl"]
    for p in links:
        if not (d / p).exists():
            os.symlink(base / p, d / p)
    targets = json.loads((base / "targets_to_infer.json").read_text())
    (d / "targets_to_infer.json").write_text(json.dumps({**targets, "ct_groups": []}, indent=2))  # cell_type = false
    write_config(base, d, rois, size)
    utopia("UTOPIA.utils.crop_roi", "--data_path", "./", "--he_mask", *roi_args(rois, size), cwd=d)
    utopia("UTOPIA.img_process.scaling_image_features", "--data_path", "./", "--scale", *SCALES, "--he_mask",
           "--roi", "--num_roi", len(rois), cwd=d)
    roi_embeddings(base, d, rois, size)
    utopia("UTOPIA.utils.crop_roi", "--data_path", "./", "--tr_image", *roi_args(rois, size), cwd=d)
    utopia("UTOPIA.img_process.histology_clustering", "--data_paths", "./", "--scale", *SCALES, "--roi",
           "--n_clusters", N_CLUSTERS, cwd=d)
    utopia("UTOPIA.cli", "--config", "utopia_config", "--calibration", cwd=d)
    utopia("UTOPIA.inference.run", "--data_path", "./", "--infer_json", "./targets_to_infer.json",
           "--num_he_clusters", N_CLUSTERS, "--roi_calib_indices", 0, 1, "--scales", *SCALES, "--diagnostic", cwd=d)
    (d / "done.json").write_text(json.dumps({"rois": rois, "size": size}))


def occupancy_distance(d):
    """L1 distance between histology-cluster compositions of the calibration ROIs and the test region (scale 1)."""
    wsi = np.load(d / "histology_clustering" / f"he_clusters_image_scale_1_num_{N_CLUSTERS}.npy")
    roi_mask = np.load(d / "mask" / "roi_mask_scale_1.npy")
    test = wsi[(wsi >= 0) & ~roi_mask].astype(int)
    cal = wsi[(wsi >= 0) & roi_mask].astype(int)
    h = [np.bincount(x, minlength=N_CLUSTERS) / len(x) for x in (cal, test)]
    return float(np.abs(h[0] - h[1]).sum())


def cmd_summarize(args):
    rows = []
    for scenario, work in (s.split("=") for s in args.work):
        for d in sorted(Path(work).glob("p*")):
            if not (d / "done.json").exists():
                continue
            occ = occupancy_distance(d)
            for f in sorted((d / "results").glob("*/diagnostic/fdr_control_data_null_*.csv")):
                t = pd.read_csv(f)
                row = t.iloc[(t.fdr - Q).abs().argmin()]
                for s in SCALES:
                    rows.append({"scenario": scenario, "placement": d.name, "target": f.parent.parent.name,
                                 "res_um": 8 * s, "FDP": row[f"fdp_{s}"], "R": int(row[f"n_discover_{s}"]),
                                 "occ_dist": occ})
    df = pd.DataFrame(rows)
    args.out.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.out / "utopia_original_rows.csv", index=False)
    rng = np.random.default_rng(0)
    summ, verdict = [], {}
    for (scenario, res), g in df.groupby(["scenario", "res_um"]):
        per_p = g.groupby("placement").FDP.mean()  # target-averaged FDP of each placement
        per_t = g.groupby("target").FDP.mean()  # empirical FDR of each target over placements
        draws = rng.choice(per_p.to_numpy(), (2000, len(per_p))).mean(1)
        est = per_t.mean()
        lo, hi = np.percentile(draws, [2.5, 97.5])
        rho = g.groupby("placement")[["occ_dist", "FDP"]].mean().corr("spearman").iloc[0, 1]
        summ.append({"scenario": scenario, "res_um": res, "n_placements": len(per_p), "n_targets": len(per_t),
                     "empirical_FDR": est, "ci_lo": lo, "ci_hi": hi,
                     "frac_placement_FDP_gt_q": float((per_p > Q).mean()), "mean_R": g.R.mean(),
                     "frac_R_lt_10": float((g.R < 10).mean()), "spearman_occ_FDP": rho})
        verdict[f"{scenario}_{res}um"] = "超标" if lo > Q else "达标" if est <= Q else "不确定"
    summ = pd.DataFrame(summ)
    summ.to_csv(args.out / "utopia_original_summary.csv", index=False)
    (args.out / "utopia_original_verdict.json").write_text(json.dumps(verdict, indent=2, ensure_ascii=False))
    pd.set_option("display.width", 220)
    print(summ.round(3).to_string(index=False))
    print(json.dumps(verdict, indent=2, ensure_ascii=False))


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(required=True)
    p = sub.add_parser("base")
    p.add_argument("--dir", type=Path, required=True)
    p.add_argument("--size", type=int, required=True)
    p.set_defaults(fn=cmd_base)
    p = sub.add_parser("check")
    p.add_argument("--dir", type=Path, required=True)
    p.set_defaults(fn=cmd_check)
    p = sub.add_parser("sample")
    p.add_argument("--dir", type=Path, required=True)
    p.add_argument("--size", type=int, required=True)
    p.add_argument("--n", type=int, default=8)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--min_tissue", type=float, default=MIN_TISSUE)
    p.add_argument("--out", type=Path, required=True)
    p.set_defaults(fn=cmd_sample)
    p = sub.add_parser("run")
    p.add_argument("--dir", type=Path, required=True, help="base directory")
    p.add_argument("--placements", type=Path, required=True)
    p.add_argument("--index", type=int, required=True)
    p.add_argument("--work", type=Path, required=True)
    p.set_defaults(fn=cmd_run)
    p = sub.add_parser("summarize")
    p.add_argument("--work", action="append", required=True, help="scenario=work_dir")
    p.add_argument("--out", type=Path, required=True)
    p.set_defaults(fn=cmd_summarize)
    args = ap.parse_args()
    args.fn(args)


if __name__ == "__main__":
    main()
