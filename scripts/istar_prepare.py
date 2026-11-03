#!/usr/bin/env python
"""Build iStar inputs for a Xenium section: pseudo-Visium spots over the whole tissue and an H&E image
resampled into the Xenium frame at 0.5 um/px, so iStar's 16-px superpixels coincide with our 8 um grid.

Writes into --prefix (iStar's data prefix): he-raw.jpg, pixel-size-raw.txt, pixel-size.txt, cnts.tsv,
locs-raw.tsv, radius-raw.txt, gene-names.txt, spots.csv (spot centers in um).
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
from PIL import Image
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
import phase0_smoke as ps  # noqa: E402

PIXEL_UM = 0.5  # iStar's working pixel size; 16 px = 8 um
TISSUE_BIN = 64


def whole_slide_spots(x, y):
    """Hexagonal 100 um grid over the section, keeping spots fully inside the region whose center bin is tissue."""
    W, H = x.max(), y.max()
    ok = (x >= 0) & (y >= 0)
    ix, iy = (x[ok] // TISSUE_BIN).astype(int), (y[ok] // TISSUE_BIN).astype(int)
    nx, ny = ix.max() + 1, iy.max() + 1
    Hc = np.bincount(iy * nx + ix, minlength=nx * ny).reshape(ny, nx)
    tissue = Hc >= 0.25 * np.median(Hc[Hc > 0])
    dy = ps.SPOT_PITCH * np.sqrt(3) / 2
    centers = []
    for k in range(int(H // dy) + 1):
        cy = ps.SPOT_PITCH / 2 + k * dy
        for cx in np.arange(ps.SPOT_PITCH / 2 * (1 + k % 2), W, ps.SPOT_PITCH):
            if cx <= W - ps.SPOT_RADIUS and cy <= H - ps.SPOT_RADIUS and tissue[int(cy // TISSUE_BIN), int(cx // TISSUE_BIN)]:
                centers.append((cx, cy))
    return np.array(centers), W, H


def warp_he(data, W, H, chunk_rows=512):
    """Resample H&E level 0 into the Xenium frame (row = y) at PIXEL_UM, bilinear, white outside the image."""
    with tifffile.TiffFile(next(data.glob("*he_image.ome.tif"))) as tf:
        img = tf.series[0].levels[0].asarray()
    Minv = np.linalg.inv(np.loadtxt(next(data.glob("*he_imagealignment.csv")), delimiter=","))
    xen_px = json.loads((data / "outs" / "experiment.xenium").read_text())["pixel_size"]
    n_cols, n_rows = int(np.ceil(W / PIXEL_UM)), int(np.ceil(H / PIXEL_UM))
    out = np.empty((n_rows, n_cols, 3), np.uint8)
    xs = (np.arange(n_cols) + 0.5) * PIXEL_UM / xen_px
    for r0 in range(0, n_rows, chunk_rows):
        ys = (np.arange(r0, min(r0 + chunk_rows, n_rows)) + 0.5) * PIXEL_UM / xen_px
        X, Y = np.meshgrid(xs, ys)
        u, v, _ = Minv @ np.stack([X.ravel(), Y.ravel(), np.ones(X.size)])
        for ch in range(3):
            out[r0:r0 + len(ys), :, ch] = map_coordinates(img[..., ch], [v, u], order=1, cval=255).reshape(X.shape)
        print(f"  warped rows {r0 + len(ys)} / {n_rows}", flush=True)
    return out


def dapi_rgb(data, W, H, level=1, chunk_rows=512):
    """DAPI MIP (already in the Xenium frame) at PIXEL_UM as pseudo-histology: intensity scaled between the image's
    1st and 99.5th percentiles, inverted (white background, dark nuclei), copied to three channels."""
    with tifffile.TiffFile(data / "outs" / "morphology_mip.ome.tif") as tf:
        img = tf.series[0].levels[level].asarray()
        lo, hi = np.percentile(tf.series[0].levels[4].asarray(), [1, 99.5])
    src_px = json.loads((data / "outs" / "experiment.xenium").read_text())["pixel_size"] * 2 ** level
    n_cols, n_rows = int(np.ceil(W / PIXEL_UM)), int(np.ceil(H / PIXEL_UM))
    out = np.empty((n_rows, n_cols, 3), np.uint8)
    xs = (np.arange(n_cols) + 0.5) * PIXEL_UM / src_px
    for r0 in range(0, n_rows, chunk_rows):
        ys = (np.arange(r0, min(r0 + chunk_rows, n_rows)) + 0.5) * PIXEL_UM / src_px
        Y, X = np.meshgrid(ys, xs, indexing="ij")
        v = map_coordinates(img, [Y.ravel(), X.ravel()], order=1, cval=lo).reshape(Y.shape)
        out[r0:r0 + len(ys)] = (255 * (1 - np.clip((v - lo) / (hi - lo), 0, 1)))[..., None].astype(np.uint8)
        print(f"  resampled rows {r0 + len(ys)} / {n_rows}", flush=True)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data", type=Path, required=True)
    ap.add_argument("--prefix", type=Path, required=True, help="iStar data directory")
    ap.add_argument("--skip-he", action="store_true", help="sections without H&E: write spots and counts only")
    ap.add_argument("--dapi", action="store_true", help="sections without H&E: use the inverted DAPI MIP as the image")
    args = ap.parse_args()
    args.prefix.mkdir(parents=True, exist_ok=True)

    genes, gene, x, y, counts = ps.load_transcripts(args.data / "outs")
    centers, W, H = whole_slide_spots(x, y)
    dist, idx = cKDTree(centers).query(np.c_[x, y], distance_upper_bound=ps.SPOT_RADIUS)
    inside = np.isfinite(dist)
    cnts = np.bincount(idx[inside] * len(genes) + gene[inside], minlength=len(centers) * len(genes))
    cnts = pd.DataFrame(cnts.reshape(len(centers), len(genes)), columns=genes,
                        index=pd.Index([f"spot{i:05d}" for i in range(len(centers))], name="spot"))
    print(f"{len(centers)} spots, {cnts.to_numpy().sum()} transcripts inside spots; region {W:.0f} x {H:.0f} um")

    cnts.to_csv(args.prefix / "cnts.tsv", sep="\t")
    pd.DataFrame({"x": centers[:, 0] / PIXEL_UM, "y": centers[:, 1] / PIXEL_UM},
                 index=cnts.index).to_csv(args.prefix / "locs-raw.tsv", sep="\t")
    pd.DataFrame({"spot": cnts.index, "x_um": centers[:, 0], "y_um": centers[:, 1]}).to_csv(
        args.prefix / "spots.csv", index=False)
    (args.prefix / "radius-raw.txt").write_text(f"{ps.SPOT_RADIUS / PIXEL_UM}\n")
    (args.prefix / "pixel-size-raw.txt").write_text(f"{PIXEL_UM}\n")
    (args.prefix / "pixel-size.txt").write_text(f"{PIXEL_UM}\n")
    (args.prefix / "gene-names.txt").write_text("\n".join(genes) + "\n")

    if args.dapi:
        Image.fromarray(dapi_rgb(args.data, W, H)).save(args.prefix / "he-raw.jpg", quality=95)
    elif not args.skip_he:
        Image.fromarray(warp_he(args.data, W, H)).save(args.prefix / "he-raw.jpg", quality=95)
    print("done")


if __name__ == "__main__":
    main()
