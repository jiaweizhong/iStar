#!/usr/bin/env python
"""Convert one section's pseudo-Visium input (the same spots and counts iStar trains on) to XFuse's data.h5,
mirroring xfuse/convert/visium.py: BOX-downscaled H&E, spot label image, GrabCut tissue mask seeded by the spots and the H&E background.
Two extra annotations carry the 8 um superpixel row / column of every pixel, so predictions map back exactly."""
import argparse
import sys
from pathlib import Path

import cv2 as cv
import numpy as np
import pandas as pd
from PIL import Image
from scipy.ndimage import distance_transform_edt

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "xfuse"))
from xfuse.convert.utility import Spot, find_margin, labels_from_spots, mask_tissue, write_data  # noqa: E402
from xfuse.utility.core import rescale  # noqa: E402

SPX = 16  # superpixel side in 0.5 um pixels (8 um)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--prefix", type=Path, required=True, help="iStar prefix (he.jpg, locs.tsv, radius.txt, cnts.tsv)")
    ap.add_argument("--scale", type=float, required=True, help="image scale relative to 0.5 um/px")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    Image.MAX_IMAGE_PIXELS = None
    he = np.array(Image.open(args.prefix / "he.jpg").convert("RGB"))
    full = he.shape[:2]
    image = rescale(he, args.scale, Image.BOX)
    locs = pd.read_csv(args.prefix / "locs.tsv", sep="\t", index_col=0)
    radius = float(open(args.prefix / "radius.txt").read().split()[0]) * args.scale
    cnts = pd.read_csv(args.prefix / "cnts.tsv", sep="\t", index_col=0).loc[locs.index]
    counts = pd.DataFrame(cnts.to_numpy(float), columns=cnts.columns,
                          index=pd.Index(range(1, len(cnts) + 1), name="n")).astype(pd.SparseDtype("float", 0))
    spots = [Spot(x=x * args.scale, y=y * args.scale, r=radius) for x, y in locs[["x", "y"]].to_numpy()]
    label = np.zeros(image.shape[:2], np.int16)
    labels_from_spots(label, spots)
    # superpixel index of each downscaled pixel centre, + 1 so that 0 stays free
    rows = np.minimum(((np.arange(image.shape[0]) + 0.5) / args.scale // SPX).astype(int), full[0] // SPX - 1) + 1
    cols = np.minimum(((np.arange(image.shape[1]) + 0.5) / args.scale // SPX).astype(int), full[1] // SPX - 1) + 1
    annotation = {"spx_row": np.repeat(rows[:, None], image.shape[1], 1).astype(np.uint16),
                  "spx_col": np.repeat(cols[None, :], image.shape[0], 0).astype(np.uint16)}

    # write_data pads its crop with the border median of every annotation: a 0 frame makes the padding 0 here
    valid = np.ones(image.shape[:2], np.uint8)
    valid[[0, 1, -2, -1], :] = valid[:, [0, 1, -2, -1]] = 0  # outermost 2 pixels, inside the [1:-1] crop below
    annotation["valid"] = valid
    col_mask, row_mask = find_margin(image)
    image, label = image[row_mask][:, col_mask][1:-1, 1:-1], label[row_mask][:, col_mask][1:-1, 1:-1]
    annotation = {k: v[row_mask][:, col_mask][1:-1, 1:-1] for k, v in annotation.items()}
    # pseudo spots exist only in tissue, so there are no out-of-tissue spots to seed the background as in
    # visium.run. Their role goes to H&E background (Otsu on grey levels; Space Ranger's in_tissue flag is also
    # read off the H&E): definite background beyond two spot pitches (200 um) from any spot, probable background
    # nearer; every spot stays definite foreground and the rest probable foreground.
    grey = cv.cvtColor(image, cv.COLOR_RGB2GRAY)
    _, white = cv.threshold(grey, 0, 1, cv.THRESH_BINARY + cv.THRESH_OTSU)
    white = white.astype(bool)
    far = distance_transform_edt(label == 0) > 400 * args.scale
    initial = np.where(label != 0, cv.GC_FGD,
                       np.where(white, np.where(far, cv.GC_BGD, cv.GC_PR_BGD), cv.GC_PR_FGD))
    counts, label = mask_tissue(image, counts, label, initial_mask=initial.astype(np.uint8))
    print(f"background (zero-count label): {(label == 1).mean():.3f} of pixels", flush=True)
    write_data(counts, image, label, type_label="ST",
               annotation={k: (v, {int(x): str(x) for x in np.unique(v)}) for k, v in annotation.items()},
               auto_rotate=False, path=str(args.out / "data.h5"))
    print(f"{args.out}: image {image.shape}, {len(locs)} spots, {cnts.shape[1]} genes", flush=True)


if __name__ == "__main__":
    main()
