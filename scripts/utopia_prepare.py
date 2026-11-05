#!/usr/bin/env python
"""Convert one Xenium section to UTOPIA's input layout (README "Input data needed for UTOPIA"):
HE/he.png at 0.5 um/px padded to multiples of 224, transcripts/tr_image_scale_1.npy (8 um superpixel counts of all
panel genes, uint16), transcripts/idx_to_gene.pickle, and targets_to_infer.json (our dense genes, null 0.05)."""
import argparse
import json
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import phase0_audits as pa  # noqa: E402
import phase0_smoke as ps  # noqa: E402

PAD, SPX = 224, 16  # UTOPIA: image sides divisible by 224, superpixel 16 px = 8 um
NULL = 0.05  # UTOPIA default null number for genes (demo targets_to_infer.json)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data", type=Path, required=True, help="section dir with outs/ and istar/")
    ap.add_argument("--formal", type=Path, required=True, help="formal Phase 0 dir (genes.csv)")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    Image.MAX_IMAGE_PIXELS = None
    he = np.array(Image.open(args.data / "istar" / "he.jpg").convert("RGB"))
    assert float((args.data / "istar" / "pixel-size.txt").read_text()) == 0.5
    pad = [(0, (-s) % PAD) for s in he.shape[:2]] + [(0, 0)]
    he = np.pad(he, pad, constant_values=255)
    (args.out / "HE").mkdir(parents=True, exist_ok=True)
    Image.fromarray(he).save(args.out / "HE" / "he.png")
    shape = (he.shape[0] // SPX, he.shape[1] // SPX)

    names, gene, x, y, _ = ps.load_transcripts(args.data / "outs")
    r, c = (y // 8).astype(int), (x // 8).astype(int)
    ok = (r >= 0) & (c >= 0) & (r < shape[0]) & (c < shape[1])
    n = shape[0] * shape[1]
    tr = np.bincount((r[ok] * shape[1] + c[ok]) * len(names) + gene[ok], minlength=n * len(names))
    tr = np.minimum(tr, np.iinfo(np.uint16).max).astype(np.uint16).reshape(shape + (len(names),))
    (args.out / "transcripts").mkdir(exist_ok=True)
    np.save(args.out / "transcripts" / "tr_image_scale_1.npy", tr)
    with open(args.out / "transcripts" / "idx_to_gene.pickle", "wb") as f:
        pickle.dump(dict(enumerate(names.tolist())), f)

    panel = pd.read_csv(args.formal / "genes.csv")
    dense = panel[panel.stratum.isin(pa.DENSE)].gene.tolist()
    targets = {"gene_groups": [{"null_number": NULL, "groups": [{"genes": [g]} for g in dense]}], "ct_groups": []}
    (args.out / "targets_to_infer.json").write_text(json.dumps(targets, indent=2))
    print(f"{args.out}: he {he.shape}, tr {tr.shape}, {len(dense)} target genes", flush=True)


if __name__ == "__main__":
    main()
