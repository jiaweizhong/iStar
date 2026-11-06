#!/usr/bin/env python
"""R1 (report, "第三轮审稿意见 R1–R3"): exactly count-preserving alternatives to the Xenium reference. Under iStar's
binary spot-disc mask S, two rewrites of the truth x leave every spot sum, and hence the spot-count distribution, exactly
unchanged (S x' = S x; Proposition 1 applies): 'rot' rotates x by 180 degrees inside every disc (discs are symmetric, so
the set of values and the TV inside the disc are unchanged), 'uni' replaces it by its mean inside the disc. Gaps are
left at the truth. Per test ROI x dense gene at 8 um, over the superpixels of the discs lying wholly inside the ROI:
D = sum|x' - x| / sum x against the split-half reference sum|h1 - h2| / sum h2 on the same superpixels, and the
4-neighbour TV ratio TV(x') / TV(x) over the ROI. Output: results/phase1/review/exact_alternatives{,_summary}.csv."""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "istar"))
import istar_audit as ia  # noqa: E402
import phase0_audits as pa  # noqa: E402
import phase1_aggregate as pg  # noqa: E402
from image import get_disk_mask  # noqa: E402

NB = 128  # 1 mm ROI at 8 um


def tv(v):
    return np.abs(np.diff(v, axis=0)).sum((0, 1)) + np.abs(np.diff(v, axis=1)).sum((0, 1))


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--section", action="append", required=True, help="name=data_dir=formal_dir")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    rows = []
    for name, data, formal in (x.split("=") for x in args.section):
        data, formal = Path(data), Path(formal)
        prefix = data / "istar"
        names = (prefix / "gene-names.txt").read_text().split()
        shape = ia.load_pickle(prefix / "cnts-super" / f"{names[0]}.pickle").shape
        genes, maps = pg.whole_slide_maps(data, shape)
        panel = pd.read_csv(formal / "genes.csv")
        dense = [g for g in panel[panel.stratum.isin(pa.DENSE)].gene if g in genes]
        k = [genes.index(g) for g in dense]
        X, H1, H2 = (maps[m][:, k].reshape(shape[0], shape[1], len(k)) for m in ("truth", "h1", "h2"))
        del maps
        locs = pd.read_csv(prefix / "locs.tsv", sep="\t", index_col=0)
        rc = np.round(locs[["y", "x"]].to_numpy() / 16).astype(int)
        disk = get_disk_mask(int(open(prefix / "radius.txt").read().split()[0]) / 16)
        off = np.argwhere(disk) - np.array(disk.shape) // 2
        rois = pd.read_csv(formal / "rois.csv")
        for r in rois[rois.role == "test"].itertuples():
            r0, c0 = int(r.y0 / pg.SUPER_UM), int(r.x0 / pg.SUPER_UM)
            x, h1, h2 = (A[r0:r0 + NB, c0:c0 + NB].astype(np.float64) for A in (X, H1, H2))
            xr, xu = x.copy(), x.copy()
            inside = np.zeros((NB, NB), bool)
            n_spots = 0
            for cy, cx in rc - [r0, c0]:
                py, px = cy + off[:, 0], cx + off[:, 1]
                if py.min() < 0 or px.min() < 0 or py.max() >= NB or px.max() >= NB:
                    continue
                n_spots += 1
                inside[py, px] = True
                xr[py, px] = x[cy - off[:, 0], cx - off[:, 1]]
                xu[py, px] = x[py, px].mean(0)
            assert np.allclose(xr[inside].sum(0), x[inside].sum(0)) and np.allclose(xu[inside].sum(0), x[inside].sum(0))
            den, fden = x[inside].sum(0), h2[inside].sum(0)
            floor = np.abs(h1[inside] - h2[inside]).sum(0) / np.maximum(fden, 1e-12)
            tvx = tv(x)
            for alt, xa in (("rot", xr), ("uni", xu)):
                D = np.abs(xa[inside] - x[inside]).sum(0) / np.maximum(den, 1e-12)
                tr = tv(xa) / np.maximum(tvx, 1e-12)
                for j, g in enumerate(dense):
                    if den[j] > 0 and fden[j] > 0:
                        rows.append({"section": name, "roi": r.roi, "gene": g, "alt": alt, "n_spots": n_spots,
                                     "D": D[j], "floor": floor[j], "tv_ratio": tr[j]})
        print(name, "done", flush=True)
        del X, H1, H2
    R = pd.DataFrame(rows)
    args.out.mkdir(parents=True, exist_ok=True)
    R.to_csv(args.out / "exact_alternatives.csv", index=False)
    R["exceeds"] = R.D > R.floor
    R["ratio"] = R.D / R.floor
    S = R.groupby(["section", "alt"]).agg(n=("D", "size"), frac_exceeds=("exceeds", "mean"),
                                          median_D=("D", "median"), median_floor=("floor", "median"),
                                          median_ratio=("ratio", "median"), median_tv_ratio=("tv_ratio", "median"))
    rng = np.random.default_rng(0)
    for (sec, alt), g in R.groupby(["section", "alt"]):  # bootstrap over ROI x gene pairs
        e = g.exceeds.to_numpy()
        b = e[rng.integers(0, e.size, (2000, e.size))].mean(1)
        S.loc[(sec, alt), "frac_lo"], S.loc[(sec, alt), "frac_hi"] = np.quantile(b, [0.025, 0.975])
    S.reset_index().to_csv(args.out / "exact_alternatives_summary.csv", index=False)
    pd.set_option("display.width", 200)
    print(S.round(3).to_string())


if __name__ == "__main__":
    main()
