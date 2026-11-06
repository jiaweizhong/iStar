#!/usr/bin/env python
"""Cross-method check 3 (report, "跨方法检验三：基于 spot 的内部验证能否发现底色"): count splitting on Colon.
  prepare : for each split seed, split every spot x gene count into Binomial(Y, 0.5) training and validation halves
            and set up one iStar-ablation directory per cell whose cnts.tsv is the training half
  evaluate: spot-level validation loss (Poisson deviance, MSE) of each cell against the validation half, overall and
            in the muscle test ROIs, with spot-bootstrap CIs for differences; truth-based muscle error ratio and
            whole-slide relative L1 of 2 x prediction; Kendall tau between the rankings; the regret of selecting by
            validation loss (muscle error ratio of the selected cell minus the best one), per split seed.
            "muscle" = the floor ROIs (--floor-rois; Colon: the two muscle ROIs; E3 on Breast Rep2: test_boundary).
            E5: CIs also from a spatial block bootstrap (512 um blocks of spots).
            E6 (Mouse Rep1): --floor-pairs roi:gene ... restricts the floor to those (ROI, gene) pairs; the floor
            ratio is then the median over the pairs and the restricted deviance sums only those genes in those ROIs."""
import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import kendalltau

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

CELLS = ("mse_elu", "mse_exp", "poisson_elu", "poisson_exp")
MUSCLE = ("test_boundary", "test_homogeneous")
PAIRS = None  # E6: tuple of (roi, gene) floor pairs, or None for whole-ROI floors
BLOCK_UM = 512.0
LINKS = ("embeddings-hist.pickle", "he.jpg", "locs.tsv", "radius.txt", "gene-names.txt", "pixel-size.txt", "spots.csv")
B = 2000
SEEDS = (0, 1, 2)


def prepare(data, seed):
    src = data / "istar"
    cnts = pd.read_csv(src / "cnts.tsv", sep="\t", index_col=0)
    rng = np.random.default_rng(seed)
    tr = rng.binomial(cnts.to_numpy().astype(np.int64), 0.5)
    va = cnts.to_numpy().astype(np.int64) - tr
    for name, m in (("train", tr), ("val", va)):
        pd.DataFrame(m, index=cnts.index, columns=cnts.columns).to_csv(src.parent / f"countsplit{seed}_{name}.tsv",
                                                                      sep="\t")
    for c in CELLS:
        d = data / f"istar_cs{seed}_{c}"
        d.mkdir(exist_ok=True)
        for f in LINKS:
            if not (d / f).exists():
                os.symlink(src / f, d / f)
        if not (d / "cnts.tsv").exists():
            os.symlink(src.parent / f"countsplit{seed}_train.tsv", d / "cnts.tsv")
    print("prepared", data, "seed", seed, "total counts train/val", tr.sum(), va.sum())


def deviance(y, mu, per_entry=False):
    mu = np.maximum(mu, 1e-8)
    d = 2 * (np.where(y > 0, y * np.log(np.maximum(y, 1e-300) / mu), 0) - (y - mu))
    return d if per_entry else d.sum(1)


def evaluate(data, formal, out):
    import phase1_rescale as pr
    s = pr.Section(data.name, data, formal)
    cells, k1s = [], []
    for seed in SEEDS:
        R, k1 = evaluate_seed(s, data, seed)
        cells.append(R.assign(seed=seed))
        k1s.append({"seed": seed} | k1)
    out.mkdir(parents=True, exist_ok=True)
    R, K = pd.concat(cells), pd.DataFrame(k1s)
    R.to_csv(out / "countsplit_cells.csv", index=False)
    K.to_csv(out / "countsplit_k1.csv", index=False)
    pd.set_option("display.width", 240)
    print(R.round(3).to_string(index=False))
    print(K.round(3).T.to_string())
    print("K1 holds in", int((K.worst_ranked_last_by_val & (K.dev_diff_lo > 0)).sum()), "of", len(K), "split seeds")


def evaluate_seed(s, data, seed):
    import phase1_aggregate as pg
    import phase1_rescale as pr
    va = pd.read_csv(data / f"countsplit{seed}_val.tsv", sep="\t", index_col=0)
    cnts_idx = pd.read_csv(data / "istar" / "cnts.tsv", sep="\t", index_col=0).index
    Yva = va.loc[cnts_idx, s.genes].to_numpy(np.float64)
    spots = pd.read_csv(data / "istar" / "spots.csv").set_index("spot").loc[cnts_idx]
    muscle = np.zeros(len(spots), bool)
    blk = pd.factorize(((spots.x_um // BLOCK_UM).astype(int) * 100000 + (spots.y_um // BLOCK_UM).astype(int)).to_numpy())[0]
    fm = np.zeros(Yva.shape, bool)  # floor mask over spot x gene
    for r in s.rois[s.rois.roi.isin(MUSCLE)].itertuples():
        w = pr.NB8 * pg.SUPER_UM
        in_roi = spots.x_um.between(r.x0, r.x0 + w).to_numpy() & spots.y_um.between(r.y0, r.y0 + w).to_numpy()
        if PAIRS is None:
            fm[in_roi] = True
        else:
            for roi, gene in PAIRS:
                if roi == r.roi:
                    fm[in_roi, s.genes.index(gene)] = True
        muscle |= in_roi & fm.any(1)
    maps = {c: pg.istar_maps(data / f"istar_cs{seed}_{c}", s.genes, s.shape) for c in CELLS}
    per_spot, per_spot_floor, rows = {}, {}, []
    t = pd.DataFrame(s.roi_rows({**{c: 2 * m for c, m in maps.items()}, "interp": s.interp}, "test"))
    t = t[t.res_um == 8]
    keep = [j for j in range(len(s.genes)) if s.truth[s.tissue, j].sum() > 0]
    for c, m in maps.items():
        mu = np.asarray(s.S @ m, dtype=np.float64)
        dmat = deviance(Yva, mu, per_entry=True)
        dev = dmat.sum(1)
        se2 = (Yva - mu) ** 2
        se = se2.sum(1)
        per_spot[c] = dev
        per_spot_floor[c] = np.where(fm, dmat, 0).sum(1)
        rec = {"cell": c, "val_deviance": dev.sum(), "val_mse": se.sum(),
               "val_deviance_muscle": per_spot_floor[c][muscle].sum(),
               "val_mse_muscle": np.where(fm, se2, 0).sum(1)[muscle].sum(),
               "val_deviance_floor_rois_allgenes": dev[muscle].sum(), "muscle_spots": int(muscle.sum())}
        for roi in MUSCLE:
            g = t[t.roi == roi]
            rec[f"ratio_{roi}"] = float((g[c] / g.interp).median())
        if PAIRS is None:
            rec["muscle_ratio_mean"] = np.mean([rec[f"ratio_{r}"] for r in MUSCLE])
        else:
            pr_ = [float((t[(t.roi == roi) & (t.gene == gene)][c] / t[(t.roi == roi) & (t.gene == gene)].interp).iloc[0])
                   for roi, gene in PAIRS]
            rec["muscle_ratio_mean"] = float(np.median(pr_))
        full = 2 * m
        rl1 = [np.abs(full[s.tissue, j] - s.truth[s.tissue, j]).sum() / s.truth[s.tissue, j].sum() for j in keep]
        rec["whole_rel_l1"] = float(np.median(rl1))
        rows.append(rec)
    R = pd.DataFrame(rows)
    worst = R.loc[R.muscle_ratio_mean.idxmax(), "cell"]
    best = R.loc[R.muscle_ratio_mean.idxmin(), "cell"]
    sel = R.loc[R.val_deviance.idxmin()]
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(Yva), (B, len(Yva)))
    diff = per_spot[worst] - per_spot[best]
    bs = diff[idx].sum(1)
    k1 = {"worst_muscle_cell": worst, "best_muscle_cell": best,
          "worst_ranked_last_by_val": bool(R.loc[R.val_deviance.idxmax(), "cell"] == worst),
          "dev_diff": float(diff.sum()), "dev_diff_lo": float(np.quantile(bs, 0.025)),
          "dev_diff_hi": float(np.quantile(bs, 0.975)), "selected_by_val": sel.cell,
          "regret_muscle_ratio": float(sel.muscle_ratio_mean - R.muscle_ratio_mean.min()),
          "regret_whole_rel_l1": float(sel.whole_rel_l1 - R.whole_rel_l1.min())}
    # E5: spatial block bootstrap of the same difference (blocks resampled with replacement)
    bsum = np.bincount(blk, weights=diff)
    bb = bsum[rng.integers(0, bsum.size, (B, bsum.size))].sum(1)
    k1 |= {"dev_diff_block_lo": float(np.quantile(bb, 0.025)), "dev_diff_block_hi": float(np.quantile(bb, 0.975)),
           "n_blocks": int(bsum.size)}
    mi = np.flatnonzero(muscle)
    diff = per_spot_floor[worst] - per_spot_floor[best]  # floor-restricted (identical to slide-wide per spot for ROI floors)
    bsm = diff[mi][rng.integers(0, mi.size, (B, mi.size))].sum(1)
    k1 |= {"dev_diff_muscle": float(diff[mi].sum()), "dev_diff_muscle_lo": float(np.quantile(bsm, 0.025)),
           "dev_diff_muscle_hi": float(np.quantile(bsm, 0.975))}
    mb = np.bincount(blk[mi], weights=diff[mi])
    mb = mb[np.unique(blk[mi])]
    bbm = mb[rng.integers(0, mb.size, (B, mb.size))].sum(1)
    k1 |= {"dev_diff_muscle_block_lo": float(np.quantile(bbm, 0.025)),
           "dev_diff_muscle_block_hi": float(np.quantile(bbm, 0.975)), "n_muscle_blocks": int(mb.size)}
    for a in ("val_deviance", "val_mse", "val_deviance_muscle", "val_deviance_floor_rois_allgenes"):
        for b in ("muscle_ratio_mean", "whole_rel_l1"):
            k1[f"tau_{a}_vs_{b}"] = float(kendalltau(R[a], R[b]).statistic)
    return R, k1


def main():
    global MUSCLE, PAIRS
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("mode", choices=("prepare", "evaluate"))
    ap.add_argument("--data", type=Path, default=Path("/data/datasets/10Xgenomics/xenium_colon_nondiseased"))
    ap.add_argument("--formal", type=Path, default=HERE.parent / "results/phase0/formal_colon")
    ap.add_argument("--out", type=Path, default=HERE.parent / "results/phase1/countsplit")
    ap.add_argument("--floor-rois", nargs="+", default=list(MUSCLE))
    ap.add_argument("--floor-pairs", nargs="+", default=None, help="roi:gene pairs (E6); overrides --floor-rois")
    args = ap.parse_args()
    MUSCLE = tuple(args.floor_rois)
    if args.floor_pairs:
        PAIRS = tuple(tuple(x.split(":")) for x in args.floor_pairs)
        MUSCLE = tuple(dict.fromkeys(r for r, _ in PAIRS))
    if args.mode == "prepare":
        for seed in SEEDS:
            prepare(args.data, seed)
    else:
        evaluate(args.data, args.formal, args.out)


if __name__ == "__main__":
    main()
