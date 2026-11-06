#!/usr/bin/env python
"""Calibration representativeness (exploratory, rules in the report, "校准代表性实验"): repeated random splits of
512 um tiles into test and calibration sets of different size and histology match, scoring the empirical FDP of
U0 / U1 / U1f / G conformal selection of positions above the spot-derived threshold."""
import argparse
import json
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import istar_audit as ia  # noqa: E402
import phase0_audits as pa  # noqa: E402
import phase0_smoke as ps  # noqa: E402
import phase1_selection as psel  # noqa: E402

TILE = 64  # superpixels per side: 512 um
RES = (8, 16, 32)
N_REP, N_TEST, Q, TOP = 50, 8, 0.1, 0.90
N_PCS, N_CLUSTERS, MIN_CLUSTER, MIN_R = 50, 15, 20, 10
DESIGNS = (("random", 3), ("random", 12), ("random", 48), ("matched", 12), ("mismatched", 12), ("mismatched", 48))
OCC_RES = 16


def load_section(data, formal, model="istar"):
    """model: directory (under data) whose cnts-super supplies the conformal scores; features, spots and tiles always
    come from iStar's inputs, so splits and histology clusters are identical across models (E1)."""
    prefix = data / "istar"
    panel = pd.read_csv(formal / "genes.csv")
    genes = panel[panel.stratum.isin(pa.DENSE)].gene.tolist()
    with open(prefix / "cnts-super" / f"{genes[0]}.pickle", "rb") as f:
        shape = pickle.load(f).shape
    names, gene, x, y, _ = ps.load_transcripts(data / "outs")
    code = {g: i for i, g in enumerate(names)}
    keep = np.isin(gene, [code[g] for g in genes])
    remap = np.full(len(names), -1)
    remap[[code[g] for g in genes]] = np.arange(len(genes))
    r, c = (y[keep] // 8).astype(int), (x[keep] // 8).astype(int)
    ok = (r >= 0) & (c >= 0) & (r < shape[0]) & (c < shape[1])
    n = shape[0] * shape[1]
    truth = np.bincount((r[ok] * shape[1] + c[ok]) * len(genes) + remap[gene[keep]][ok],
                        minlength=n * len(genes)).reshape(shape + (len(genes),)).astype(np.float32)
    pred = np.stack([np.nan_to_num(pickle.load(open(data / model / "cnts-super" / f"{g}.pickle", "rb"))) for g in genes], -1)
    tissue = ia.tissue_mask_superpixels(data, shape)
    spots = pd.read_csv(prefix / "spots.csv")[["x_um", "y_um"]].to_numpy()
    rr, cc = np.mgrid[0:shape[0], 0:shape[1]]
    centers = np.c_[(cc.ravel() + 0.5) * 8, (rr.ravel() + 0.5) * 8]
    inside = np.isfinite(cKDTree(spots).query(centers, distance_upper_bound=ps.SPOT_RADIUS)[0]).reshape(shape)
    embs = ia.load_pickle(prefix / "embeddings-hist.pickle")
    feat = np.concatenate([np.stack(embs["cls"]), np.stack(embs["sub"])]).astype(np.float32)  # (C, H, W)
    cnts = pd.read_csv(prefix / "cnts.tsv", sep="\t", index_col=0)[genes].to_numpy(float) / (np.pi * ps.SPOT_RADIUS ** 2)
    tau = {res: np.quantile(cnts * res ** 2, TOP, axis=0) for res in RES}
    # tiles with >= 90% tissue and finite features
    tiles = []
    for i in range(shape[0] // TILE):
        for j in range(shape[1] // TILE):
            sl = (slice(i * TILE, (i + 1) * TILE), slice(j * TILE, (j + 1) * TILE))
            if tissue[sl].mean() >= 0.9 and np.isfinite(feat[(slice(None),) + sl]).all():
                tiles.append(sl)
    blocks = {}
    for res in RES:
        f = res // 8
        nb = TILE // f

        def blk(a, op):
            return getattr(a.reshape((nb, f, nb, f) + a.shape[2:]), op)((1, 3))
        P = np.stack([blk(pred[sl], "sum").reshape(nb * nb, -1) for sl in tiles])
        G = np.stack([blk(truth[sl], "sum").reshape(nb * nb, -1) for sl in tiles])
        I = np.stack([(blk(inside[sl].astype(float), "mean") > 0.5).ravel() for sl in tiles])
        F = np.stack([blk(np.moveaxis(feat[(slice(None),) + sl], 0, -1), "mean").reshape(nb * nb, -1) for sl in tiles])
        z = PCA(N_PCS, random_state=0).fit_transform(F.reshape(-1, F.shape[-1]))
        CL = KMeans(N_CLUSTERS, n_init=10, random_state=0).fit_predict(z).reshape(len(tiles), nb * nb)
        blocks[res] = {"P": P, "G": G, "I": I, "CL": CL, "tau": tau[res]}
        print(f"  res {res}: {len(tiles)} tiles", flush=True)
    return genes, blocks


def conformal_p(null_scores, n_total, test_scores):
    null = np.sort(null_scores)
    return (1 + null.size - np.searchsorted(null, test_scores, side="left")) / (n_total + 1)


def bh_groups(pv, groups):
    sel = np.zeros(pv.size, bool)
    for g in np.unique(groups):
        idx = np.flatnonzero(groups == g)
        sel[idx] = psel.bh(pv[idx], Q)
    return sel


def run_methods(b, cal, test):
    """Selections of U0, U1, U1f, G for one split of tiles; returns (dict method -> selection, positives)."""
    flat = [a[idx].reshape(-1, *a.shape[2:]) for idx in (cal, test) for a in (b["P"], b["G"], b["I"], b["CL"])]
    return select(*flat, b["tau"])


def select(pc, gc, ic, cc, pt, gt, it, ct, tau):
    """Conformal selection on flattened calibration (c) and test (t) positions x genes."""
    n_gene = pc.shape[-1]
    pos = gt > tau
    out = {m: np.zeros(pt.shape, bool) for m in ("U0", "U1", "U1f", "G")}
    p_u0, p_u1 = np.ones(pt.shape), np.ones(pt.shape)
    for k in range(n_gene):
        null = gc[:, k] <= tau[k]
        p_u0[:, k] = conformal_p(pc[null, k], len(pc), pt[:, k])
        p_u1[:, k] = p_u0[:, k]
        for cl in np.unique(ct):
            m_c, m_t = cc == cl, ct == cl
            if m_c.sum() >= MIN_CLUSTER:
                p_u1[m_t, k] = conformal_p(pc[m_c & null, k], m_c.sum(), pt[m_t, k])
        out["U0"][:, k] = psel.bh(p_u0[:, k], Q)
        out["U1"][:, k] = psel.bh(p_u1[:, k], Q)
        out["U1f"][:, k] = bh_groups(p_u1[:, k], ct)
    sc, st_ = pc / tau, pt / tau
    p_g = np.ones(pt.shape)
    for ins in (False, True):
        mc, mt = ic == ins, it == ins
        null = (gc <= tau) & mc[:, None]
        p_g[mt] = conformal_p(sc[null], mc.sum() * n_gene, st_[mt].ravel()).reshape(mt.sum(), n_gene)
    for k in range(n_gene):
        out["G"][:, k] = psel.bh(p_g[:, k], Q)
    return out, pos


def occupancy(CL, idx):
    h = np.bincount(CL[idx].ravel(), minlength=N_CLUSTERS).astype(float)
    return h / h.sum()


def choose(design, n, test, pool, CL, rng):
    occ_t = occupancy(CL, test)
    n = min(n, len(pool))
    if design == "random":
        return rng.choice(pool, n, replace=False)
    if design == "mismatched":
        d = np.array([np.abs(occupancy(CL, [t]) - occ_t).sum() for t in pool])
        return pool[np.argsort(-d)[:n]]
    chosen, rest = [], list(pool)
    for _ in range(n):  # matched: greedy L1 match of the pooled occupancy
        best = min(rest, key=lambda t: np.abs(occupancy(CL, chosen + [t]) - occ_t).sum())
        chosen.append(best)
        rest.remove(best)
    return np.array(chosen)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--section", action="append", required=True, help="name=data_dir=formal_dir")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    rows = []
    for name, data, formal in (s.split("=") for s in args.section):
        print(name, flush=True)
        genes, blocks = load_section(Path(data), Path(formal))
        n_tiles = blocks[8]["P"].shape[0]
        CLo = blocks[OCC_RES]["CL"]
        for rep in range(N_REP):
            rng = np.random.default_rng(rep)
            test = rng.choice(n_tiles, N_TEST, replace=False)
            pool = np.setdiff1d(np.arange(n_tiles), test)
            for design, n in DESIGNS:
                cal = choose(design, n, test, pool, CLo, rng)
                occ_dist = float(np.abs(occupancy(CLo, cal) - occupancy(CLo, test)).sum())
                for res in RES:
                    b = blocks[res]
                    sel, pos = run_methods(b, cal, test)
                    gc = b["G"][cal].reshape(-1, len(genes))
                    null_gap = float(np.mean(np.abs((gc <= b["tau"]).mean(0) - (~pos).mean(0))))
                    for m, s in sel.items():
                        R, V = int(s.sum()), int((s & ~pos).sum())
                        rows.append({"section": name, "rep": rep, "design": design, "n_cal": len(cal), "res_um": res,
                                     "method": m, "R": R, "V": V, "FDP": V / max(R, 1),
                                     "recall": float((s & pos).sum() / max(pos.sum(), 1)),
                                     "occ_dist": occ_dist, "null_frac_gap": null_gap})
            if rep % 10 == 9:
                print(f"  rep {rep + 1} done", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(args.out / "calib_repr_rows.csv", index=False)
    rng = np.random.default_rng(0)
    summ = []
    for key, d in df.groupby(["section", "design", "n_cal", "res_um", "method"]):
        draws = rng.choice(d.FDP.to_numpy(), (2000, len(d))).mean(1)
        summ.append(dict(zip(("section", "design", "n_cal", "res_um", "method"), key),
                         mean_FDP=d.FDP.mean(), ci_lo=np.percentile(draws, 2.5), ci_hi=np.percentile(draws, 97.5),
                         frac_FDP_gt_q=(d.FDP > Q).mean(), mean_R=d.R.mean(), mean_V=d.V.mean(),
                         frac_R_lt_10=(d.R < MIN_R).mean(), recall=d.recall.mean(),
                         occ_dist=d.occ_dist.mean(), null_frac_gap=d.null_frac_gap.mean()))
    summ = pd.DataFrame(summ)
    summ.to_csv(args.out / "calib_repr_summary.csv", index=False)
    pd.set_option("display.width", 250)
    print(summ.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
