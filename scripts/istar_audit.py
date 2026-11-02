#!/usr/bin/env python
"""Audit 5: how much of the spot-level ambiguity does iStar's H&E prior resolve (record §3, Audit 5 rules).

Subcommands
  shuffle   copy an iStar prefix with its H&E embeddings permuted across tissue superpixels
  evaluate  compare iStar predictions (HIPT, shuffled, DINOv3, single seeds) with Xenium truth on the
            formal-run test ROIs: gap-filling fraction F, prior sensitivity (H3), spot fit
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
import torch
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "istar"))
import phase0_audits as pa  # noqa: E402
import phase0_smoke as ps  # noqa: E402
import phase0_stats as st  # noqa: E402

SUPER_UM = 8.0  # iStar superpixel: 16 px at 0.5 um/px
INTERP_SIGMA = 50.0
RES = (8, 16, 32)
LINKED = ("he.jpg", "cnts.tsv", "locs.tsv", "radius.txt", "gene-names.txt", "pixel-size.txt", "spots.csv")


def load_pickle(path):
    import pickle
    with open(path, "rb") as f:
        return pickle.load(f)


def tissue_mask_superpixels(data, shape):
    """64 um tissue bins (same rule as the ROI selection) expanded to the 8 um superpixel grid."""
    _, _, x, y, _ = ps.load_transcripts(data / "outs")
    feat_bin = 64
    ok = (x >= 0) & (y >= 0)
    ix, iy = (x[ok] // feat_bin).astype(int), (y[ok] // feat_bin).astype(int)
    nx, ny = ix.max() + 1, iy.max() + 1
    H = np.bincount(iy * nx + ix, minlength=nx * ny).reshape(ny, nx)
    tissue = H >= 0.25 * np.median(H[H > 0])
    k = int(feat_bin / SUPER_UM)
    mask = np.zeros(shape, bool)
    up = np.repeat(np.repeat(tissue, k, 0), k, 1)
    mask[:min(shape[0], up.shape[0]), :min(shape[1], up.shape[1])] = up[:shape[0], :shape[1]]
    return mask


def cmd_shuffle(args):
    embs = load_pickle(args.prefix / "embeddings-hist.pickle")
    shape = embs["sub"][0].shape
    mask = tissue_mask_superpixels(args.data, shape)
    idx = np.flatnonzero(mask.ravel())
    perm = np.random.default_rng(0).permutation(idx)
    for group in ("cls", "sub"):
        embs[group] = [np.put(c.ravel(), idx, c.ravel()[perm]) or c for c in embs[group]]
    embs["rgb"] = np.stack([np.put(c.ravel(), idx, c.ravel()[perm]) or c for c in embs["rgb"]])
    args.out.mkdir(parents=True, exist_ok=True)
    import pickle
    with open(args.out / "embeddings-hist.pickle", "wb") as f:
        pickle.dump(embs, f, protocol=4)
    for name in LINKED:
        if not (args.out / name).exists():
            (args.out / name).symlink_to(args.prefix / name)
    print(f"shuffled {idx.size} tissue superpixels of {mask.size}")


def state_predictions(prefix, genes, rows, cols, device="cuda"):
    """Per-seed iStar predictions for the given superpixels, in iStar's count units (as in impute.predict)."""
    from impute import ForwardSumModel
    from image import get_disk_mask
    embs = load_pickle(prefix / "embeddings-hist.pickle")
    x = np.concatenate([embs["cls"], embs["sub"], embs["rgb"]])[:, rows, cols].T.astype(np.float32)
    cnts = pd.read_csv(prefix / "cnts.tsv", sep="\t", index_col=0)
    names = np.array(open(prefix / "gene-names.txt").read().split())
    order = cnts.var().to_numpy().argsort()[::-1]
    cnts = cnts.iloc[:, order][names].astype(np.float32)
    lo, hi = cnts.min(0).to_numpy(), cnts.max(0).to_numpy()
    mask_size = get_disk_mask(int(open(prefix / "radius.txt").read().split()[0]) / 16).sum()
    gi = np.array([np.flatnonzero(names == g)[0] for g in genes])
    out = []
    for state in sorted((prefix / "states").glob("*/model.pt")):
        model = ForwardSumModel.load_from_checkpoint(str(state), map_location=device).to(device).eval()
        with torch.no_grad():
            y = model(torch.tensor(x, device=device)).cpu().numpy()[:, gi]
        out.append(y * ((hi - lo)[gi] / mask_size) + lo[gi] / mask_size)
    return np.stack(out)  # (n_states, n_superpixels, n_genes)


def interp_prediction(spots, cnts, centers_um, genes):
    """No-H&E baseline: Gaussian-kernel interpolation of spot densities, in counts per 8 um superpixel."""
    tree = cKDTree(spots)
    dens = cnts[genes].to_numpy(float) / (np.pi * ps.SPOT_RADIUS ** 2)
    pairs = tree.query_ball_point(centers_um, 3 * INTERP_SIGMA)
    out = np.zeros((len(centers_um), len(genes)))
    for j, nb in enumerate(pairs):
        if nb:
            w = np.exp(-((spots[nb] - centers_um[j]) ** 2).sum(1) / (2 * INTERP_SIGMA ** 2))
            out[j] = w @ dens[nb] / w.sum()
    return out * SUPER_UM ** 2


def block(v, f):
    n = v.shape[0]
    return v.reshape(n // f, f, n // f, f).sum((1, 3)).ravel()


def metrics(x, ref, nb):
    dummy = sp.csr_matrix((1, x.size))
    pairs, D = ps.grid_edges(nb)
    row = ps.compare(x, ref, np.ones(x.size), nb, {"all": np.ones(x.size, bool)}, pairs, D, dummy,
                     np.zeros(1), np.zeros(1))[0]
    return {k: row.get(k, np.nan) for k in pa.METRICS}


def cmd_evaluate(args):
    rois = pd.read_csv(args.formal / "rois.csv")
    rois = rois[rois.role == "test"]
    panel = pd.read_csv(args.formal / "genes.csv")
    panel = panel[panel.stratum.isin(pa.DENSE)]
    genes_all, gene_all, x, y, _ = ps.load_transcripts(args.data / "outs")
    prefix = {"hipt": args.prefix, **{name: Path(p) for name, p in (v.split("=") for v in args.variant)}}
    spots = pd.read_csv(args.prefix / "spots.csv")[["x_um", "y_um"]].to_numpy()
    cnts = pd.read_csv(args.prefix / "cnts.tsv", sep="\t", index_col=0)
    nb8 = int(ps.ROI_SIZE / SUPER_UM)
    rows_out, fit_rows = [], []

    # spot fit of each variant's median prediction on all training spots
    for name, pre in prefix.items():
        locs = pd.read_csv(pre / "locs.tsv", sep="\t", index_col=0)
        r = np.round(locs[["y", "x"]].to_numpy() / 16).astype(int)
        from image import get_disk_mask
        disk = get_disk_mask(int(open(pre / "radius.txt").read().split()[0]) / 16)
        off = np.argwhere(disk) - np.array(disk.shape) // 2
        for g in panel.gene:
            pred = load_pickle(pre / "cnts-super" / f"{g}.pickle")
            rr = np.clip(r[:, None, 0] + off[None, :, 0], 0, pred.shape[0] - 1)
            cc = np.clip(r[:, None, 1] + off[None, :, 1], 0, pred.shape[1] - 1)
            spot_pred = np.nansum(pred[rr, cc], 1)
            obs = cnts[g].to_numpy(float)
            fit_rows.append({"variant": name, "gene": g, "spot_rel_l1": np.abs(spot_pred - obs).sum() / obs.sum(),
                             "spot_pearson": np.corrcoef(spot_pred, obs)[0, 1]})

    for roi in rois.itertuples():
        r0, c0 = int(roi.y0 / SUPER_UM), int(roi.x0 / SUPER_UM)
        rr, cc = np.meshgrid(np.arange(r0, r0 + nb8), np.arange(c0, c0 + nb8), indexing="ij")
        centers = np.c_[(cc.ravel() + 0.5) * SUPER_UM, (rr.ravel() + 0.5) * SUPER_UM]
        inside8 = np.isfinite(cKDTree(spots).query(centers, distance_upper_bound=ps.SPOT_RADIUS)[0])
        data = ps.crop(gene_all, x, y, (roi.x0, roi.y0))
        half = np.random.default_rng(ps.SEED).random(data[0].size) < 0.5
        truth = ps.superpixel_maps(*data, 8, len(genes_all))
        h1 = ps.superpixel_maps(*(a[half] for a in data), 8, len(genes_all))
        h2 = ps.superpixel_maps(*(a[~half] for a in data), 8, len(genes_all))
        preds = {name: np.stack([load_pickle(pre / "cnts-super" / f"{g}.pickle")[rr, cc].ravel() for g in panel.gene], 1)
                 for name, pre in prefix.items()}
        seeds = state_predictions(args.prefix, panel.gene.to_numpy(), rr.ravel(), cc.ravel())
        interp = interp_prediction(spots, cnts, centers, panel.gene.to_list())
        for gi, row in enumerate(panel.itertuples()):
            g8 = truth[row.code]
            for res in RES:
                f = int(res / SUPER_UM)
                nb = nb8 // f
                agg = (lambda v: block(np.nan_to_num(v).reshape(nb8, nb8), f))
                g_, fl_ = agg(g8), metrics(agg(h1[row.code]), agg(h2[row.code]), nb)
                key = {"roi": roi.roi, "res_um": res, "gene": row.gene, "stratum": row.stratum}
                d_interp = metrics(agg(interp[:, gi]), g_, nb)
                for name, p in preds.items():
                    m_ = metrics(agg(p[:, gi]), g_, nb)
                    rows_out.append({**key, "kind": "vs_truth", "variant": name, **m_,
                                     "floor_rel_l1": fl_["rel_l1"], "interp_rel_l1": d_interp["rel_l1"],
                                     "substantial_vs_truth": pa.substantial(m_, fl_)})
                    if name != "hipt":
                        m2 = metrics(agg(p[:, gi]), agg(preds["hipt"][:, gi]), nb)
                        rows_out.append({**key, "kind": "vs_hipt", "variant": name, **m2,
                                         "substantial": pa.substantial(m2, fl_)})
                rows_out.append({**key, "kind": "vs_truth", "variant": "interp", **d_interp,
                                 "floor_rel_l1": fl_["rel_l1"]})
                for s in range(1, seeds.shape[0]):
                    m3 = metrics(agg(seeds[s, :, gi]), agg(seeds[0, :, gi]), nb)
                    rows_out.append({**key, "kind": "vs_seed0", "variant": f"seed{s}", **m3,
                                     "substantial": pa.substantial(m3, fl_)})
                if res == 8:
                    for support, mask in (("inside", inside8), ("gap", ~inside8)):
                        p8 = np.nan_to_num(preds["hipt"][:, gi])
                        rows_out.append({**key, "kind": f"vs_truth_{support}", "variant": "hipt",
                                         "rel_l1": np.abs(p8 - g8)[mask].sum() / max(g8[mask].sum(), 1e-12),
                                         "interp_rel_l1": np.abs(interp[mask, gi] - g8[mask]).sum() / max(g8[mask].sum(), 1e-12),
                                         "floor_rel_l1": np.abs(h1[row.code] - h2[row.code])[mask].sum() / max(h2[row.code][mask].sum(), 1e-12)})
        print(f"{roi.roi} done", flush=True)

    out = pd.DataFrame(rows_out)
    args.out.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.out / "istar_eval.csv", index=False)
    pd.DataFrame(fit_rows).to_csv(args.out / "istar_spot_fit.csv", index=False)

    rng = np.random.default_rng(st.SEED)
    summ = []
    t = out[(out.kind == "vs_truth") & (out.variant == "hipt")].copy()
    for floor_scale, label in ((1.0, "F"), (1 / np.sqrt(2), "F_fullDepthFloor")):
        t[label] = (t.interp_rel_l1 - t.rel_l1) / (t.interp_rel_l1 - floor_scale * t.floor_rel_l1)
    for res in RES:
        for label in ("F", "F_fullDepthFloor"):
            summ.append({"quantity": label, "res_um": res, **dict(zip(("estimate", "ci_lo", "ci_hi"), pa.boot(t, label, rng, res)))})
        for v in out[out.kind == "vs_truth"].variant.unique():
            summ.append({"quantity": f"rel_l1_{v}", "res_um": res, **dict(zip(("estimate", "ci_lo", "ci_hi"),
                         pa.boot(out[(out.kind == "vs_truth") & (out.variant == v)], "rel_l1", rng, res)))})
        summ.append({"quantity": "rel_l1_floor", "res_um": res, **dict(zip(("estimate", "ci_lo", "ci_hi"),
                     pa.boot(t, "floor_rel_l1", rng, res)))})
        for kind in ("vs_hipt", "vs_seed0"):
            for v in out[out.kind == kind].variant.unique():
                summ.append({"quantity": f"h3_frac_substantial_{v}_{kind}", "res_um": res,
                             **dict(zip(("estimate", "ci_lo", "ci_hi"),
                                        pa.boot(out[(out.kind == kind) & (out.variant == v)], "substantial", rng, res)))})
    for support in ("inside", "gap"):
        s_ = out[out.kind == f"vs_truth_{support}"].copy()
        s_["F"] = (s_.interp_rel_l1 - s_.rel_l1) / (s_.interp_rel_l1 - s_.floor_rel_l1)
        summ.append({"quantity": f"F_{support}", "res_um": 8, **dict(zip(("estimate", "ci_lo", "ci_hi"), pa.boot(s_, "F", rng)))})
    summ = pd.DataFrame(summ)
    summ.to_csv(args.out / "summary.csv", index=False)

    def get(q, res):
        return summ[(summ.quantity == q) & (summ.res_um == res)].iloc[0]

    verdict = {}
    for res in RES:
        f = get("F", res)
        verdict[f"F_{res}um"] = ("基本没填上" if f.ci_hi < 0.25 else "基本填上" if f.ci_lo > 0.75 else "部分填上")
    sh = summ[(summ.quantity.str.contains("shuffled")) & (summ.res_um == 8)]
    verdict["h3_hipt_vs_shuffled_8um_lo_ge_0.5"] = bool(len(sh) and sh.ci_lo.iloc[0] >= 0.5)
    (args.out / "verdict.json").write_text(json.dumps(verdict, indent=2, ensure_ascii=False))
    pd.set_option("display.width", 200)
    print(summ.round(3).to_string(index=False))
    print(pd.DataFrame(fit_rows).groupby("variant")[["spot_rel_l1", "spot_pearson"]].median().round(3))
    print(json.dumps(verdict, indent=2, ensure_ascii=False))


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("shuffle")
    s.add_argument("--data", type=Path, required=True)
    s.add_argument("--prefix", type=Path, required=True)
    s.add_argument("--out", type=Path, required=True)
    e = sub.add_parser("evaluate")
    e.add_argument("--data", type=Path, required=True)
    e.add_argument("--prefix", type=Path, required=True, help="HIPT iStar prefix")
    e.add_argument("--variant", action="append", default=[], help="name=prefix of another iStar run")
    e.add_argument("--formal", type=Path, required=True)
    e.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    {"shuffle": cmd_shuffle, "evaluate": cmd_evaluate}[args.cmd](args)


if __name__ == "__main__":
    main()
