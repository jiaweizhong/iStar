#!/usr/bin/env python
"""E2 (report, "E2：误差中 spot 看得见的部分"): how much of each model's 8 um error is visible to any check that uses
the spot counts alone. The pseudo-spots do not overlap (45 um gaps, superpixels <= 32 um), so for a map p the spot data
see only S p, and the smallest L1 change that makes p agree with the observed counts Y is sum_i |S_i p - Y_i|
(with S the binary disc mask used everywhere else). Per gene: total error T = sum_tissue |p - g|, its in-spot part
I = sum_inside |p - g|, the spot-visible part V = sum_i |S_i p - Y_i| and the reference V0 = sum_i |S_i g - Y_i|
(disc-edge mismatch of the truth itself). Reported: v = V / T, gap share = 1 - I / T, the over-prediction share of V,
whole slide and in the test ROIs (floor ROIs separately); gene medians with gene-bootstrap CIs.
R2 (review): also A = sum_i |S_i (p - g)|, the net error that survives aggregation onto the discs ("aggregate_share"
A / T); |V - A| <= V0 by the triangle inequality."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import phase1_aggregate as pg  # noqa: E402
import phase1_interp_sensitivity as pis  # noqa: E402
import phase1_rescale as pr  # noqa: E402

B = 2000
EXTRA = {"colon": {"abl_mse_elu": "istar_abl_mse_elu", "abl_mse_exp": "istar_abl_mse_exp",
                   "abl_poisson_elu": "istar_abl_poisson_elu", "abl_poisson_exp": "istar_abl_poisson_exp"},
         "breast_rep1": {"istar_poisson": "istar_poisson"}, "breast_rep2": {"istar_poisson": "istar_poisson"}}
MODELS = {"scstgcn_hipt": "istar_scstgcn_hipt", "scstgcn_dinov3": "istar_scstgcn_dinov3",
          "scstgcn_phikon": "istar_scstgcn_phikon", "finest": "istar_finest"}
FLOOR = {"colon": ("test_boundary", "test_homogeneous"), "breast_rep2": ("test_boundary",)}


def parts(p, s, regions, inside, keep, chunk=24):
    """Per region: per-gene T, I, V, the over-prediction part of V and A; in gene chunks (float32 maps)."""
    out = {reg: [np.zeros(len(keep)) for _ in range(5)] for reg in regions}
    for a in range(0, len(keep), chunk):
        k = keep[a:a + chunk]
        pk = np.nan_to_num(p[:, k]).astype(np.float64)
        e = np.abs(pk - s.truth[:, k])
        sp_pred = np.asarray(s.S @ pk)
        r = sp_pred - s.Y[:, k]
        ra = sp_pred - np.asarray(s.S @ s.truth[:, k].astype(np.float64))
        del pk, sp_pred
        for reg, (sp_m, px_m) in regions.items():
            T, I, V, Vo, A = out[reg]
            T[a:a + len(k)] = e[px_m].sum(0)
            I[a:a + len(k)] = e[px_m & inside].sum(0)
            V[a:a + len(k)] = np.abs(r[sp_m]).sum(0)
            Vo[a:a + len(k)] = np.clip(r[sp_m], 0, None).sum(0)
            A[a:a + len(k)] = np.abs(ra[sp_m]).sum(0)
        del e, r, ra
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--section", action="append", required=True, help="name=data_dir=formal_dir")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(0)
    rows, genes_rows = [], []
    for name, data, formal in (x.split("=") for x in args.section):
        data = Path(data)
        s = pr.Section(name, data, Path(formal))
        keep = [k for k in range(len(s.genes)) if s.truth[s.tissue, k].sum() > 0]
        inside = s.owner >= 0
        spots = pd.read_csv(data / "istar" / "spots.csv").set_index("spot").loc[
            pd.read_csv(data / "istar" / "cnts.tsv", sep="\t", index_col=0).index]
        s.h1 = s.h2 = s.interp = None  # not needed here; frees memory
        loaders = {"istar": lambda: s.istar,
                   "interp_25": lambda: pis.interp(data / "istar", s.genes, s.shape, s.tissue, 25)}
        for m, d in {**MODELS, **EXTRA.get(name, {})}.items():
            if (data / d / "cnts-super").exists():
                loaders[m] = (lambda d=d: pg.istar_maps(data / d, s.genes, s.shape))
        regions = {"whole": (np.ones(len(spots), bool), s.tissue)}
        test = s.rois[s.rois.role == "test"]
        w = pr.NB8 * pg.SUPER_UM
        for kind, rset in (("floor", FLOOR.get(name, ())), ("other_test", tuple(set(test.roi) - set(FLOOR.get(name, ()))))):
            sp_m, px_m = np.zeros(len(spots), bool), np.zeros(s.tissue.size, bool)
            for r in test[test.roi.isin(rset)].itertuples():
                sp_m |= spots.x_um.between(r.x0, r.x0 + w).to_numpy() & spots.y_um.between(r.y0, r.y0 + w).to_numpy()
                r0, c0 = int(r.y0 / pg.SUPER_UM), int(r.x0 / pg.SUPER_UM)
                idx = ((np.arange(r0, r0 + pr.NB8)[:, None]) * s.shape[1] + np.arange(c0, c0 + pr.NB8)[None, :]).ravel()
                px_m[idx] = True
            if sp_m.any():
                regions[kind] = (sp_m, px_m & s.tissue)
        boot = rng.integers(0, len(keep), (B, len(keep)))
        res0 = parts(s.truth, s, regions, inside, keep)
        for m, load in {"truth": None, **loaders}.items():
            if m == "truth":
                res = {reg: (T, I, V, np.zeros_like(V), np.zeros_like(V)) for reg, (T, I, V, _, _) in res0.items()}
            else:
                p = load()
                res = parts(p, s, regions, inside, keep)
                del p
                if m == "istar":
                    s.istar = None
            for reg, (sp_m, px_m) in regions.items():
                T, I, V, Vo, A = res[reg]
                V0 = res0[reg][2]
                ok = T > 0
                v = np.where(ok, V / np.maximum(T, 1e-12), np.nan)
                gap = np.where(ok, 1 - I / np.maximum(T, 1e-12), np.nan)
                vb = np.nanmedian(v[boot], 1) if ok.any() else np.full(B, np.nan)
                ag = np.where(ok, A / np.maximum(T, 1e-12), np.nan)
                ab = np.nanmedian(ag[boot], 1) if ok.any() else np.full(B, np.nan)
                tsum = s.truth[px_m][:, keep].sum(0)
                rows.append({"section": name, "region": reg, "model": m, "n_genes": int(ok.sum()),
                             "n_spots": int(sp_m.sum()),
                             "visible_share": float(np.nanmedian(v)) if ok.any() else np.nan,
                             "vis_lo": float(np.quantile(vb, 0.025)), "vis_hi": float(np.quantile(vb, 0.975)),
                             "visible_share_pooled": float(V.sum() / max(T.sum(), 1e-12)),
                             "aggregate_share": float(np.nanmedian(ag)) if ok.any() else np.nan,
                             "agg_lo": float(np.quantile(ab, 0.025)), "agg_hi": float(np.quantile(ab, 0.975)),
                             "gap_share": float(np.nanmedian(gap)) if ok.any() else np.nan,
                             "over_share_of_V": float(Vo.sum() / max(V.sum(), 1e-12)) if m != "truth" else np.nan,
                             "rel_l1": float(np.median(T / np.maximum(tsum, 1e-12)))})
                genes_rows += [{"section": name, "region": reg, "model": m, "gene": s.genes[keep[j]], "T": T[j],
                                "I": I[j], "V": V[j], "V0": V0[j], "A": A[j]} for j in range(len(keep))]
            print(name, m, "done", flush=True)
        print(pd.DataFrame([r for r in rows if r["section"] == name]).round(3).to_string(index=False), flush=True)
        del s
    R = pd.DataFrame(rows)
    R.to_csv(args.out / "visible_error.csv", index=False)
    pd.DataFrame(genes_rows).to_csv(args.out / "visible_error_genes.csv.gz", index=False)
    # pre-registered checks
    W = R[R.region == "whole"]
    fit = W[W.model.isin(["istar", "abl_mse_elu", "abl_mse_exp", "abl_poisson_elu", "abl_poisson_exp", "istar_poisson"])]
    verdict = {"P1_istar_family_vis_hi_le_0.25": bool((fit.vis_hi <= 0.25).all()),
               "P1_max_vis_hi": float(fit.vis_hi.max())}
    for name in R.section.unique():
        F = R[(R.section == name) & (R.region == "floor")]
        if len(F):
            for m in ("istar", "abl_mse_elu"):
                f, wv = F[F.model == m], W[(W.section == name) & (W.model == m)]
                if len(f) and len(wv):
                    verdict[f"P2_{name}_{m}_floor_vis_lo_gt_whole_vis_hi"] = bool(f.vis_lo.iloc[0] > wv.vis_hi.iloc[0])
        i = W[(W.section == name) & (W.model == "istar")]
        for m in ("scstgcn_hipt", "scstgcn_dinov3", "scstgcn_phikon"):
            x = W[(W.section == name) & (W.model == m)]
            if len(x):
                verdict[f"P3_{name}_{m}_vis_lo_gt_istar_vis_hi"] = bool(x.vis_lo.iloc[0] > i.vis_hi.iloc[0])
    (args.out / "visible_error_verdict.json").write_text(json.dumps(verdict, indent=2))
    pd.set_option("display.width", 240)
    print(R.round(3).to_string(index=False))
    print(json.dumps(verdict, indent=2))


if __name__ == "__main__":
    main()
