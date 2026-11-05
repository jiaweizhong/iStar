#!/usr/bin/env python
"""Direction A (pre-registered in the report, "方向 A"): rescale iStar so each spot's predicted sum matches its
observed count (with pseudo-count a), interpolating the factor into the gaps; a is chosen once on the calibration
ROIs of all sections, then test ROIs and whole slides are compared with iStar."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "istar"))
import istar_audit as ia  # noqa: E402
import phase0_audits as pa  # noqa: E402
import phase0_stats as st  # noqa: E402
import phase1_aggregate as pg  # noqa: E402
import phase1_paper_metric as pm  # noqa: E402
from image import get_disk_mask  # noqa: E402

A_GRID = (0.0, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0)
SIGMA = 50.0
RES = (8, 16, 32)
NB8 = 128


class Section:
    """Whole-slide iStar maps, truth maps and the spot geometry of one section."""

    def __init__(self, name, data, formal):
        self.name, self.data, self.formal = name, data, formal
        prefix = data / "istar"
        names = (prefix / "gene-names.txt").read_text().split()
        self.shape = ia.load_pickle(prefix / "cnts-super" / f"{names[0]}.pickle").shape
        self.genes, maps = pg.whole_slide_maps(data, self.shape)
        self.truth, self.h1, self.h2 = maps["truth"], maps["h1"], maps["h2"]
        self.istar = pg.istar_maps(prefix, self.genes, self.shape)
        self.tissue = ia.tissue_mask_superpixels(data, self.shape).ravel()
        self.interp = pg.interp_maps(prefix, self.genes, self.shape, self.tissue)
        cnts = pd.read_csv(prefix / "cnts.tsv", sep="\t", index_col=0)
        self.Y = cnts[self.genes].to_numpy(np.float64)
        # spot discs exactly as in iStar's training (locs.tsv in 0.5 um px, 16 px superpixels)
        locs = pd.read_csv(prefix / "locs.tsv", sep="\t", index_col=0).loc[cnts.index]
        rc = np.round(locs[["y", "x"]].to_numpy() / 16).astype(int)
        disk = get_disk_mask(int(open(prefix / "radius.txt").read().split()[0]) / 16)
        off = np.argwhere(disk) - np.array(disk.shape) // 2
        rr = np.clip(rc[:, None, 0] + off[None, :, 0], 0, self.shape[0] - 1)
        cc = np.clip(rc[:, None, 1] + off[None, :, 1], 0, self.shape[1] - 1)
        flat = (rr * self.shape[1] + cc).ravel()
        spot = np.repeat(np.arange(len(rc)), off.shape[0])
        n = self.shape[0] * self.shape[1]
        self.S = sp.csr_matrix((np.ones(flat.size), (spot, flat)), shape=(len(rc), n))
        owner = np.full(n, -1)
        owner[flat] = spot
        self.owner = owner
        gap = np.flatnonzero(self.tissue & (owner < 0))
        rr_, cc_ = np.divmod(gap, self.shape[1])
        centers = np.c_[(cc_ + 0.5) * pg.SUPER_UM, (rr_ + 0.5) * pg.SUPER_UM]
        spots_um = pd.read_csv(prefix / "spots.csv").set_index("spot").loc[cnts.index][["x_um", "y_um"]].to_numpy()
        D = cKDTree(centers).sparse_distance_matrix(cKDTree(spots_um), 3 * SIGMA, output_type="coo_matrix")
        W = sp.csr_matrix((np.exp(-D.data ** 2 / (2 * SIGMA ** 2)), (D.row, D.col)), shape=(gap.size, len(rc)))
        self.Wgap = (sp.diags(1 / np.maximum(np.asarray(W.sum(1)).ravel(), 1e-12)) @ W).tocsr()
        self.gap_row = np.full(n, -1)
        self.gap_row[gap] = np.arange(gap.size)
        self.SP = np.asarray(self.S @ self.istar, dtype=np.float64)  # predicted sum per spot x gene
        rois = pd.read_csv(formal / "rois.csv")
        self.rois = rois
        panel = pd.read_csv(formal / "genes.csv")
        self.dense = [g for g in panel[panel.stratum.isin(pa.DENSE)].gene if g in self.genes]

    def rescaled(self, a, idx=None):
        """Rescaled prediction at flat superpixel indices idx (all superpixels if None); non-tissue gaps stay 0."""
        idx = np.arange(self.istar.shape[0]) if idx is None else np.asarray(idx)
        F = (self.Y + a) / np.maximum(self.SP + a, 1e-12)
        out = np.zeros((idx.size, self.istar.shape[1]), np.float32)
        own, grow = self.owner[idx], self.gap_row[idx]
        m = own >= 0
        out[m] = self.istar[idx[m]] * F[own[m]]
        m = grow >= 0
        out[m] = self.istar[idx[m]] * (self.Wgap[grow[m]] @ F)
        return out

    def roi_rows(self, maps, role):
        """rel_L1 per (roi, gene, res) for each entry of `maps` (a whole-slide array, or a function of flat
        superpixel indices), plus the split-half floor."""
        rows = []
        k = [self.genes.index(g) for g in self.dense]
        for r in self.rois[self.rois.role == role].itertuples():
            r0, c0 = int(r.y0 / pg.SUPER_UM), int(r.x0 / pg.SUPER_UM)
            idx = ((np.arange(r0, r0 + NB8)[:, None]) * self.shape[1] + np.arange(c0, c0 + NB8)[None, :]).ravel()
            local = {name: (m(idx) if callable(m) else m[idx]) for name, m in maps.items()}
            truth, h1, h2 = self.truth[idx], self.h1[idx], self.h2[idx]
            for res in RES:
                f = res // 8

                def blk(m):
                    v = m[:, k].reshape(NB8, NB8, len(k))
                    return v.reshape(NB8 // f, f, NB8 // f, f, len(k)).sum((1, 3)).reshape(-1, len(k)).astype(np.float64)
                g = blk(truth)
                den = np.maximum(g.sum(0), 1e-12)
                rec = {name: np.abs(blk(m) - g).sum(0) / den for name, m in local.items()}
                rec["floor"] = np.abs(blk(h1) - blk(h2)).sum(0) / np.maximum(blk(h2).sum(0), 1e-12)
                for j, gene in enumerate(self.dense):
                    rows.append({"section": self.name, "roi": r.roi, "gene": gene, "res_um": res,
                                 **{n: v[j] for n, v in rec.items()}})
        return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--section", action="append", required=True, help="name=data_dir=formal_dir")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    specs = [s.split("=") for s in args.section]

    # pass 1: choose the pseudo-count on calibration ROIs of all sections
    curve = []
    for name, data, formal in specs:
        s = Section(name, Path(data), Path(formal))
        rows = pd.DataFrame(s.roi_rows({f"a={a}": (lambda idx, a=a: s.rescaled(a, idx)) for a in A_GRID}
                                       | {"istar": s.istar}, "calibration"))
        rows = rows[rows.res_um == 8]
        curve.append({"section": name, **{c: rows[c].mean() for c in rows.columns if c.startswith("a=") or c == "istar"}})
        print(f"{name} calibration done", flush=True)
        del s
    curve = pd.DataFrame(curve)
    curve.to_csv(args.out / "pseudocount_curve.csv", index=False)
    a_best = A_GRID[int(np.argmin([curve[f"a={a}"].mean() for a in A_GRID]))]
    print(curve.round(3).to_string(index=False), "\nchosen a =", a_best, flush=True)

    # pass 2: test ROIs and whole slides
    rng = np.random.default_rng(st.SEED)
    results = []
    for name, data, formal in specs:
        s = Section(name, Path(data), Path(formal))
        results.append(compare(s, s.rescaled(a_best), "rescaled", rng))
        print(f"{name} test done", flush=True)
        del s
    write_results(results, "rescaled", args.out, "rescale", {"a": a_best})


def compare(s, cand, cand_name, rng):
    """Candidate whole-slide map vs iStar on test ROIs and the whole slide (pre-registered rule of direction A)."""
    t = pd.DataFrame(s.roi_rows({"istar": s.istar, cand_name: cand, "interp": s.interp}, "test"))
    t["ratio_m1"] = t[cand_name] / t.istar - 1
    keep = [k for k in range(len(s.genes)) if s.truth[s.tissue, k].sum() > 0]
    methods = ("istar", cand_name, "interp")
    wrows = []
    for res in RES:
        f = res // 8
        full = {"istar": s.istar, cand_name: cand, "interp": s.interp, "truth": s.truth}
        if f == 1:
            mm, shape, tissue = full, s.shape, s.tissue
        else:
            mm = {k: pg.coarsen(v, s.shape, f)[0] for k, v in full.items()}
            shape = pg.coarsen(s.truth[:, :1], s.shape, f)[1]
            tissue = pg.coarsen(s.tissue[:, None].astype(np.float32), s.shape, f)[0].ravel() > f * f / 2
        for k in keep:
            for m in methods:
                wrows.append({"section": s.name, "res_um": res, "gene": s.genes[k], "method": m,
                              **pm.scores(mm[m][:, k].astype(np.float64), mm["truth"][:, k].astype(np.float64), tissue, shape)})
    w = pd.DataFrame(wrows)
    summ, verdict = [], {}
    for res in RES:
        est, lo, hi = pa.boot(t, "ratio_m1", rng, res)
        rec = {"section": s.name, "res_um": res, "test_ratio_m1": est, "test_ci_lo": lo, "test_ci_hi": hi,
               "test_median_ratio": float((t[t.res_um == res][cand_name] / t[t.res_um == res].istar).median())}
        for c in ("istar", cand_name, "interp", "floor"):
            rec[f"test_mean_{c}"] = t[t.res_um == res][c].mean()
        piv = w[w.res_um == res].pivot(index="gene", columns="method")
        idx = rng.integers(0, len(piv), (2000, len(piv)))
        for metric in ("rel_l1", "rmse", "ssim"):
            d = (piv[(metric, cand_name)] - piv[(metric, "istar")]).to_numpy()
            lo_, hi_ = np.percentile(d[idx].mean(1), [2.5, 97.5])
            rec |= {f"whole_{metric}_{m}": piv[(metric, m)].mean() for m in methods}
            rec |= {f"whole_{metric}_diff": d.mean(), f"whole_{metric}_diff_ci": f"[{lo_:.4f}, {hi_:.4f}]",
                    f"whole_{metric}_diff_hi": hi_, f"whole_{metric}_diff_lo": lo_}
        summ.append(rec)
        better = rec["test_ci_hi"] < 0 and rec["whole_rel_l1_diff_hi"] < 0
        verdict[f"{s.name}_{res}um"] = {"better": bool(better), "worse": bool(rec["test_ci_lo"] > 0 or rec["whole_rel_l1_diff_lo"] > 0)}
    return t, w, summ, verdict


def write_results(results, cand_name, out, stem, verdict):
    pd.concat([r[0] for r in results]).to_csv(out / f"{stem}_test_rois.csv", index=False)
    pd.concat([r[1] for r in results]).to_csv(out / f"{stem}_whole_slide.csv", index=False)
    summ = pd.DataFrame([rec for r in results for rec in r[2]])
    summ.to_csv(out / f"{stem}_summary.csv", index=False)
    for r in results:
        verdict |= r[3]
    (out / f"{stem}_verdict.json").write_text(json.dumps(verdict, indent=2))
    pd.set_option("display.width", 250)
    cols = ["section", "res_um", "test_mean_istar", f"test_mean_{cand_name}", "test_mean_interp", "test_ratio_m1", "test_ci_lo",
            "test_ci_hi", "test_median_ratio", "whole_rel_l1_istar", f"whole_rel_l1_{cand_name}", "whole_rel_l1_diff_ci",
            "whole_rmse_diff_ci", "whole_ssim_diff_ci"]
    print(summ[cols].round(3).to_string(index=False))
    print(json.dumps(verdict, indent=2))


if __name__ == "__main__":
    main()
