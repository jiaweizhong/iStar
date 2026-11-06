#!/usr/bin/env python
"""E1 (report, "E1：换预测器后的校准设计"): the U0 / U1 tile-calibration experiment of Section V with scstGCN (HIPT)
and FineST predictions as conformal scores, paired with iStar on identical splits. Two parts, as in Fig. 4a / Fig. 5:
(a) unit vs tile split of the same 56 tiles (20 reps, 16 / 32 um); (b) random vs mismatched 12-tile calibration
(50 reps, 8 / 16 / 32 um). Tiles, test sets and histology clusters come from iStar's inputs and do not depend on the model."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import phase1_calib_repr as cr  # noqa: E402

D, F = Path("/data/datasets/10Xgenomics"), HERE.parent / "results" / "phase0"
OUT = HERE.parent / "results" / "phase1" / "e1_calib_models"
SECTIONS = (("breast", "xenium_breast_sample1", "formal_breast_s1"), ("colon", "xenium_colon_nondiseased", "formal_colon"))
MODELS = ("istar", "istar_scstgcn_hipt", "istar_finest")
DESIGNS = (("random", 12), ("mismatched", 12))
OUT.mkdir(parents=True, exist_ok=True)
ut, dz = [], []
for name, data, formal in SECTIONS:
    for model in MODELS:
        genes, blocks = cr.load_section(D / data, F / formal, model)
        n_tiles = blocks[8]["P"].shape[0]
        for rep in range(20):  # (a) identical to scripts/phase1_calib_check.py
            rng = np.random.default_rng(rep)
            tiles = rng.choice(n_tiles, 8 + 48, replace=False)
            for res in (16, 32):
                b = blocks[res]
                P, G, I, CL = (b[k][tiles].reshape(-1, *b[k].shape[2:]) for k in ("P", "G", "I", "CL"))
                for split in ("unit", "tile"):
                    if split == "unit":
                        t = rng.random(len(P)) < 8 / 56
                    else:
                        t = np.zeros(len(P), bool)
                        t[:8 * b["P"].shape[1]] = True
                    sel, pos = cr.select(P[~t], G[~t], I[~t], CL[~t], P[t], G[t], I[t], CL[t], b["tau"])
                    for m, s in sel.items():
                        R, V = int(s.sum()), int((s & ~pos).sum())
                        ut.append({"section": name, "model": model, "rep": rep, "res_um": res, "split": split,
                                   "method": m, "R": R, "FDP": V / max(R, 1),
                                   "recall": float((s & pos).sum() / max(pos.sum(), 1))})
        CLo = blocks[cr.OCC_RES]["CL"]
        for rep in range(cr.N_REP):  # (b) identical to scripts/phase1_calib_repr.py for these designs
            rng = np.random.default_rng(rep)
            test = rng.choice(n_tiles, cr.N_TEST, replace=False)
            pool = np.setdiff1d(np.arange(n_tiles), test)
            for design, n in cr.DESIGNS:
                cal = cr.choose(design, n, test, pool, CLo, rng)  # keep the rng stream identical to the original
                if (design, n) not in DESIGNS:
                    continue
                for res in cr.RES:
                    sel, pos = cr.run_methods(blocks[res], cal, test)
                    for m, s in sel.items():
                        R, V = int(s.sum()), int((s & ~pos).sum())
                        dz.append({"section": name, "model": model, "rep": rep, "design": design, "res_um": res,
                                   "method": m, "R": R, "FDP": V / max(R, 1),
                                   "recall": float((s & pos).sum() / max(pos.sum(), 1))})
        print(name, model, "done", flush=True)
        del blocks
UT, DZ = pd.DataFrame(ut), pd.DataFrame(dz)
UT.to_csv(OUT / "unit_vs_tile.csv", index=False)
DZ.to_csv(OUT / "designs.csv", index=False)
pd.set_option("display.width", 240)
print(UT[UT.method.isin(["U0", "U1"])].pivot_table(index=["section", "res_um", "method", "model"], columns="split",
                                                   values="FDP").round(3).to_string())
print(DZ[DZ.method.isin(["U0", "U1"])].pivot_table(index=["section", "res_um", "method", "model"], columns="design",
                                                   values=["FDP", "recall"]).round(3).to_string())
