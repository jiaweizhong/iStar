#!/usr/bin/env python
"""Sanity check: the same 56 tiles, but positions assigned to test / calibration one by one at random, so
calibration and test positions are exchangeable. If mean FDP <= q here, the selection code is valid and the
inflation under tile-level splits comes from spatial dependence / heterogeneity between tiles."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import phase1_calib_repr as cr  # noqa: E402

D, F = Path("/data/datasets/10Xgenomics"), Path(__file__).resolve().parents[1] / "results" / "phase0"
rows = []
for name, data, formal in (("breast", "xenium_breast_sample1", "formal_breast_s1"),
                           ("mouse", "xenium_mouse_brain_rep1", "formal_mouse_rep1"),
                           ("colon", "xenium_colon_nondiseased", "formal_colon")):
    genes, blocks = cr.load_section(D / data, F / formal)
    n_tiles = blocks[8]["P"].shape[0]
    for rep in range(20):
        rng = np.random.default_rng(rep)
        tiles = rng.choice(n_tiles, 8 + 48, replace=False)
        for res in (16, 32):
            b = blocks[res]
            P, G, I, CL = (b[k][tiles].reshape(-1, *b[k].shape[2:]) for k in ("P", "G", "I", "CL"))
            for split in ("unit", "tile"):
                if split == "unit":
                    t = rng.random(len(P)) < 8 / 56
                else:  # first 8 tiles are test, as in the main experiment
                    t = np.zeros(len(P), bool)
                    t[:8 * b["P"].shape[1]] = True
                sel, pos = cr.select(P[~t], G[~t], I[~t], CL[~t], P[t], G[t], I[t], CL[t], b["tau"])
                for m, s in sel.items():
                    R, V = int(s.sum()), int((s & ~pos).sum())
                    rows.append({"section": name, "rep": rep, "res_um": res, "split": split, "method": m,
                                 "R": R, "FDP": V / max(R, 1)})
    print(name, flush=True)
df = pd.DataFrame(rows)
df.to_csv(F.parent / "phase1" / "calib_repr" / "unit_vs_tile_check.csv", index=False)
pd.set_option("display.width", 200)
print(df.pivot_table(index=["section", "res_um", "method"], columns="split", values="FDP", aggfunc="mean").round(3).to_string())
