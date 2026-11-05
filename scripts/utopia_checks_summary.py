#!/usr/bin/env python
"""Aggregate utopia_exch_check.py / utopia_norm_check.py outputs (results/phase1/utopia_original/checks/{exch,norm}_<section>_<placement>.txt)
into per section x scale means. Exchangeability rows use targets with R >= 40 under both calibrations."""
import re
import sys
from pathlib import Path

import pandas as pd

d = Path(sys.argv[1] if len(sys.argv) > 1 else "results/phase1/utopia_original/checks")
ex, nm = [], []
EX = re.compile(r"(\d+)um ROI-calib ([\d.]+)/(\d+) test-half-calib ([\d.]+)/(\d+) \| null share [\d.]+ vs [\d.]+, "
                r"null yhat q99/q99.9 ROI [\d.]+/([\d.]+) test [\d.]+/([\d.]+)")
NM = re.compile(r"(\d+)um pct99.99 roi0 \d+ roi1 \d+ \| orig ([\d.]+)/(\d+) fixed ([\d.]+)/(\d+)")
for f in sorted(d.glob("*.txt")):
    kind, rest = f.stem.split("_", 1)
    sec, p = rest.rsplit("_", 1)
    for line in f.read_text().splitlines():
        if kind == "exch":
            for m in EX.finditer(line):
                r, a, ra, b, rb, roi999, test999 = m.groups()
                ex.append(dict(section=sec, placement=p, res_um=int(r), fdp_roi=float(a), R_roi=int(ra),
                               fdp_half=float(b), R_half=int(rb), test_tail_heavier=float(test999) > float(roi999)))
        else:
            for m in NM.finditer(line):
                r, a, ra, b, rb = m.groups()
                nm.append(dict(section=sec, placement=p, res_um=int(r), fdp_orig=float(a), fdp_fixed=float(b),
                               changed=(a, ra) != (b, rb)))
ex, nm = pd.DataFrame(ex), pd.DataFrame(nm)
ok = ex[(ex.R_roi >= 40) & (ex.R_half >= 40)]
s = ok.groupby(["section", "res_um"]).agg(n=("fdp_roi", "size"), fdp_roi=("fdp_roi", "mean"),
                                          fdp_test_half=("fdp_half", "mean"),
                                          frac_test_tail_heavier=("test_tail_heavier", "mean"))
s = s.join(nm.groupby(["section", "res_um"]).agg(norm_orig=("fdp_orig", "mean"), norm_fixed=("fdp_fixed", "mean"),
                                                  norm_frac_changed=("changed", "mean")))
s.round(3).to_csv(d.parent / "checks_summary.csv")
print(s.round(3).to_string())
print("Spearman(test tail heavier, fdp_roi - fdp_half):",
      round(ok.test_tail_heavier.astype(float).corr(ok.fdp_roi - ok.fdp_half, method="spearman"), 3))
