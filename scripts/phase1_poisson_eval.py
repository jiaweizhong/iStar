#!/usr/bin/env python
"""Direction A2 evaluation (pre-registered in the report): Poisson-trained iStar (istar_poisson/) vs iStar, with
direction A's comparison and rule."""
import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import phase0_stats as st  # noqa: E402
import phase1_aggregate as pg  # noqa: E402
import phase1_rescale as pr  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--section", action="append", required=True, help="name=data_dir=formal_dir")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(st.SEED)
    results = []
    for name, data, formal in (s.split("=") for s in args.section):
        s = pr.Section(name, Path(data), Path(formal))
        cand = pg.istar_maps(Path(data) / "istar_poisson", s.genes, s.shape)
        results.append(pr.compare(s, cand, "poisson", rng))
        print(f"{name} done", flush=True)
        del s, cand
    pr.write_results(results, "poisson", args.out, "poisson", {})


if __name__ == "__main__":
    main()
