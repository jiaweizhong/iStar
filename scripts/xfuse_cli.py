#!/usr/bin/env python
"""XFuse CLI under Python 3.14: data loader workers must fork (XFuse's collate function is a local closure, which
the 3.14 default forkserver start method cannot pickle); XFuse was written for Python 3.8, where fork is default.
Pyro validation is off: pyro 1.9's model / guide shape check rejects the broadcast [1, 1, 1, 1] latent prior that
pyro 1.5 (XFuse's pin) accepted; log densities broadcast identically either way."""
import multiprocessing as mp
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "xfuse"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

if __name__ == "__main__":
    mp.set_start_method("fork")
    import pyro
    pyro.enable_validation(False)
    import xfuse_superpixel_maps  # noqa: F401  registers the "superpixel_maps" analysis
    from xfuse.__main__ import cli
    cli()
