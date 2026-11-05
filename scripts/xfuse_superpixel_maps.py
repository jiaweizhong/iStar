"""XFuse analysis "superpixel_maps": XFuse's own gene-map prediction (posterior mean over latent samples, per pixel,
zero outside XFuse's tissue mask, as its gene_maps analysis does), summed into our 8 um superpixels through the
spx_row / spx_col annotations written by xfuse_prepare.py, and saved in iStar's cnts-super/<gene>.pickle layout."""
import gc
import pickle
from pathlib import Path

import h5py
import numpy as np
import torch
from scipy.ndimage import binary_fill_holes
from scipy.sparse import csr_matrix

from xfuse.analyze.analyze import Analysis, _register_analysis
from xfuse.analyze.gene_maps import generate_gene_maps
from xfuse.session import Session, require


def _run(data, out, shape, num_samples=10, genes_per_batch=10, max_genes=30):
    """Writes at most `max_genes` maps not yet on disk per call: GPU memory grows across gene batches inside one
    process, so the driver re-invokes the analysis until every gene is done."""
    with h5py.File(data, "r") as f:
        row = f["annotation/spx_row/label"][()].astype(int) - 1
        col = f["annotation/spx_col/label"][()].astype(int) - 1
        valid = f["annotation/valid/label"][()] == 1  # 0 on the padding write_data adds around the crop
        label = f["label"][()]
        idx = f["counts/index"][()]
        totals = np.asarray(csr_matrix((f["counts/data"][()], f["counts/indices"][()], f["counts/indptr"][()]),
                                       shape=(len(idx), len(f["counts/columns"]))).sum(1)).ravel()
    tissue = binary_fill_holes(~np.isin(label, idx[totals == 0]))  # as in XFuse's gene_maps analysis
    tissue &= valid
    flat = np.where(valid, row * shape[1] + col, shape[0] * shape[1])  # padding goes to a dropped extra bin
    covered = np.bincount(flat.ravel(), minlength=shape[0] * shape[1] + 1)[:-1] > 0
    out = Path(out) / "cnts-super"
    out.mkdir(parents=True, exist_ok=True)
    todo = [g for g in require("genes") if not (out / f"{g}.pickle").exists()][:max_genes]
    if not todo:
        return
    with Session(genes=todo):
        _write(out, label, tissue, flat, covered, shape, num_samples, genes_per_batch)


def _write(out, label, tissue, flat, covered, shape, num_samples, genes_per_batch):
    # One latent sample per pass, summed on the CPU: within one predict() call GPU memory grows with every sample
    # until the full-slide forward no longer fits.
    total = {}
    for i in range(num_samples):
        with torch.no_grad():  # inference only; without it every gene batch keeps its autograd graph on the GPU
            for _, gene, samples in generate_gene_maps(num_samples=1, genes_per_batch=genes_per_batch,
                                                      predict_mean=True, normalize=False):
                total[gene] = total.get(gene, 0) + samples.sum(0)
        gc.collect()
        if not torch.cuda.is_available():  # CPU fallback (CUDA_VISIBLE_DEVICES=""): nothing to log
            continue
        torch.cuda.empty_cache()
        with open(out.parent / "predict_mem.log", "a") as fh:
            fh.write(f"sample {i}: {len(total)} genes, peak {torch.cuda.max_memory_allocated() / 2**30:.2f} GiB, "
                     f"held {torch.cuda.memory_allocated() / 2**30:.2f} GiB\n")
    for gene, s in total.items():
        mean = s / num_samples
        assert mean.shape == label.shape, (mean.shape, label.shape)
        mean[~tissue] = 0.0
        spx = np.bincount(flat.ravel(), weights=mean.ravel(), minlength=shape[0] * shape[1] + 1)[:-1]
        spx[~covered] = np.nan
        with open(out / f"{gene}.pickle", "wb") as fh:
            pickle.dump(spx.reshape(shape).astype(np.float32), fh)


_register_analysis("superpixel_maps", Analysis(description=__doc__.splitlines()[0], function=_run))
