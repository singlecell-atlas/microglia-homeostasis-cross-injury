#!/usr/bin/env python3
"""
Stage 3a — scVI integration on GPU (scvi-tools container).

Clustering lives in stage3b because igraph/leidenalg are not in this container and
GPU is not needed for it; each container stays purpose-built.

Purpose: a shared embedding so cell types can be annotated CONSISTENTLY across studies.
It is NOT an input to differential expression. DEG stays study-wise on sample-level
pseudobulk (Stage 5/6); nothing downstream of this file feeds a statistical test.

CRITICAL DESIGN DECISION — batch_key = "study", never "sample".
Every sample is entirely TBI or entirely Sham. Using sample as the batch key would ask
the model to remove sample-to-sample variation, which is perfectly confounded with the
injury effect — it would erase the very biology being studied and leave a beautifully
mixed UMAP as evidence of success. Study is the correct batch axis: each study contains
both conditions, so correcting it removes platform/chemistry effects while preserving
injury signal within each study.

Usage:
  stage3_integrate.py --in <stage2_dir> --out <dir> [--hvg 3000] [--latent 30] [--epochs 200]
"""
from __future__ import annotations
import argparse, glob, sys
from pathlib import Path

import numpy as np
import scanpy as sc
import anndata as ad


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="indir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--hvg", type=int, default=3000)
    ap.add_argument("--latent", type=int, default=30)
    ap.add_argument("--epochs", type=int, default=200)
    ap.add_argument("--resolution", type=float, default=1.0)
    ap.add_argument("--batch-key", default="study")
    a = ap.parse_args()

    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)

    files = sorted(glob.glob(f"{a.indir}/*_qc.h5ad"))
    if not files:
        sys.exit(f"no *_qc.h5ad in {a.indir}")
    print(f"loading {len(files)} per-study objects")
    mats = []
    for f in files:
        A = sc.read_h5ad(f)
        print(f"  {Path(f).name}: {A.n_obs} cells")
        mats.append(A)
    A = ad.concat(mats, join="inner", index_unique=None)
    del mats
    print(f"concatenated: {A.n_obs} cells x {A.n_vars} genes")

    # X must still be raw integer counts — scVI models counts, not normalized values.
    x = A.X[:200].toarray() if hasattr(A.X, "toarray") else np.asarray(A.X[:200])
    if not np.allclose(x, np.round(x)):
        sys.exit("FATAL: X is not integer counts — scVI requires raw counts")
    print("  verified X is raw counts")

    A.layers["counts"] = A.X.copy()

    # HVG selection is batch-aware so genes are not chosen because one platform is loud.
    sc.pp.highly_variable_genes(
        A, n_top_genes=a.hvg, flavor="seurat_v3",
        batch_key=a.batch_key, layer="counts", subset=False,
    )
    print(f"  HVGs: {int(A.var.highly_variable.sum())}")

    import scvi
    import torch
    print(f"  torch cuda: {torch.cuda.is_available()} ({torch.cuda.device_count()} gpu)")

    Ah = A[:, A.var.highly_variable].copy()
    scvi.model.SCVI.setup_anndata(Ah, layer="counts", batch_key=a.batch_key)
    mdir = out / "scvi_model"
    if (mdir / "model.pt").exists():
        print(f"  reusing trained model at {mdir}")
        model = scvi.model.SCVI.load(str(mdir), adata=Ah)
    else:
        model = scvi.model.SCVI(Ah, n_latent=a.latent, n_layers=2)
        model.train(max_epochs=a.epochs, early_stopping=True,
                    accelerator="gpu", devices=1)
        model.save(str(mdir), overwrite=True)
    A.obsm["X_scVI"] = model.get_latent_representation(Ah)
    print(f"  latent: {A.obsm['X_scVI'].shape}")

    # Normalized layer for downstream scoring; counts retained for reproducibility.
    A.X = A.layers["counts"].copy()
    sc.pp.normalize_total(A, target_sum=1e4)
    sc.pp.log1p(A)
    A.layers["lognorm"] = A.X.copy()
    A.write_h5ad(out / "scvi_latent.h5ad")
    print(f"wrote {out}/scvi_latent.h5ad")


if __name__ == "__main__":
    main()
