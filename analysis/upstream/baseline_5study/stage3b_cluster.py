#!/usr/bin/env python3
"""
Stage 3b — neighbours, Leiden clustering, UMAP, integration diagnostics.

Runs in the scanpy container (igraph/leidenalg); no GPU needed. Consumes the scVI
latent produced by stage3a.

Diagnostics deliberately check BOTH directions: clusters should mix studies (batch
effect removed) AND injury must still separate somewhere (biology not erased). Checking
only the first is how over-integration passes review looking like success.
"""
import argparse
from pathlib import Path
import numpy as np, pandas as pd, scanpy as sc

ap = argparse.ArgumentParser()
ap.add_argument("--in", dest="inp", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--resolution", type=float, default=1.0)
a = ap.parse_args()
out = Path(a.out); out.mkdir(parents=True, exist_ok=True)

A = sc.read_h5ad(a.inp)
print(f"loaded {A.n_obs} cells; latent {A.obsm['X_scVI'].shape}")
sc.pp.neighbors(A, use_rep="X_scVI", n_neighbors=15)
sc.tl.leiden(A, resolution=a.resolution, key_added="leiden", flavor="igraph", n_iterations=2)
sc.tl.umap(A, min_dist=0.3)
print(f"clusters: {A.obs.leiden.nunique()}")

A.write_h5ad(out / "integrated.h5ad")

ct = pd.crosstab(A.obs["leiden"], A.obs["study"])
frac = ct.div(ct.sum(1), axis=0)
multi = int((frac.gt(0.05).sum(1) >= 2).sum())
ct.to_csv(out / "cluster_by_study.tsv", sep="\t")
ci = pd.crosstab(A.obs["leiden"], A.obs["injury"])
ci.to_csv(out / "cluster_by_injury.tsv", sep="\t")

print(f"\nINTEGRATION DIAGNOSTICS")
print(f"  clusters: {ct.shape[0]}; with >=2 studies at >5%: {multi} ({multi/ct.shape[0]:.0%})")
inj = ci.div(ci.sum(1), axis=0)["TBI"]
print(f"  per-cluster TBI fraction: min {inj.min():.2f} max {inj.max():.2f} "
      f"(global {A.obs.injury.eq('TBI').mean():.2f})")
print(f"  clusters >70% one condition (injury signal retained): {int(((inj>0.7)|(inj<0.3)).sum())}")
print(f"wrote {out}/integrated.h5ad")
