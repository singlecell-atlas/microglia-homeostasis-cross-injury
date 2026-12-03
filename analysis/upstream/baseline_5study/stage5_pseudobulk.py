#!/usr/bin/env python3
"""
Stage 5 — pseudobulk aggregation: celltype x SAMPLE.

The sample is the experimental unit. Cells within a sample are technical observations of
one animal (or one pooled library), not independent replicates — summing them to a single
profile per celltype per sample is what keeps Stage 6 from pseudo-replicating and
inventing significance from cell counts.

Aggregation uses RAW COUNTS (summed), because edgeR models counts and needs library
sizes; normalized values summed across cells are not counts and break the dispersion
estimate.

A celltype x sample cell is emitted only when that sample contributed at least
--min-cells cells to that celltype. A profile built from 3 cells is noise wearing the
shape of data, and it will otherwise sail into the DEG model as a real replicate.

Usage:
  stage5_pseudobulk.py --in stage4/annotated.h5ad --out stage5 [--min-cells 10]
"""
from __future__ import annotations
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="inp", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-cells", type=int, default=10)
    ap.add_argument("--min-samples-per-group", type=int, default=2)
    a = ap.parse_args()

    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    A = sc.read_h5ad(a.inp)
    print(f"loaded {A.n_obs} cells x {A.n_vars} genes")

    if "counts" not in A.layers:
        raise SystemExit("FATAL: no 'counts' layer — pseudobulk must sum raw counts")
    X = A.layers["counts"]
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    chk = X[:200].toarray()
    if not np.allclose(chk, np.round(chk)):
        raise SystemExit("FATAL: 'counts' layer is not integer counts")
    print("  verified aggregation matrix is raw counts")

    obs = A.obs
    keys = obs[["sample", "celltype"]].astype(str).agg("||".join, axis=1)
    groups = pd.Categorical(keys)
    print(f"  celltype x sample combinations present: {len(groups.categories)}")

    # sum counts within each (sample, celltype)
    ind = sp.csr_matrix(
        (np.ones(len(groups), dtype=np.float32),
         (groups.codes, np.arange(len(groups)))),
        shape=(len(groups.categories), len(groups)),
    )
    PB = ind @ X                       # groups x genes
    ncells = np.asarray(ind.sum(axis=1)).ravel().astype(int)

    meta_cols = ["study", "sample", "celltype", "injury", "tissue", "timepoint",
                 "drug", "temperature", "model", "deg_eligible"]
    have = [c for c in meta_cols if c in obs.columns or c in ("sample", "celltype")]
    first = obs.groupby(keys, observed=True).first()

    rows = []
    for i, g in enumerate(groups.categories):
        s, ct = g.split("||")
        r = {"pseudobulk_id": f"{s}__{ct}", "sample": s, "celltype": ct,
             "n_cells": int(ncells[i])}
        for c in have:
            if c in first.columns:
                r[c] = first.loc[g, c]
        rows.append(r)
    meta = pd.DataFrame(rows)

    keep = meta["n_cells"] >= a.min_cells
    print(f"  profiles with >= {a.min_cells} cells: {int(keep.sum())}/{len(meta)} "
          f"(dropped {int((~keep).sum())} as too sparse)")

    PB = PB[np.where(keep)[0], :]
    meta = meta[keep].reset_index(drop=True)

    counts = pd.DataFrame(np.asarray(PB.todense()).astype(int).T,
                          index=A.var_names, columns=meta["pseudobulk_id"])
    # drop genes with no signal anywhere
    nz = counts.sum(axis=1) > 0
    counts = counts[nz]
    print(f"  matrix: {counts.shape[0]} genes x {counts.shape[1]} pseudobulk profiles")

    counts.to_csv(out / "pseudobulk_counts.tsv.gz", sep="\t", compression="gzip")
    meta.to_csv(out / "pseudobulk_meta.tsv", sep="\t", index=False)

    # --- which study x celltype strata can actually support a DEG test? -------------
    rep = []
    for (st, ct), grp in meta.groupby(["study", "celltype"], observed=True):
        n_tbi = int((grp["injury"] == "TBI").sum())
        n_sham = int((grp["injury"] == "Sham").sum())
        deg_ok = (grp["deg_eligible"] == "yes").all() and \
                 min(n_tbi, n_sham) >= a.min_samples_per_group
        rep.append(dict(study=st, celltype=ct, n_tbi=n_tbi, n_sham=n_sham,
                        total_cells=int(grp["n_cells"].sum()),
                        deg_testable="yes" if deg_ok else "no",
                        reason="" if deg_ok else (
                            "study not DEG-eligible" if (grp["deg_eligible"] != "yes").any()
                            else f"n<{a.min_samples_per_group} in a group")))
    rep = pd.DataFrame(rep).sort_values(["study", "celltype"])
    rep.to_csv(out / "deg_testable_strata.tsv", sep="\t", index=False)

    ok = rep[rep.deg_testable == "yes"]
    print(f"\nDEG-testable strata (study x celltype): {len(ok)}/{len(rep)}")
    print(ok.groupby("study", observed=True).size().to_string())
    print(f"\ncelltypes testable in >=2 studies (needed for cross-study integration):")
    multi = ok.groupby("celltype", observed=True)["study"].nunique()
    print(multi[multi >= 2].sort_values(ascending=False).to_string())
    print(f"\nwrote {out}/pseudobulk_counts.tsv.gz")


if __name__ == "__main__":
    main()
