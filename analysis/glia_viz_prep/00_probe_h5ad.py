#!/usr/bin/env python3
"""GLIA figure preparation / 00 — read-only probe of annotated h5ad objects: obs columns, obsm embeddings, shape.
No data are modified. Usage: 00_probe_h5ad.py <h5ad> [<h5ad> ...]"""
import sys, json, h5py

for p in sys.argv[1:]:
    try:
        with h5py.File(p, "r") as f:
            X = f["X"]; shape = list(X.attrs["shape"]) if isinstance(X, h5py.Group) else list(X.shape)
            obsm = {k: [int(s) for s in f["obsm"][k].shape] for k in f["obsm"].keys()} if "obsm" in f else {}
            raw = "raw" in f
            layers = list(f["layers"].keys()) if "layers" in f else []
            print(json.dumps({"file": p, "shape": [int(s) for s in shape], "obsm": obsm, "obs": list(f["obs"].keys()), "layers": layers, "raw": raw,
                              "X_dtype": str((X["data"] if isinstance(X, h5py.Group) else X).dtype)}))
    except Exception as e:
        print(json.dumps({"file": p, "error": str(e)}))
