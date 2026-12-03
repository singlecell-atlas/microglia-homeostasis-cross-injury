#!/usr/bin/env python3
"""contamination_v4 / 02 — assemble one combined pseudobulk matrix per variant (same ids and union gene space as the
v3 input) and verify that the 'orig' variant reproduces the stored v3 input exactly."""
import os  # GLIA_* path variables (publication export)
import numpy as np, pandas as pd
from pathlib import Path
P = Path(os.environ.get("GLIA_REPO_ROOT", ".")); C = P/"results/contamination_v4"
ref = pd.read_csv(P/"results/expanded_8study/pseudobulk/combined_pseudobulk_counts.tsv.gz", sep="\t", index_col=0)
meta = pd.read_csv(P/"results/expanded_8study/pseudobulk/combined_pseudobulk_meta.tsv", sep="\t")
ST = ["GSE101901", "GSE160763", "GSE180862", "GSE290150", "GSE247339", "GSE269748", "GSE271769", "GSE277487"]
for v in ["orig", "clean", "clean_strict", "clean_amb", "clean_ambmed", "clean_ambproxy", "clean_ambmax", "orig_amb"]:
    fr, nc = [], []
    for s in ST:
        d = pd.read_csv(C/s/f"pb_{v}.tsv.gz", sep="\t", index_col=0); fr.append(d[[c for c in d.columns if c in ref.columns]])
        nc.append(pd.read_csv(C/s/f"pb_{v}_ncells.tsv", sep="\t", index_col=0).n_cells)
    B = pd.concat([f.reindex(ref.index).fillna(0) for f in fr], axis=1).astype(np.int64); n = pd.concat(nc)
    m = meta[meta.pseudobulk_id.isin(B.columns)].copy(); m["n_cells"] = m.pseudobulk_id.map(n).astype(int)
    B.to_csv(C/f"combined_counts_{v}.tsv.gz", sep="\t"); m.to_csv(C/f"combined_meta_{v}.tsv", sep="\t", index=False)
    print(v, B.shape, "profiles in v3 input:", ref.shape[1], "| missing:", ref.shape[1]-B.shape[1], "| total UMI ratio vs v3: %.4f" % (B.sum().sum()/ref[B.columns].sum().sum()))
    if v == "orig":
        same = B.reindex(columns=ref.columns).equals(ref.astype(np.int64)) if set(B.columns) == set(ref.columns) else False
        print("  orig == stored v3 input:", same)
        if not same:
            common = [c for c in ref.columns if c in B.columns]; diff = (B[common] != ref[common]).sum().sum(); print("  differing entries:", int(diff), "of", ref[common].size)
