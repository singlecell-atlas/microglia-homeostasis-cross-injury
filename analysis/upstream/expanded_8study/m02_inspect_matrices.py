#!/usr/bin/env python3
"""Expansion M02 — verify integrity and identifier style of every downloaded matrix."""
import h5py, gzip, glob, os, sys
from pathlib import Path
R = Path(os.path.join(os.environ.get("GLIA_DATA_ROOT", "data"), "expansion/raw"))

def h5info(p):
    with h5py.File(p, "r") as f:
        root = list(f.keys())[0]
        g = f[root]
        keys = list(g.keys())
        shape = g["shape"][:] if "shape" in g else None
        feat = g["features"] if "features" in g else None
        out = dict(root=root, keys=keys, shape=tuple(int(x) for x in shape) if shape is not None else None)
        if feat is not None:
            out["feature_keys"] = list(feat.keys())
            for k in ("id", "name"):
                if k in feat: out[f"first_{k}"] = feat[k][:3].astype(str).tolist()
            if "genome" in feat:
                out["genome"] = sorted(set(feat["genome"][:200].astype(str).tolist()))
        return out

print("=== GSE271769 (CellRanger h5) ===")
ps = sorted(glob.glob(str(R/"GSE271769/files/*.h5")))
print(f"  files: {len(ps)}")
import json
i=h5info(ps[0])
for k,v in i.items(): print(f"   {k}: {v}")

for G in ["GSE247339", "GSE277487", "GSE269748", "GSE209552"]:
    d = R/G/"files"
    if not d.exists(): print(f"\n=== {G}: not extracted yet ==="); continue
    fs = sorted(os.listdir(d))
    print(f"\n=== {G} === files={len(fs)}")
    gn = [f for f in fs if "feature" in f or "gene" in f]
    mt = [f for f in fs if "matrix.mtx" in f]
    bc = [f for f in fs if "barcode" in f]
    print(f"  gene files {len(gn)} | matrix files {len(mt)} | barcode files {len(bc)}")
    if gn:
        p = d/gn[0]
        with gzip.open(p, "rt") as fh:
            head = [next(fh).rstrip("\n") for _ in range(3)]
        n = sum(1 for _ in gzip.open(p, "rt"))
        ncol = len(head[0].split("\t"))
        style = "ENSEMBL+symbol" if head[0].split("\t")[0].startswith(("ENSG","ENSMUSG")) else "symbol-only"
        print(f"  {gn[0]}: n_genes={n} cols={ncol} style={style}")
        for h in head: print("     ", h)
    if mt:
        with gzip.open(d/mt[0], "rt") as fh:
            hdr = [next(fh).rstrip("\n") for _ in range(3)]
        print(f"  {mt[0]}: {hdr[0]} | dims/nnz: {hdr[2] if not hdr[1].startswith('%') else hdr[2]}")
