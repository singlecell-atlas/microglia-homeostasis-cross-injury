#!/usr/bin/env python3
"""discovery_s4 / spatial / 01: NNLS deconvolution reference (plan S, common scoring): mean CP10k per major cell type in the
clean v4 GSE269748 (Jha_Pitt) cells, control and injured animals pooled; 2,000 most cell-type-specific genes (max log ratio of
own mean to the highest other type, mean >= 0.5 CP10k), curated programme genes excluded. Runs on gpu-01 (data there).
DEVIATION (recorded in REPORT): types with < 30 clean cells in GSE269748 (Neuron_Ex, OPC, Pericyte, SMC) are taken from
the clean GSE277487 (Ji_Petretto, snRNA) nuclei, because neurons dominate Visium spots and a reference without them misassigns."""
import os  # GLIA_* path variables (publication export)
import re, numpy as np, pandas as pd, scipy.sparse as sp, h5py
from pathlib import Path
P = Path(os.environ.get("GLIA_REPO_ROOT", ".")); H5 = os.path.join(os.environ.get("GLIA_DATA_ROOT", "data"), "expansion/stage4_annot/GSE269748_annotated.h5ad")
TYPES = ["Microglia", "Macrophage", "Monocyte", "Neutrophil", "T_cell", "Astrocyte", "Oligodendrocyte", "OPC", "Neuron_Ex", "Neuron_In", "Endothelial",
         "Pericyte", "SMC", "Fibroblast", "Ependymal"]
fl = pd.read_csv(P / "results/contamination_v4/GSE269748/cell_flags.tsv.gz", sep="\t", index_col=0)
fl = fl[(~fl.dbl.astype(bool)) & (~fl.ambiguous.astype(bool))]
def profiles(H5, flags, types, prof, ncell):
  fl = pd.read_csv(flags, sep="\t", index_col=0); fl = fl[(~fl.dbl.astype(bool)) & (~fl.ambiguous.astype(bool))]
  f = h5py.File(H5, "r"); cells = np.array([x.decode() for x in f["obs/_index"][:]]); gn = np.array([x.decode() for x in f["var/_index"][:]])
  g = f["layers/counts"]; indptr = g["indptr"][:]; pos = pd.Series(np.arange(len(cells)), index=cells)
  for t in types:
    if t in prof: continue
    ids = fl.index[(fl.celltype == t) & fl.index.isin(pos.index)]
    if len(ids) < 30: continue
    if len(ids) > 5000: ids = rng.choice(ids, 5000, replace=False)
    rows = np.sort(pos[ids].values); acc = np.zeros(len(gn))
    for r in rows:
      a, b = indptr[r], indptr[r + 1]; d = g["data"][a:b]; ix = g["indices"][a:b]; acc[ix] += d / d.sum() * 1e4
    prof[t] = pd.Series(acc / len(rows), index=gn); ncell[t] = len(rows); print(t, len(rows), H5.split("/")[-1], flush=True)
f = h5py.File(H5, "r"); cells = np.array([x.decode() for x in f["obs/_index"][:]]); genes = np.array([x.decode() for x in f["var/_index"][:]])
g = f["layers/counts"]; indptr = g["indptr"][:]
pos = pd.Series(np.arange(len(cells)), index=cells)
pr = pd.read_csv(P / "analysis/discovery_s2_programs/programmes_curated.tsv", sep="\t")
cur = set()
for r in pr.itertuples():
    cur |= set([x for x in genes if re.match(r.genes[8:], x)] if r.genes.startswith("PATTERN:") else r.genes.split(","))
prof, ncell = {}, {}
rng = np.random.default_rng(0)
profiles(H5, P / "results/contamination_v4/GSE269748/cell_flags.tsv.gz", TYPES, prof, ncell)
profiles(os.path.join(os.environ.get("GLIA_DATA_ROOT", "data"), "expansion/stage4_annot/GSE277487_annotated.h5ad"), P / "results/contamination_v4/GSE277487/cell_flags.tsv.gz", TYPES + ["Neuron_pan"], prof, ncell)
M = pd.DataFrame(prof).reindex(genes).fillna(0); M = M[[t for t in TYPES + ["Neuron_pan"] if t in M.columns]]
M.to_csv(P / "results/discovery_s4/spatial/reference_full_profiles.tsv.gz", sep="\t", float_format="%.4g")   # full profiles (Addendum 4c-1)
ok = (M.max(1) >= 0.5) & ~M.index.isin(cur)
lm = np.log1p(M[ok]); spec = lm.apply(lambda c: c - lm.drop(columns=c.name).max(1))
top = set()
per = 2000 // M.shape[1] + 1
for t in M.columns: top |= set(spec[t].sort_values(ascending=False).index[:per])
out = M.loc[sorted(top)]
out.to_csv(P / "results/discovery_s4/spatial/nnls_reference.tsv.gz", sep="\t", float_format="%.5g")
pd.Series(ncell).to_csv(P / "results/discovery_s4/spatial/nnls_reference_ncells.tsv", sep="\t")
print("reference", out.shape)
