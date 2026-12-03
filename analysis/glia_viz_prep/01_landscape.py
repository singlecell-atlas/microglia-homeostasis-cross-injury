#!/usr/bin/env python3
"""
GLIA figure preparation / 01 — visualization-only exports for one representative single-cell study.

Nothing here is used for inference. Annotation, clean-cell flags, programme scores, animal units and reactive strata are the
existing canonical ones (results/discovery_s4/cellstate/cells/<study>.tsv.gz; units and axes from cellstate/02_cellstate.py).

Exports (to results/glia_viz/<study>/):
  tissue_umap.tsv.gz      whole-tissue UMAP of a per-sample stratified subsample (<= 60,000 cells), computed from the STORED
                          50-component PCA (first 30 components; scanpy neighbors k=15, umap min_dist=0.3, seed 0) — no
                          re-normalisation, re-clustering or re-annotation; columns: cell, sample, condition, celltype, x, y
  markers_dot.tsv         per annotated cell type: mean log-normalised expression and fraction of cells with expression > 0
                          for a fixed marker panel (all annotated cells)
  composition.tsv         annotated cells per sample x cell type (all annotated cells)
  microglia_umap.tsv.gz   microglia-only UMAP of the clean microglia in the primary test (stratified subsample <= 30,000):
                          2,000 highly variable genes (seurat flavour, on the stored log-normalised layer), PCA 30, neighbors
                          k=15, umap min_dist=0.3, seed 0; with H, R, unit, injured, stratum and selected marker expression
  microglia_cells.tsv.gz  H, R, unit, injured, stratum for ALL clean microglia in the primary test (for distributions)
Usage: 01_landscape.py --study GSE269748 --lab Jha_Pitt --h5ad <annotated.h5ad>
"""
import os  # GLIA_* path variables (publication export)
import argparse, importlib.util, json
from pathlib import Path
import numpy as np, pandas as pd, h5py, scipy.sparse as sp

P = Path(os.environ.get("GLIA_REPO_ROOT", "."))
MARKERS = ["P2ry12", "Tmem119", "Cx3cr1", "Sall1", "Aqp4", "Gfap", "Aldh1l1", "Mog", "Plp1", "Pdgfra", "Cspg4", "Cldn5", "Pecam1",
           "Kcnj8", "Rgs5", "Snap25", "Rbfox3", "Gad1", "Slc17a7", "Ptprc", "Ms4a7", "Ccr2", "Ly6c2", "S100a8", "Cd3e", "Dcn", "Foxj1"]
MG_GENES = ["P2ry12", "Tmem119", "Cx3cr1", "Sall1", "Csf1r", "Hexb", "Selplg", "Siglech", "Apoe", "Spp1", "Lpl", "Cst7", "Cd74",
            "Ifit3", "Il1b", "Ccl4", "Mki67"]
SEED = 0


def load_cellstate():
    spec = importlib.util.spec_from_file_location("cs02", P / "analysis/discovery_s4/cellstate/02_cellstate.py")
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


def dec(a): return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in a])


def obs_col(f, k):
    o = f["obs"][k]
    if isinstance(o, h5py.Group):
        cats = dec(o["categories"][:]); codes = o["codes"][:]
        return np.where(codes >= 0, cats[np.clip(codes, 0, None)], "nan")
    v = o[:]; return dec(v) if v.dtype.kind in "SO" else v


def read_rows(grp, rows, ncol):
    rows = np.sort(np.asarray(rows)); indptr = grp["indptr"]; data, ind, ptr = [], [], [0]
    for r in np.split(rows, np.where(np.diff(rows) != 1)[0] + 1):
        a, b = indptr[r[0]], indptr[r[-1] + 1]; off = indptr[r[0]:r[-1] + 2] - a
        d = grp["data"][a:b]; ix = grp["indices"][a:b]
        for i in range(len(r)):
            data.append(d[off[i]:off[i + 1]]); ind.append(ix[off[i]:off[i + 1]]); ptr.append(ptr[-1] + off[i + 1] - off[i])
    return rows, sp.csr_matrix((np.concatenate(data).astype(np.float32), np.concatenate(ind), np.array(ptr)), shape=(len(rows), ncol))


def strat_sub(groups, cap, rng):
    g = pd.Series(np.arange(len(groups)), index=groups); per = max(1, cap // g.index.nunique())
    return np.sort(np.concatenate([rng.choice(v.values, min(len(v), per), replace=False) for _, v in g.groupby(level=0)]))


def umap(X, rep=None):
    import scanpy as sc, anndata as ad
    a = ad.AnnData(X=X if rep is None else np.zeros((rep.shape[0], 1), np.float32))
    if rep is not None: a.obsm["X_rep"] = rep; sc.pp.neighbors(a, use_rep="X_rep", n_neighbors=15, random_state=SEED)
    else:
        sc.pp.highly_variable_genes(a, n_top_genes=2000, flavor="seurat"); a = a[:, a.var.highly_variable].copy()
        sc.pp.scale(a, max_value=10); sc.tl.pca(a, n_comps=30, random_state=SEED); sc.pp.neighbors(a, n_neighbors=15, random_state=SEED)
    sc.tl.umap(a, min_dist=0.3, random_state=SEED); return a.obsm["X_umap"]


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--study", required=True); ap.add_argument("--lab", required=True); ap.add_argument("--h5ad", required=True)
    A = ap.parse_args(); rng = np.random.default_rng(SEED)
    out = P / "results/glia_viz" / A.study; out.mkdir(parents=True, exist_ok=True); log = {"study": A.study, "lab": A.lab, "h5ad": A.h5ad}
    cs = load_cellstate()
    with h5py.File(A.h5ad, "r") as f:
        names = dec(f["obs"]["_index"][:]) if "_index" in f["obs"] else dec(f["obs"][f["obs"].attrs["_index"]][:])
        ct = obs_col(f, "celltype"); smp = obs_col(f, "gsm") if "gsm" in f["obs"] else obs_col(f, "sample"); inj = obs_col(f, "injury")
        var = dec(f["var"]["_index"][:]) if "_index" in f["var"] else dec(f["var"][f["var"].attrs["_index"]][:])
        pca = f["obsm"]["X_pca"][:, :30].astype(np.float32); L = f["layers"]["lognorm"]; ncol = len(var)
        log.update(n_cells=int(len(names)), n_genes=int(ncol))
        # composition (all annotated cells)
        pd.crosstab(pd.Series(smp, name="sample"), pd.Series(ct, name="celltype")).to_csv(out / "composition.tsv", sep="\t")
        cond = pd.Series(inj).map(lambda x: "Control" if str(x).lower() in ("control", "sham", "intact", "naive") else "Injured").values
        pd.DataFrame({"sample": smp, "injury": inj, "condition": cond}).drop_duplicates().to_csv(out / "sample_conditions.tsv", sep="\t", index=False)
        # marker dot statistics (all annotated cells, chunked)
        gi = {g: i for i, g in enumerate(var)}; mk = [g for g in MARKERS if g in gi]; cols = np.array([gi[g] for g in mk])
        sums = pd.DataFrame(0.0, index=np.unique(ct), columns=mk); pos = sums.copy(); ncell = pd.Series(ct).value_counts()
        for s0 in range(0, len(names), 20000):
            rows, M = read_rows(L, np.arange(s0, min(s0 + 20000, len(names))), ncol); M = M[:, cols].toarray()
            for c in np.unique(ct[rows]):
                w = ct[rows] == c; sums.loc[c] += M[w].sum(0); pos.loc[c] += (M[w] > 0).sum(0)
        dot = pd.concat({"mean": sums.div(ncell, axis=0), "frac": pos.div(ncell, axis=0)}, axis=1)
        dot.columns = [f"{a}|{b}" for a, b in dot.columns]; dot.insert(0, "n_cells", ncell.reindex(dot.index).values)
        dot.to_csv(out / "markers_dot.tsv", sep="\t"); log["markers_missing"] = [g for g in MARKERS if g not in gi]
        # whole-tissue UMAP from stored PCA
        sub = strat_sub(smp, 60000, rng); xy = umap(None, rep=pca[sub])
        pd.DataFrame({"cell": names[sub], "sample": smp[sub], "condition": cond[sub], "celltype": ct[sub], "x": xy[:, 0], "y": xy[:, 1]}).to_csv(out / "tissue_umap.tsv.gz", sep="\t", index=False)
        log["tissue_umap_cells"] = int(len(sub))
        # microglia: canonical clean cells, canonical primary-test units and axes
        d = pd.read_csv(P / f"results/discovery_s4/cellstate/cells/{A.study}.tsv.gz", sep="\t", index_col=0)
        d = d[d.celltype == "Microglia"]; d = cs.units_primary(A.lab, d)
        if "injured" not in d: d["injured"] = ~d.is_ctrl.astype(bool)
        ax = cs.axes(d, "Microglia", "primary"); cuts = np.quantile(ax.loc[~ax.injured, "R"], cs.QS)
        ax["stratum"] = np.searchsorted(cuts, ax.R.values, side="right")
        ax[["unit", "injured", "H", "R", "stratum"]].to_csv(out / "microglia_cells.tsv.gz", sep="\t")
        log.update(microglia_cells=int(len(ax)), animals_ctrl=int(ax.loc[~ax.injured, "unit"].nunique()), animals_inj=int(ax.loc[ax.injured, "unit"].nunique()),
                   R_cuts=[float(c) for c in cuts])
        pos_ix = pd.Series(np.arange(len(names)), index=names); hit = ax.index.isin(pos_ix.index); log["microglia_id_match"] = float(hit.mean())
        ax = ax[hit]; msub = strat_sub(ax.unit.values, 30000, rng); axs = ax.iloc[msub]
        rows, M = read_rows(L, pos_ix.loc[axs.index].values, ncol)
        order = pd.Series(np.arange(len(rows)), index=rows).loc[pos_ix.loc[axs.index].values].values; M = M[order]
        xy = umap(M.copy())
        mo = axs[["unit", "injured", "H", "R", "stratum"]].copy(); mo["x"], mo["y"] = xy[:, 0], xy[:, 1]
        for g in MG_GENES:
            if g in gi: mo[g] = M[:, gi[g]].toarray().ravel()
        mo.to_csv(out / "microglia_umap.tsv.gz", sep="\t"); log["microglia_umap_cells"] = int(len(mo))
    (out / "log.json").write_text(json.dumps(log, indent=1)); print(json.dumps(log))


if __name__ == "__main__":
    main()
