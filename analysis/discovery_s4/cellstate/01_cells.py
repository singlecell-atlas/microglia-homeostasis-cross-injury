#!/usr/bin/env python3
"""
discovery_s4 / cellstate / 01 — per-cell programme scores for microglia and astrocytes of one study (plan:
docs/analysis_plans/stage4a_analysis_plan.md, section A). Reads only the existing annotated cells (unchanged annotation) and the
existing clean-cell flags; writes one compact per-cell table. Runs on the node that holds the study's h5ad.

Score = mean log1p(CP10k) of the programme genes minus an expression-matched background (bin-weighted mean of all
non-curated genes in the same one of 20 bins; bins from control-cell gene means). Then residualised on log UMI and log genes
detected (fit on control cells only) and standardised to control cells. Unresidualised standardised scores are kept as *_raw.
Usage: 01_cells.py --study GSE269748
"""
import os  # GLIA_* path variables (publication export)
import argparse, json
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp, h5py

P = Path(os.environ.get("GLIA_REPO_ROOT", "."))
TBI_ROOT = Path(os.environ.get("GLIA_DATA_ROOT", "data"))
CMP_ROOT = Path(os.path.join(os.environ.get("GLIA_DATA_ROOT", "data"), "comparators/m03/stage4_annot"))
BASE = {"GSE101901", "GSE160763", "GSE180862", "GSE206940", "GSE290150"}
CMP = {"GSE174574", "GSE245386", "GSE332910", "GSE349751", "GSE319066", "GSE226207"}
PERT = {"GSE175430", "GSE328709"}   # Stage 4d held-out validation (plan stage4d 4d-CS); m03 annotation, no contamination flags
PERT_ROOT = Path(os.path.join(os.environ.get("GLIA_DATA_ROOT", "data"), "discovery_s4/perturbation/m03/stage4_annot"))
TYPES = ["Microglia", "Astrocyte"]
OUT = P / "results/discovery_s4/cellstate/cells"; OUT.mkdir(parents=True, exist_ok=True)
NBIN, NNULL, SEED = 20, 20, 0
AMB_ASTRO = {"Lcn2", "Timp1", "Cxcl10", "Serpina3n", "Cp"}
AMB_MG = {"Ccl2", "Ccl3", "Ccl4", "Ccl12", "Cxcl10", "Cxcl2", "Il1b", "Tnf", "Il6", "Spp1", "Apoe"}
MAC_PANEL = ["Ccr2", "Ms4a7", "Ly6c2", "Plac8", "Mrc1", "Pf4", "Lyve1"]


def dec(a):
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in a])


def obs_col(f, k):
    o = f["obs"][k]
    if isinstance(o, h5py.Group):
        cats = dec(o["categories"][:]); codes = o["codes"][:]
        return np.where(codes >= 0, cats[np.clip(codes, 0, None)], "nan")
    v = o[:]
    return dec(v) if v.dtype.kind in "SO" else v


def read_rows(grp, rows):
    """rows of a CSR group (sorted indices) -> scipy CSR."""
    indptr = grp["indptr"][:]; data, ind, ptr = [], [], [0]
    # read contiguous runs to limit I/O calls
    rows = np.asarray(rows); runs = np.split(rows, np.where(np.diff(rows) != 1)[0] + 1)
    for r in runs:
        a, b = indptr[r[0]], indptr[r[-1] + 1]
        d = grp["data"][a:b]; ix = grp["indices"][a:b]; off = indptr[r[0]:r[-1] + 2] - a
        for i in range(len(r)):
            data.append(d[off[i]:off[i + 1]]); ind.append(ix[off[i]:off[i + 1]]); ptr.append(ptr[-1] + off[i + 1] - off[i])
    n = int(grp.attrs["shape"][1])
    return sp.csr_matrix((np.concatenate(data).astype(np.float32), np.concatenate(ind), np.array(ptr)), shape=(len(rows), n))


def sample_groups(S):
    """sample -> (is_control, group label, timepoint) from the canonical study metadata."""
    if S in PERT:
        m = pd.read_csv(P / "results/discovery_s4/perturbation/perturbation_sample_metadata.tsv", sep="\t")
        m = m[(m.study == S) & (m.eligible == "yes")]
        return {r.gsm: (r.injury == "Control", f"{r.genotype}|{r.injury}", str(r.timepoint)) for r in m.itertuples()}
    if S in CMP:
        m = pd.read_csv(P / "results/discovery_s3_comparators/comparator_sample_metadata.tsv", sep="\t")
        m = m[(m.study == S) & (m.eligible == "yes")]
        return {r.gsm: (r.injury in ("Control", "sham", "intact", "Sham"), str(r.injury), str(r.timepoint)) for r in m.itertuples()}
    m = pd.read_csv(P / "results/contamination_v4/combined_meta_clean.tsv", sep="\t")
    m = m[m.study == S].drop_duplicates("sample")
    return {r.sample: (r.injury == "Control", f"{r.model_group}|{r.injury}", str(r.timepoint)) for r in m.itertuples()}


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--study", required=True); S = ap.parse_args().study
    if S in PERT:
        h5 = flags = None
    elif S in CMP:
        h5 = CMP_ROOT / f"{S}_annotated.h5ad"; flags = P / f"results/discovery_s3_comparators/contamination/{S}/cell_flags.tsv.gz"
    elif S in BASE:
        h5 = TBI_ROOT / "stage4/annotated.h5ad"; flags = P / f"results/contamination_v4/{S}/cell_flags.tsv.gz"
    else:
        h5 = TBI_ROOT / f"expansion/stage4_annot/{S}_annotated.h5ad"; flags = P / f"results/contamination_v4/{S}/cell_flags.tsv.gz"
    if S in PERT:   # recorded deviation: no doublet/ambiguity flags exist; all m03 QC-passed cells
        h5 = PERT_ROOT / f"{S}_annotated.h5ad"
        with h5py.File(h5, "r") as f0:
            fl = pd.DataFrame({"sample": obs_col(f0, "gsm"), "celltype": obs_col(f0, "celltype")}, index=dec(f0["obs/_index"][:]))
        fl["dbl"] = False; fl["ambiguous"] = False
    else:
        fl = pd.read_csv(flags, sep="\t", index_col=0)
    fl = fl[(~fl.dbl.astype(bool)) & (~fl.ambiguous.astype(bool)) & fl.celltype.isin(TYPES)]
    grp = sample_groups(S)
    pr = pd.read_csv(P / "analysis/discovery_s2_programs/programmes_curated.tsv", sep="\t")
    f = h5py.File(h5, "r")
    cells = dec(f["obs/_index"][:]); genes = dec(f["var/_index"][:])
    pos = pd.Series(np.arange(len(cells)), index=cells)
    keep = fl.index[fl.index.isin(pos.index) & fl["sample"].astype(str).isin(list(grp))]
    missing = int((~fl.index.isin(pos.index)).sum())
    print(f"[{S}] clean glia {len(fl)}; in h5ad and eligible samples {len(keep)}; flags not in h5ad {missing}", flush=True)
    rows = np.sort(pos[keep].values); cid = cells[rows]
    X = read_rows(f["layers/counts"], rows); f.close()
    meta = fl.loc[cid, ["sample", "celltype"]].copy(); meta["sample"] = meta["sample"].astype(str)
    meta["is_ctrl"] = [grp[s][0] for s in meta["sample"]]; meta["group"] = [grp[s][1] for s in meta["sample"]]
    meta["timepoint"] = [grp[s][2] for s in meta["sample"]]
    # programme gene sets (symbols); PATTERN sets resolved against the gene list
    import re
    sets = {}
    for r in pr.itertuples():
        sets[r.programme] = [g for g in genes if re.match(r.genes[8:], g)] if r.genes.startswith("PATTERN:") else r.genes.split(",")
    curated = set(g for v in sets.values() for g in v) | set(MAC_PANEL)
    sets["reactive_astro_pan_ambientlight"] = [g for g in sets["reactive_astro_pan"] if g not in AMB_ASTRO]
    sets["nfkb_cytokine_ambientlight"] = [g for g in sets["nfkb_cytokine"] if g not in AMB_MG]
    sets["dam_lipid_ambientlight"] = [g for g in sets["dam_lipid"] if g not in AMB_MG]
    sets["macrophage_panel"] = MAC_PANEL
    out, info = [], {"study": S, "n_flags_missing_in_h5ad": missing}
    rng = np.random.default_rng(SEED)
    for ct in TYPES:
        ix = np.where(meta.celltype.values == ct)[0]
        if len(ix) < 50: print(f"[{S}] {ct}: {len(ix)} cells, skipped"); continue
        C = X[ix]; lib = np.asarray(C.sum(1)).ravel(); ng = np.diff(C.indptr)
        N = sp.diags(1e4 / np.maximum(lib, 1)) @ C; N.data = np.log1p(N.data); N = N.tocsc()
        ctrl = meta.is_ctrl.values[ix]
        if ctrl.sum() < 20: print(f"[{S}] {ct}: {ctrl.sum()} control cells, skipped"); continue
        det = np.asarray((C > 0).sum(0)).ravel() >= 0.01 * len(ix)
        gi = np.where(det)[0]; gname = genes[gi]
        cm = np.asarray(N[:, gi][ctrl].mean(0)).ravel()
        bins = pd.qcut(pd.Series(cm).rank(method="first"), NBIN, labels=False).values
        is_cur = np.isin(gname, list(curated))
        # per-cell bin means of the pool genes
        B = np.zeros((len(ix), NBIN), np.float32)
        Ng = N[:, gi]
        for b in range(NBIN):
            pg = np.where((bins == b) & ~is_cur)[0]
            B[:, b] = np.asarray(Ng[:, pg].mean(1)).ravel()
        g2i = {g: i for i, g in enumerate(gname)}
        sc = {}
        def score(glist):
            idx = [g2i[g] for g in glist if g in g2i]
            if len(idx) < 4: return None, len(idx)
            w = np.bincount(bins[idx], minlength=NBIN) / len(idx)
            return np.asarray(Ng[:, idx].mean(1)).ravel() - B @ w, len(idx)
        ngenes = {}
        for k, v in sets.items():
            s, n = score(v); ngenes[k] = n
            if s is not None: sc[k] = s
        # null sets matched to the bins of the home homeostatic programme
        home = "homeo_microglia" if ct == "Microglia" else "homeo_astrocyte"
        hidx = [g2i[g] for g in sets[home] if g in g2i]
        for j in range(NNULL):
            pick = []
            for b in bins[hidx]:
                cand = np.setdiff1d(np.where((bins == b) & ~is_cur)[0], pick)
                pick.append(rng.choice(cand))
            w = np.bincount(bins[pick], minlength=NBIN) / len(pick)
            sc[f"null{j+1:02d}"] = np.asarray(Ng[:, pick].mean(1)).ravel() - B @ w
        D = pd.DataFrame(sc, index=cid[ix])
        Z = np.column_stack([np.ones(len(ix)), np.log(np.maximum(lib, 1)), np.log(np.maximum(ng, 1))])
        res = {}
        for k in D.columns:
            y = D[k].values
            beta, *_ = np.linalg.lstsq(Z[ctrl], y[ctrl], rcond=None); r = y - Z @ beta
            res[k] = (r - r[ctrl].mean()) / r[ctrl].std(ddof=1)
            res[k + "_raw"] = (y - y[ctrl].mean()) / y[ctrl].std(ddof=1)
        R = pd.DataFrame(res, index=cid[ix])
        # unsupervised clusters (sensitivity, Q14)
        try:
            import scanpy as sc_, anndata as ad
            A = ad.AnnData(sp.csr_matrix(N)); A.obs_names = cid[ix]; A.var_names = genes
            sc_.pp.highly_variable_genes(A, n_top_genes=2000, flavor="seurat")
            A = A[:, A.var.highly_variable].copy(); sc_.pp.scale(A, max_value=10)
            sc_.pp.pca(A, n_comps=30, random_state=SEED); sc_.pp.neighbors(A, n_neighbors=15, random_state=SEED)
            sc_.tl.leiden(A, resolution=0.5, random_state=SEED, flavor="igraph", n_iterations=2, directed=False)
            R["cluster"] = A.obs["leiden"].astype(str).values
        except Exception as e:
            print(f"[{S}] {ct}: clustering failed: {e}"); R["cluster"] = "NA"
        R.insert(0, "log_lib", np.log(np.maximum(lib, 1))); R.insert(1, "log_ngenes", np.log(np.maximum(ng, 1)))
        R = pd.concat([meta.iloc[ix][["sample", "celltype", "is_ctrl", "group", "timepoint"]], R], axis=1)
        out.append(R); info[ct] = {"cells": int(len(ix)), "control_cells": int(ctrl.sum()), "genes_detected": int(det.sum()), "n_genes": ngenes}
        print(f"[{S}] {ct}: {len(ix)} cells ({ctrl.sum()} control), {det.sum()} genes; clusters {R.cluster.nunique()}", flush=True)
    pd.concat(out).to_csv(OUT / f"{S}.tsv.gz", sep="\t", float_format="%.4f")
    json.dump(info, open(OUT / f"{S}.json", "w"), indent=1)
    print(f"[{S}] DONE")


if __name__ == "__main__":
    main()
