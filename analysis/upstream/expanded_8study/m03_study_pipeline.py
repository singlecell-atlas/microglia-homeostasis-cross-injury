#!/usr/bin/env python3
"""
Expansion M03 — per-study pipeline: load -> QC -> cluster -> annotate -> pseudobulk.

Why PER STUDY and not one re-integrated object:
  * the validated baseline must not be overwritten, and re-running scVI over the combined
    ~600k cells would change the baseline's cluster labels;
  * integration output is never used for inference anyway -- DEG runs on raw counts, and
    integration only supplies labels. Annotating each study independently with the SAME
    canonical marker panel removes the batch effect from the labelling step entirely
    instead of modelling it away;
  * it parallelises across studies.

Marker panels, the z-across-celltypes-within-cluster scoring, the threshold+margin rule
and the mandatory Unknown class are taken unchanged from the validated stage4 so that new
labels mean the same thing as baseline labels.

Usage: m03_study_pipeline.py --study GSE271769
"""
import os  # GLIA_* path variables (publication export)
from __future__ import annotations
import argparse, gzip, json, re, sys
from pathlib import Path
import numpy as np, pandas as pd, scipy.io, scipy.sparse as sp
import scanpy as sc, anndata as ad

ROOT = Path(os.environ.get("GLIA_DATA_ROOT", "data"))
EXP = ROOT / "expansion"
sys.path.insert(0, str(ROOT / "scripts"))

# --- marker panels: identical to validated stage4 -----------------------------------
PANELS = {
    "Microglia":       ["Cx3cr1","P2ry12","Tmem119","Csf1r","Hexb","Siglech","Sall1"],
    "Macrophage":      ["Mrc1","Pf4","Ms4a7","Cd163","Lyz2","Apoe"],
    "Monocyte":        ["Ly6c2","Ccr2","Plac8","Chil3"],
    "Neutrophil":      ["S100a8","S100a9","Retnlg","Mmp9"],
    "T_cell":          ["Cd3e","Cd3d","Cd8a","Trbc2","Lck"],
    "B_cell":          ["Cd79a","Cd79b","Ms4a1","Igkc"],
    "NK_cell":         ["Ncr1","Klrb1c","Gzma","Prf1"],
    "Dendritic":       ["Cd209a","H2-Ab1","Flt3","Zbtb46"],
    "Astrocyte":       ["Aqp4","Gja1","Slc1a2","Slc1a3","Gfap","Aldh1l1"],
    "Oligodendrocyte": ["Plp1","Mbp","Mog","Mag","Cnp","Cldn11"],
    "OPC":             ["Pdgfra","Cspg4","Olig1","Olig2","Sox10"],
    "Neuron_Ex":       ["Slc17a7","Satb2","Neurod6","Camk2a"],
    "Neuron_In":       ["Gad1","Gad2","Slc32a1","Dlx1"],
    "Neuron_pan":      ["Snap25","Syt1","Rbfox3","Syn1","Meg3"],
    "Endothelial":     ["Cldn5","Pecam1","Flt1","Ly6c1","Slco1a4"],
    "Pericyte":        ["Pdgfrb","Rgs5","Kcnj8","Anpep"],
    "SMC":             ["Acta2","Tagln","Myh11"],
    "Fibroblast":      ["Col1a1","Col1a2","Dcn","Lum","Pdgfra"],
    "Ependymal":       ["Foxj1","Hdc","Tmem212","Ccdc153"],
    "Lymphatic_EC":    ["Prox1","Lyve1","Flt4","Pdpn"],
    "Erythrocyte":     ["Hba-a1","Hbb-bs","Alas2"],
}
ONT_MG  = ["Sall1","Hexb","P2ry12","Tmem119","Siglech","Olfml3"]
ONT_MAC = ["Mrc1","Pf4","Ms4a7","Cd163","Lyve1","Dab2"]


# ---------------------------------------------------------------- loaders
def load_h5(p):
    A = sc.read_10x_h5(p)
    A.var_names_make_unique()
    return A

def load_triplet(mtx, feat, bc):
    """mtx is genes x cells; AnnData wants cells x genes."""
    with gzip.open(mtx, "rb") as fh:
        M = scipy.io.mmread(fh).tocsr()
    g = pd.read_csv(feat, sep="\t", header=None)
    b = pd.read_csv(bc, sep="\t", header=None)[0].astype(str).tolist()
    # symbol column: col1 when present (ENSEMBL+symbol), else col0 (symbol-only)
    sym = g[1].astype(str) if g.shape[1] >= 2 else g[0].astype(str)
    ens = g[0].astype(str) if g.shape[1] >= 2 and g[0].astype(str).str.startswith(("ENSMUSG","ENSG")).any() else None
    if M.shape[0] != len(sym):
        if M.shape[1] == len(sym):
            M = M.T.tocsr()
        else:
            raise ValueError(f"shape mismatch {M.shape} vs genes {len(sym)} barcodes {len(b)}")
    A = ad.AnnData(X=M.T.tocsr().astype(np.float32),
                   obs=pd.DataFrame(index=b),
                   var=pd.DataFrame(index=sym.values))
    if ens is not None: A.var["ensembl"] = ens.values
    A.var_names_make_unique()
    return A


def discover(study):
    """Return {gsm: AnnData-loading callable}."""
    d = EXP / "raw" / study / "files"
    files = sorted(p.name for p in d.iterdir())
    jobs = {}
    h5s = [f for f in files if f.endswith(".h5")]
    if h5s:
        for f in h5s:
            gsm = f.split("_")[0]
            jobs[gsm] = (load_h5, (d / f,))
        return jobs
    # triplets: group by GSM prefix
    byg = {}
    for f in files:
        m = re.match(r"(GSM\d+)", f)
        if not m: continue
        byg.setdefault(m.group(1), []).append(f)
    for gsm, fs in byg.items():
        mtx = next((x for x in fs if "matrix.mtx" in x), None)
        feat = next((x for x in fs if re.search(r"(features|genes)\.tsv", x)), None)
        bc = next((x for x in fs if "barcodes" in x), None)
        if not (mtx and feat and bc):
            print(f"  WARN {gsm}: incomplete triplet {fs}", file=sys.stderr); continue
        jobs[gsm] = (load_triplet, (d / mtx, d / feat, d / bc))
    return jobs


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--study", required=True)
    ap.add_argument("--mad", type=float, default=5.0)
    ap.add_argument("--min-cells-stratum", type=int, default=10)
    ap.add_argument("--resolution", type=float, default=1.0)
    ap.add_argument("--min-score", type=float, default=0.5)
    ap.add_argument("--margin", type=float, default=0.25)
    a = ap.parse_args()
    S = a.study
    outq = EXP/"stage2_qc"; outa = EXP/"stage4_annot"; outp = EXP/"stage5_pb"
    for o in (outq, outa, outp): o.mkdir(parents=True, exist_ok=True)

    meta = pd.read_csv(EXP/"meta/expansion_sample_metadata.tsv", sep="\t")
    meta = meta[(meta.study == S) & (meta.eligible == "yes")].set_index("gsm")
    jobs = discover(S)
    use = [g for g in jobs if g in meta.index]
    print(f"[{S}] libraries on disk {len(jobs)} | eligible samples {len(meta)} | loading {len(use)}")
    missing = set(meta.index) - set(jobs)
    if missing: print(f"[{S}] WARNING eligible but no matrix: {sorted(missing)}", file=sys.stderr)

    # ---- load ----
    parts = []
    for gsm in sorted(use):
        fn, args_ = jobs[gsm]
        A = fn(*args_)
        A.obs["gsm"] = gsm
        for c in ("injury","model","tissue","timepoint","sex","assay","control_type","title"):
            A.obs[c] = str(meta.loc[gsm, c])
        A.obs_names = [f"{gsm}_{x}" for x in A.obs_names]
        parts.append(A)
        print(f"  {gsm}: {A.n_obs} cells x {A.n_vars} genes  ({meta.loc[gsm,'injury']}, {meta.loc[gsm,'timepoint']})")
    A = ad.concat(parts, join="outer", fill_value=0)
    A.obs["study"] = S
    A.obs["sample"] = A.obs["gsm"]
    del parts
    print(f"[{S}] merged: {A.n_obs} cells x {A.n_vars} genes")

    # ---- QC ----
    mt = [g for g in A.var_names if g.startswith("mt-")]
    if not mt:
        sys.exit(f"FATAL [{S}]: no 'mt-' genes found. Mouse mito genes are lowercase; "
                 f"'^MT-' matches nothing and would silently disable the filter.")
    A.var["mt"] = A.var_names.isin(mt)
    sc.pp.calculate_qc_metrics(A, qc_vars=["mt"], inplace=True, percent_top=None, log1p=False)
    print(f"[{S}] mito genes matched: {len(mt)}  median pct_mt={A.obs.pct_counts_mt.median():.2f}")

    def mad_bounds(v, k):
        med = np.median(v); mad = np.median(np.abs(v - med))
        s = 1.4826 * mad
        return med - k*s, med + k*s

    # TWO-STAGE QC. The order matters and getting it wrong is silent.
    # These deposits are "filtered" matrices, but several authors called cells very
    # permissively, so the count distribution is BIMODAL: a low-complexity mode plus the
    # real cells. Computing MAD on that mixture inflates the spread so far that the upper
    # bound becomes meaningless (on GSE247339 it came out at 8.5 MILLION UMI), which
    # silently disables all high-end doublet filtering while looking like it worked.
    # So: apply a hard floor first, then derive MAD thresholds from the real-cell mode.
    floor = (A.obs.n_genes_by_counts.values >= 200) & (A.obs.total_counts.values >= 500)
    n0 = int(A.n_obs); n1 = int(floor.sum())
    A = A[floor].copy()
    lc = np.log1p(A.obs.total_counts.values); lg = np.log1p(A.obs.n_genes_by_counts.values)
    lo_c, hi_c = mad_bounds(lc, a.mad); lo_g, hi_g = mad_bounds(lg, a.mad)
    mt_hi = min(20.0, max(5.0, mad_bounds(A.obs.pct_counts_mt.values, a.mad)[1]))
    keep = ((lc >= lo_c) & (lc <= hi_c) & (lg >= lo_g) & (lg <= hi_g)
            & (A.obs.pct_counts_mt.values <= mt_hi))
    qc = dict(study=S, n_input=n0, n_after_floor=n1, n_after=int(keep.sum()),
              frac_kept_overall=round(int(keep.sum())/n0, 4),
              frac_kept_of_floor=round(float(keep.mean()), 4),
              floor_rule="n_genes>=200 & total_counts>=500",
              umi_lo=float(np.expm1(lo_c)), umi_hi=float(np.expm1(hi_c)),
              gene_lo=float(np.expm1(lo_g)), gene_hi=float(np.expm1(hi_g)),
              pct_mt_max=float(mt_hi), n_mito_genes=len(mt),
              median_umi_input=float(np.median(A.obs.total_counts)),
              median_genes_input=float(np.median(A.obs.n_genes_by_counts)))
    A = A[keep].copy()
    qc["median_umi_final"] = float(A.obs.total_counts.median())
    qc["median_genes_final"] = float(A.obs.n_genes_by_counts.median())
    print(f"[{S}] QC: {n0} -> floor {n1} -> MAD {int(keep.sum())} "
          f"({qc['frac_kept_overall']:.1%} of input) "
          f"UMI [{qc['umi_lo']:.0f},{qc['umi_hi']:.0f}] "
          f"genes [{qc['gene_lo']:.0f},{qc['gene_hi']:.0f}] pct_mt<={mt_hi:.1f}")
    json.dump(qc, open(outq/f"{S}_qc.json","w"), indent=2)

    # ---- normalize; keep raw counts for pseudobulk ----
    A.layers["counts"] = A.X.copy()
    sc.pp.normalize_total(A, target_sum=1e4); sc.pp.log1p(A)
    A.layers["lognorm"] = A.X.copy()

    # ---- cluster ----
    sc.pp.highly_variable_genes(A, n_top_genes=2000, batch_key="sample")
    Av = A[:, A.var.highly_variable].copy()
    sc.pp.scale(Av, max_value=10)
    sc.tl.pca(Av, n_comps=50, svd_solver="arpack")
    sc.pp.neighbors(Av, n_neighbors=15, n_pcs=50)
    sc.tl.leiden(Av, resolution=a.resolution, key_added="leiden", flavor="igraph", n_iterations=2)
    A.obs["leiden"] = Av.obs["leiden"].values
    A.obsm["X_pca"] = Av.obsm["X_pca"]
    print(f"[{S}] clusters: {A.obs.leiden.nunique()}")
    del Av

    # ---- annotate (validated stage4 logic) ----
    A.X = A.layers["lognorm"].copy()
    xm = A.X[:100].toarray() if sp.issparse(A.X) else np.asarray(A.X[:100])
    if np.allclose(xm, np.round(xm)) and xm.max() > 50:
        sys.exit(f"FATAL [{S}]: scoring matrix looks like raw counts")
    usable, cov = {}, {}
    for ct, genes in PANELS.items():
        pres = [g for g in genes if g in A.var_names]
        cov[ct] = dict(n_panel=len(genes), n_present=len(pres), coverage=round(len(pres)/len(genes),3),
                       missing=[g for g in genes if g not in A.var_names])
        if len(pres)/len(genes) >= 0.6 and len(pres) >= 2: usable[ct] = pres
    json.dump(cov, open(outa/f"{S}_marker_coverage.json","w"), indent=2)
    if len(usable) < 0.7*len(PANELS):
        sys.exit(f"ANNOTATION GATE FAILED [{S}]: only {len(usable)}/{len(PANELS)} panels usable")
    for ct, genes in usable.items():
        sc.tl.score_genes(A, gene_list=genes, score_name=f"sc_{ct}", use_raw=False)
    Sc = A.obs[[f"sc_{c}" for c in usable]].copy(); Sc.columns = list(usable)
    Sc["leiden"] = A.obs.leiden.values
    cm = Sc.groupby("leiden", observed=True)[list(usable)].mean()
    z = cm.sub(cm.mean(axis=1), axis=0).div(cm.std(axis=1).replace(0, np.nan), axis=0)
    rows = []
    for cl in z.index:
        zz = z.loc[cl].dropna().sort_values(ascending=False)
        if len(zz) < 2: lab, top, sec = "Unknown", np.nan, np.nan
        else:
            top, sec = float(zz.iloc[0]), float(zz.iloc[1])
            lab = zz.index[0] if (top >= a.min_score and top-sec >= a.margin) else "Unknown"
        rows.append(dict(cluster=cl, label=lab,
                         top_type=zz.index[0] if len(zz) else "-", top_z=round(top,3) if top==top else None,
                         second_type=zz.index[1] if len(zz)>1 else "-",
                         margin=round(top-sec,3) if top==top and sec==sec else None,
                         n_cells=int((Sc.leiden==cl).sum())))
    ann = pd.DataFrame(rows).sort_values("cluster")
    ann.to_csv(outa/f"{S}_cluster_annotation.tsv", sep="\t", index=False)
    z.to_csv(outa/f"{S}_cluster_scores_z.tsv", sep="\t")
    A.obs["celltype"] = A.obs.leiden.astype(str).map(dict(zip(ann.cluster.astype(str), ann.label))).fillna("Unknown")
    fu = float((A.obs.celltype=="Unknown").mean())
    print(f"[{S}] Unknown cells: {fu:.1%}")
    print(A.obs.celltype.value_counts().to_string())
    if fu > 0.30:
        sys.exit(f"ANNOTATION GATE FAILED [{S}]: {fu:.1%} Unknown")

    # ---- myeloid ontogeny audit (do not repeat the macrophage error) ----
    def score(genes, mask):
        g = [x for x in genes if x in A.var_names]
        if not g: return np.nan
        X = A[mask, g].X
        X = X.toarray() if sp.issparse(X) else np.asarray(X)
        return float(X.mean())
    mye = []
    for lab in ("Microglia","Macrophage","Monocyte"):
        m = (A.obs.celltype == lab).values
        if m.sum() < 50: continue
        mg, mac = score(ONT_MG, m), score(ONT_MAC, m)
        mye.append(dict(study=S, label=lab, n=int(m.sum()), MG_ontogeny=round(mg,3),
                        MAC_ontogeny=round(mac,3), MG_minus_MAC=round(mg-mac,3)))
    if mye:
        pd.DataFrame(mye).to_csv(outa/f"{S}_myeloid_ontogeny.tsv", sep="\t", index=False)
        print("\nmyeloid ontogeny:"); print(pd.DataFrame(mye).to_string(index=False))

    # ---- pseudobulk on RAW counts, sample x celltype ----
    A.X = A.layers["counts"]
    obs = A.obs
    keys = obs.groupby(["sample","celltype"], observed=True).size()
    keys = keys[keys >= a.min_cells_stratum]
    cols, rows_meta = {}, []
    for (smp, ct), n in keys.items():
        m = ((obs["sample"]==smp) & (obs.celltype==ct)).values
        X = A.X[m]
        v = np.asarray(X.sum(axis=0)).ravel()
        pid = f"{smp}||{ct}"
        cols[pid] = v
        r = obs.loc[m].iloc[0]
        rows_meta.append(dict(pseudobulk_id=pid, sample=smp, celltype=ct, n_cells=int(n),
                              study=S, lab=None, injury=r.injury, model=r.model, tissue=r.tissue,
                              timepoint=r.timepoint, sex=r.sex, assay=r.assay,
                              control_type=r.control_type))
    PB = pd.DataFrame(cols, index=A.var_names).astype(np.int64)
    PM = pd.DataFrame(rows_meta)
    PB.to_csv(outp/f"{S}_pseudobulk_counts.tsv.gz", sep="\t")
    PM.to_csv(outp/f"{S}_pseudobulk_meta.tsv", sep="\t", index=False)
    print(f"\n[{S}] pseudobulk: {PB.shape[1]} profiles x {PB.shape[0]} genes")
    print(PM.groupby(["celltype","injury"]).size().unstack(fill_value=0).to_string())
    A.write_h5ad(outa/f"{S}_annotated.h5ad")
    print(f"[{S}] DONE")

if __name__ == "__main__":
    main()
