#!/usr/bin/env python3
"""
contamination_v4 / 01 — cell-level doublet, ambiguity and ambient-RNA assessment for one study (audit X-04).

What is done, per study, on the SAME cells and labels that produced the v3 pseudobulk:
  1. Doublets. scanpy's scrublet per sample on raw counts (seed 0). The baseline studies already had predicted
     doublets removed at QC; the four added studies had no doublet classifier.
  2. Ambiguous cells. A cell is "ambiguous" when it carries the canonical marker score of a DIFFERENT lineage group at
     the level of real cells of that group (>= the q-th percentile of that group's own cells in the same study;
     q = 25 primary, q = 10 strict). This is a co-expression rule, independent of scrublet.
  3. Ambient profile per sample. Baseline studies: empty droplets from the STARsolo raw matrix (barcodes not called as
     cells, 1-100 UMI), i.e. the SoupX definition. Added studies deposit filtered matrices only, so empties do not
     exist; the ambient profile is APPROXIMATED by the summed profile of all barcodes in the deposit that failed the
     cell floor where such barcodes exist (GSE247339) and otherwise by the summed profile of all cells of the sample.
     The approximation is validated in the baseline studies, where both profiles are available.
  4. Contamination fraction rho per sample x cell type, SoupX logic on pseudobulk: for marker sets of other lineages
     that the population should not express, rho_set = observed set counts / (total UMI x ambient fraction of the set).
     Every rho_set is an UPPER bound (true expression or residual doublets only inflate it). rho_min = smallest bound
     (best estimate); rho_max = largest bound, capped at 0.8 (deliberately aggressive).
  5. Pseudobulk variants (integer counts): orig (must equal the stored v3 input), clean (doublets + ambiguous removed),
     clean_strict, clean_amb (clean minus rho_min x ambient), clean_ambmax (clean minus rho_max x ambient).
SoupX / CellBender themselves are not used: CellBender needs raw droplets for every sample and neither tool is in the
project containers; the estimator above is the SoupX model applied at the level at which inference is done.
Usage: 01_cells.py --study GSE269748
"""
import os  # GLIA_* path variables (publication export)
import argparse, gzip, re, sys, json
from pathlib import Path
import numpy as np, pandas as pd, scipy.io, scipy.sparse as sp, scanpy as sc, anndata as ad
ROOT = Path(os.environ.get("GLIA_DATA_ROOT", "data")); P = Path(os.environ.get("GLIA_REPO_ROOT", "."))
ap = argparse.ArgumentParser(); ap.add_argument("--study", required=True); a = ap.parse_args(); S = a.study
OUT = P/"results/contamination_v4"/S; OUT.mkdir(parents=True, exist_ok=True)
BASE = S in ("GSE101901", "GSE160763", "GSE180862", "GSE206940", "GSE290150")
GROUP = {"Microglia": "immune", "Macrophage": "immune", "Monocyte": "immune", "Neutrophil": "immune", "T_cell": "immune", "B_cell": "immune",
         "NK_cell": "immune", "Dendritic": "immune", "Astrocyte": "astro", "Oligodendrocyte": "oligo", "OPC": "oligo", "Neuron_Ex": "neuron",
         "Neuron_In": "neuron", "Neuron_pan": "neuron", "Endothelial": "vascular", "Pericyte": "vascular", "SMC": "vascular", "Fibroblast": "vascular",
         "Lymphatic_EC": "vascular", "Ependymal": "ependymal", "Erythrocyte": "ery"}
NONEXPR = {"oligo": ["Plp1", "Mbp", "Mobp", "Mog", "Mag", "Cldn11"], "neuron": ["Snap25", "Syt1", "Slc17a7", "Gad1", "Gad2", "Rbfox3"],
           "astro": ["Aqp4", "Gja1", "Slc1a2", "Aldh1l1"], "immune": ["Cx3cr1", "P2ry12", "Tmem119", "Csf1r", "Siglech", "C1qa", "C1qb"],
           "vascular": ["Cldn5", "Flt1", "Slco1a4", "Ly6c1"], "ery": ["Hba-a1", "Hba-a2", "Hbb-bs", "Hbb-bt"]}

# ---------- load cells ----------
if BASE:
    A = ad.read_h5ad(ROOT/"stage4/annotated.h5ad"); A = A[A.obs.study == S].copy(); sep = "__"
else:
    A = ad.read_h5ad(ROOT/f"expansion/stage4_annot/{S}_annotated.h5ad"); sep = "||"
A.X = A.layers["counts"].copy(); del A.layers
A.obs["sample"] = A.obs["sample"].astype(str); A.obs["celltype"] = A.obs["celltype"].astype(str)
print(f"[{S}] {A.n_obs} cells x {A.n_vars} genes; samples {A.obs['sample'].nunique()}", flush=True)

# ---------- 1. doublets ----------
if BASE:
    A.obs["dbl_score"] = A.obs["doublet_score"].astype(float); A.obs["dbl"] = False     # predicted doublets were removed at QC
    print(f"[{S}] baseline: predicted doublets already removed at stage 2 (scores kept)")
else:
    sc_, pr = np.full(A.n_obs, np.nan), np.zeros(A.n_obs, bool)
    for smp in sorted(A.obs["sample"].unique()):
        ix = np.where(A.obs["sample"].values == smp)[0]
        if len(ix) < 200: continue
        B = ad.AnnData(A.X[ix].copy())
        try:
            sc.pp.scrublet(B, random_state=0, verbose=False)
            sc_[ix] = B.obs["doublet_score"].values; pr[ix] = B.obs["predicted_doublet"].values.astype(bool)
        except Exception as e: raise SystemExit(f"scrublet failed for {smp}: {e}")      # fail closed (review RV-04); not triggered in the stored run (all cells have a doublet score)
        print(f"  {smp}: n={len(ix)} predicted doublets {pr[ix].mean():.2%}", flush=True)
    A.obs["dbl_score"] = sc_; A.obs["dbl"] = pr

# ---------- 2. ambiguous cells ----------
obs = A.obs; grp = obs.celltype.map(GROUP)
# reference panels: lineage-defining types whose panels do not contain genes of other lineages (the Macrophage panel
# contains Apoe, the OPC panel Olig1/Olig2/Pdgfra, mural panels overlap; these are not used as evidence of mixing)
REFS = {"Microglia": ["sc_Microglia"], "Astrocyte": ["sc_Astrocyte"], "Oligodendrocyte": ["sc_Oligodendrocyte"], "Neuron": ["sc_Neuron_Ex", "sc_Neuron_In", "sc_Neuron_pan"],
        "Endothelial": ["sc_Endothelial"], "Neutrophil": ["sc_Neutrophil"], "Ependymal": ["sc_Ependymal"]}
REFGROUP = {"Microglia": "immune", "Astrocyte": "astro", "Oligodendrocyte": "oligo", "Neuron": "neuron", "Endothelial": "vascular", "Neutrophil": "immune", "Ependymal": "ependymal"}
gs = pd.DataFrame({r: obs[[c for c in cols if c in obs]].max(axis=1) for r, cols in REFS.items()})
lab = obs.celltype.replace({"Neuron_Ex": "Neuron", "Neuron_In": "Neuron", "Neuron_pan": "Neuron"})
thr = {}
for r in gs.columns:
    own = gs.loc[(lab == r).values, r]
    # strict threshold: 10th percentile, but never below half of the lineage's own median score (review RA-06: a zero or
    # negative percentile would flag cells without any expression of the other lineage's markers)
    if len(own) >= 50 and np.median(own) > 0: thr[r] = (float(max(np.percentile(own, 25), 0.5*np.median(own))), float(max(np.percentile(own, 10), 0.5*np.median(own))))
amb = np.zeros(A.n_obs, bool); ambs = np.zeros(A.n_obs, bool); which = np.array([""]*A.n_obs, dtype=object)
for g, (q25, q10) in thr.items():
    other = (grp != REFGROUP[g]).values & grp.notna().values
    h = other & (gs[g].values >= q25); amb |= h; which[h] = np.where(which[h] == "", g, which[h] + "+" + g)
    ambs |= other & (gs[g].values >= q10)
A.obs["ambiguous"] = amb; A.obs["ambiguous_strict"] = ambs | amb; A.obs["ambiguous_with"] = which
json.dump({g: dict(q25=v[0], q10=v[1]) for g, v in thr.items()}, open(OUT/"ambiguity_thresholds.json", "w"), indent=1)
fl = A.obs[["sample", "celltype", "dbl_score", "dbl", "ambiguous", "ambiguous_strict", "ambiguous_with", "total_counts"]]
fl.to_csv(OUT/"cell_flags.tsv.gz", sep="\t")
t = fl.groupby("celltype").agg(n=("dbl", "size"), doublet=("dbl", "mean"), ambiguous=("ambiguous", "mean"), ambiguous_strict=("ambiguous_strict", "mean"),
                               either=("dbl", lambda s: float((s | fl.loc[s.index, "ambiguous"]).mean())))
t.round(4).to_csv(OUT/"cell_flags_by_celltype.tsv", sep="\t"); print(t.round(3).to_string(), flush=True)

# ---------- 3. ambient profile per sample ----------
genes = np.array(A.var_names); samples = sorted(A.obs["sample"].unique())
cellprof = {s: np.asarray(A.X[(A.obs["sample"] == s).values].sum(0)).ravel() for s in samples}
soup, src = {}, {}
if BASE:
    for s in samples:
        d = ROOT/f"quant/solo/{s}/Solo.out/GeneFull"
        hdr = [l for l in [next(open(d/"raw/matrix.mtx")) for _ in range(1)]]; t = pd.read_csv(d/"raw/matrix.mtx", sep=" ", skiprows=2, header=None, dtype=np.int64, engine="c")   # fast reader (first data row = dimensions)
        nr, ncol, _ = t.iloc[0]; t = t.iloc[1:]; M = sp.csc_matrix((t[2].values, (t[0].values-1, t[1].values-1)), shape=(int(nr), int(ncol))); del t
        bc = pd.read_csv(d/"raw/barcodes.tsv", header=None)[0].values; fbc = set(pd.read_csv(d/"filtered/barcodes.tsv", header=None)[0].values)
        tot = np.asarray(M.sum(0)).ravel(); e = (tot >= 1) & (tot <= 100) & ~pd.Series(bc).isin(fbc).values
        v = np.asarray(M[:, e].sum(1)).ravel(); assert len(v) == len(genes)
        soup[s] = v; src[s] = f"empty droplets (n={int(e.sum())}, UMI={int(v.sum())})"; print("  soup", s, src[s], flush=True)
elif S == "GSE247339":
    d = ROOT/f"expansion/raw/{S}/files"; gi = {g: i for i, g in enumerate(genes)}
    for s in samples:
        fs = [f.name for f in d.iterdir() if f.name.startswith(s + "_")]
        mtx = next(x for x in fs if "matrix.mtx" in x); ft = next(x for x in fs if re.search(r"(features|genes)\.tsv", x)); bcf = next(x for x in fs if "barcodes" in x)
        with gzip.open(d/mtx, "rb") as fh: M = scipy.io.mmread(fh).tocsc()
        g = pd.read_csv(d/ft, sep="\t", header=None); sym = (g[1] if g.shape[1] >= 2 else g[0]).astype(str).values
        if M.shape[0] != len(sym): M = M.T.tocsc()
        bc = pd.read_csv(d/bcf, header=None)[0].astype(str).values; kept = set(x.split("_", 1)[1] for x in A.obs_names[(A.obs["sample"] == s).values])
        tot = np.asarray(M.sum(0)).ravel(); ng = np.asarray((M > 0).sum(0)).ravel(); e = ((tot < 500) | (ng < 200)) & ~pd.Series(bc).isin(kept).values
        v0 = np.asarray(M[:, e].sum(1)).ravel(); v = np.zeros(len(genes))
        symu = pd.Index(sym); 
        for j, name in enumerate(symu):
            if name in gi: v[gi[name]] += v0[j]
        soup[s] = v; src[s] = f"sub-floor barcodes of the deposit (n={int(e.sum())}, UMI={int(v0.sum())})"; print("  soup", s, src[s], flush=True)
else:
    for s in samples: soup[s] = cellprof[s].astype(float); src[s] = "all cells of the sample (proxy; no empty droplets deposited)"
SP = pd.DataFrame({s: soup[s]/max(soup[s].sum(), 1) for s in samples}, index=genes)
CP = pd.DataFrame({s: cellprof[s]/max(cellprof[s].sum(), 1) for s in samples}, index=genes)
SP.to_csv(OUT/"ambient_profile_fraction.tsv.gz", sep="\t"); CP.to_csv(OUT/"allcell_profile_fraction.tsv.gz", sep="\t")
# marker-set fractions in the ambient profile versus the all-cell proxy (review RA-04: validate the fractions that drive rho, not only the global correlation)
pd.DataFrame([dict(sample=s, marker_set=g, ambient_fraction=float(SP.loc[[q for q in NONEXPR[g] if q in SP.index], s].sum()), allcell_fraction=float(CP.loc[[q for q in NONEXPR[g] if q in CP.index], s].sum())) for s in samples for g in NONEXPR]).assign(
    ratio_allcell_to_ambient=lambda d: d.allcell_fraction/d.ambient_fraction).to_csv(OUT/"ambient_marker_fraction_validation.tsv", sep="\t", index=False)
val = []
for s in samples:                                  # proxy validation: ambient vs all-cell profile
    x, y = SP[s].values, CP[s].values; k = (x > 0) | (y > 0)
    val.append(dict(sample=s, source=src[s], spearman_vs_allcell=float(pd.Series(x[k]).corr(pd.Series(y[k]), method="spearman")),
                    pearson_log=float(np.corrcoef(np.log10(x[k]*1e6+1), np.log10(y[k]*1e6+1))[0, 1]),
                    **{f"amb_frac_{g}": float(SP.loc[[q for q in NONEXPR[g] if q in SP.index], s].sum()) for g in NONEXPR},
                    **{f"cell_frac_{g}": float(CP.loc[[q for q in NONEXPR[g] if q in CP.index], s].sum()) for g in NONEXPR}))
pd.DataFrame(val).to_csv(OUT/"ambient_profile_validation.tsv", sep="\t", index=False)

# ---------- 4/5. pseudobulk variants and rho ----------
def pseudobulk(mask):
    o = A.obs[mask]; X = A.X[mask]; key = (o["sample"] + sep + o["celltype"]).values; cats = pd.Categorical(key)
    ind = sp.csr_matrix((np.ones(len(cats), np.float32), (cats.codes, np.arange(len(cats)))), shape=(len(cats.categories), len(cats)))
    PB = np.asarray((ind @ X).todense()).astype(np.int64); n = np.asarray(ind.sum(1)).ravel().astype(int)
    return pd.DataFrame(PB.T, index=genes, columns=list(cats.categories)), pd.Series(n, index=list(cats.categories))
allm = np.ones(A.n_obs, bool); clean = ~(A.obs.dbl.values | A.obs.ambiguous.values); strict = ~(A.obs.dbl.values | A.obs.ambiguous_strict.values)
PB0, n0 = pseudobulk(allm); PB1, n1 = pseudobulk(clean); PB2, n2 = pseudobulk(strict)
def rho_table(PB, SP=SP):
    R = []
    for pid in PB.columns:
        s, ct = pid.split(sep); g0 = GROUP.get(ct); N = PB[pid].sum(); r = dict(pseudobulk_id=pid, sample=s, celltype=ct, total_umi=int(N))
        ests = {}
        for g, gl in NONEXPR.items():
            if g == g0 or (g0 == "vascular" and g == "ery") or g0 is None: continue
            gl = [q for q in gl if q in PB.index]; exp = N*SP.loc[gl, s].sum(); ob = PB.loc[gl, pid].sum()
            if exp >= 30: ests[g] = ob/exp
            r[f"rho_{g}"] = ob/exp if exp >= 30 else np.nan
        # all three are limited to 0.8 so that rho_min <= rho_med <= rho_max always holds (review RA-05)
        r["rho_min"] = min(0.8, min(ests.values())) if ests else np.nan; r["rho_max"] = min(0.8, max(ests.values())) if ests else np.nan; r["rho_med"] = min(0.8, float(np.median(list(ests.values())))) if ests else np.nan; r["n_sets"] = len(ests)
        r["rho_min_set"] = min(ests, key=ests.get) if ests else ""; R.append(r)
    return pd.DataFrame(R)
R1 = rho_table(PB1); R1.to_csv(OUT/"rho_clean.tsv", sep="\t", index=False); R0 = rho_table(PB0); R0.to_csv(OUT/"rho_orig.tsv", sep="\t", index=False)
def correct(PB, R, col, SP=SP):
    out = PB.copy(); rr = R.set_index("pseudobulk_id")
    for pid in PB.columns:
        s = pid.split(sep)[0]; rho = rr.loc[pid, col]
        if not np.isfinite(rho): continue
        out[pid] = np.maximum(0, np.rint(PB[pid].values - rho*PB[pid].sum()*SP[s].values)).astype(np.int64)
    return out
R1p = rho_table(PB1, CP); R1p.to_csv(OUT/"rho_clean_proxyprofile.tsv", sep="\t", index=False)     # everything recomputed with the all-cell proxy, also where empty droplets exist
V = {"clean_ambmed": (correct(PB1, R1, "rho_med"), n1), "clean_ambproxy": (correct(PB1, R1p, "rho_min", CP), n1), "orig": (PB0, n0), "clean": (PB1, n1), "clean_strict": (PB2, n2), "clean_amb": (correct(PB1, R1, "rho_min"), n1), "clean_ambmax": (correct(PB1, R1, "rho_max"), n1),
     "orig_amb": (correct(PB0, R0, "rho_min"), n0)}
for k, (pb, n) in V.items():
    keep = n[n >= 10].index; pb = pb[keep]; pb = pb[pb.sum(1) > 0] if k == "orig" else pb
    pb.to_csv(OUT/f"pb_{k}.tsv.gz", sep="\t"); n[keep].rename("n_cells").to_csv(OUT/f"pb_{k}_ncells.tsv", sep="\t")
print(R1.groupby("celltype")[["rho_min", "rho_max"]].median().round(3).to_string())
print(f"[{S}] DONE", flush=True)
