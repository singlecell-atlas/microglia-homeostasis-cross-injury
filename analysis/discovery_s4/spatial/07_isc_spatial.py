#!/usr/bin/env python3
"""discovery_s4 / spatial / 07 (plan stage4d §6): GSE254161 photothrombosis Visium (Molofsky, UCSF), DESCRIPTIVE ONLY
(n = 1 rest section, 1 section at 2 d, 2 at 7 d, 2 at 21 d; deleter mouse excluded). Same per-spot scoring as 02_spatial.py
(log1p CP10k, 20-bin background from control spots, curated genes excluded, residualised on log UMI and standardised to the
control = 'rest' section spots). Distance to the lesion centre marked from the images before expression was read
(stage4d/spatial_landmarks/GSE254161_lesion_landmarks.tsv). Output: per section x band mean score (rest-spot SD units);
mid-band (500–1500 µm) astrocyte pan-reactive minus DAM. No inferential statistics across animals.
Usage: 07_isc_spatial.py <dir with extracted GSE254161 files>"""
import os  # GLIA_* path variables (publication export)
import json, re, sys, glob
from pathlib import Path
import numpy as np, pandas as pd, scipy.io, scipy.sparse as sp
P = Path(os.environ.get("GLIA_REPO_ROOT", ".")); SRC = Path(sys.argv[1]); OUT = P / "results/discovery_s4/stage4d"
BANDS = [0, 500, 1000, 1500, 2500, np.inf]; BL = ["0-500", "500-1000", "1000-1500", "1500-2500", ">2500"]
PROGS = ["homeo_microglia", "dam_lipid", "nfkb_cytokine", "ifn_type1", "mhc2_antigen", "complement", "reactive_astro_pan", "homeo_astrocyte", "proliferation"]
LM = pd.read_csv(OUT / "spatial_landmarks/GSE254161_lesion_landmarks.tsv", sep="\t")
LM = LM[LM.confidence != "excluded"]
pr = pd.read_csv(P / "analysis/discovery_s2_programs/programmes_curated.tsv", sep="\t")
secs = []
for gsm, g in LM.groupby("gsm"):
    pre = glob.glob(str(SRC / f"{gsm}_*_matrix.mtx*"))[0].rsplit("_matrix", 1)[0]
    X = scipy.io.mmread(pre + "_matrix.mtx" + (".gz" if pre + "_matrix.mtx.gz" in glob.glob(pre + "*") else "")).tocsc()
    feats = pd.read_csv(glob.glob(pre + "_features.tsv*")[0], sep="\t", header=None); bcs = pd.read_csv(glob.glob(pre + "_barcodes.tsv*")[0], header=None)[0].values
    pos = pd.read_csv(pre + "_tissue_positions.csv").set_index("barcode").loc[bcs]; sf = json.load(open(pre + "_scalefactors_json.json"))
    keep = pos.in_tissue.values == 1; X = X[:, keep]; pos = pos[keep]; um = np.asarray(X.sum(0)).ravel(); k2 = um >= 500
    X = X[:, k2].T.tocsr(); pos = pos[k2]; yh = pos.pxl_row_in_fullres.values * sf["tissue_hires_scalef"]; xh = pos.pxl_col_in_fullres.values * sf["tissue_hires_scalef"]
    for r in g.itertuples():
        thr = float(re.sub(r"[^0-9]", "", r.split_hires_y)); m = yh < thr if r.section == "top" else yh >= thr
        secs.append(dict(gsm=gsm, section=r.section, tp=r.timepoint, conf=r.confidence, X=X[m], genes=feats[1].values, xh=xh[m], yh=yh[m],
                         cx=r.x_hires, cy=r.y_hires, um_per_hpx=55.0 / sf["spot_diameter_fullres"] / sf["tissue_hires_scalef"]))
common = sorted(set.intersection(*[set(s["genes"]) for s in secs])); gi = {g: i for i, g in enumerate(common)}
def norm(X, genes):
    idx = pd.Series(np.arange(len(genes)), index=genes); idx = idx[~idx.index.duplicated()]
    Xc = X[:, idx.loc[common].values]; lib = np.asarray(X.sum(1)).ravel(); L = (sp.diags(1e4 / lib) @ Xc).tocsr(); L.data = np.log1p(L.data); return L, lib
sets = {r.programme: ([g for g in common if re.match(r.genes[8:], g)] if r.genes.startswith("PATTERN:") else [g for g in r.genes.split(",") if g in gi]) for r in pr.itertuples()}
curated = set(g for v in sets.values() for g in v)
ctrl = [s for s in secs if s["tp"] == "rest"][0]; Lc, _ = norm(ctrl["X"], ctrl["genes"])
cm = np.asarray(Lc.mean(0)).ravel(); det = np.asarray((Lc > 0).mean(0)).ravel() >= 0.01
bins = np.full(len(common), -1); bins[det] = pd.qcut(pd.Series(cm[det]).rank(method="first"), 20, labels=False).values
pool = det & ~np.isin(common, list(curated)); rows = []
for s in secs:
    L, lib = norm(s["X"], s["genes"]); B = np.column_stack([np.asarray(L[:, np.where(pool & (bins == b))[0]].mean(1)).ravel() for b in range(20)])
    d = pd.DataFrame({"log_umi": np.log(lib)})
    for k in PROGS:
        ix = [gi[g] for g in sets[k] if det[gi[g]]]
        if len(ix) < 4: continue
        w = np.bincount(bins[ix], minlength=20) / len(ix); d[k] = np.asarray(L[:, ix].mean(1)).ravel() - B @ w
    d["dist_um"] = np.hypot(s["xh"] - s["cx"], s["yh"] - s["cy"]) * s["um_per_hpx"] if s["tp"] != "rest" else np.nan
    d["gsm"], d["section"], d["tp"], d["conf"] = s["gsm"], s["section"], s["tp"], s["conf"]; rows.append(d)
SP = pd.concat(rows, ignore_index=True); c = SP.tp == "rest"
for k in [p for p in PROGS if p in SP]:
    Z = np.column_stack([np.ones(len(SP)), SP.log_umi]); b = np.linalg.lstsq(Z[c], SP[k].values[c], rcond=None)[0]; r = SP[k].values - Z @ b
    SP[k] = (r - r[c].mean()) / r[c].std(ddof=1)
SP["band"] = pd.cut(SP.dist_um, BANDS, labels=BL, right=False)
SP.to_csv(OUT / "GSE254161_spots.tsv.gz", sep="\t", index=False, float_format="%.4f")
prog = [p for p in PROGS if p in SP]
T = SP[~c].groupby(["tp", "gsm", "section", "conf", "band"], observed=True)[prog].mean().reset_index()
T = pd.concat([T, SP[~c].groupby(["tp", "gsm", "section", "conf"])[prog].mean().reset_index().assign(band="whole_section")])
n = SP[~c].groupby(["gsm", "section", "band"], observed=True).size().rename("n_spots").reset_index(); T = T.merge(n, on=["gsm", "section", "band"], how="left")
T.to_csv(OUT / "GSE254161_band_means.tsv", sep="\t", index=False, float_format="%.3f")
mid = SP[~c & SP.band.isin(["500-1000", "1000-1500"])].groupby(["tp", "gsm", "section"])[["reactive_astro_pan", "dam_lipid"]].mean()
mid["astro_minus_dam_mid"] = mid.reactive_astro_pan - mid.dam_lipid; mid.reset_index().to_csv(OUT / "GSE254161_extent.tsv", sep="\t", index=False, float_format="%.3f")
pd.set_option("display.width", 250); print(T[T.band != "whole_section"].round(2).to_string()); print(mid.round(2))
