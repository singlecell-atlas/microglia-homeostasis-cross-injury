#!/usr/bin/env python3
"""discovery_s4 / perturbation / 03 (Addendum 4c-3/4c-4). write: log2(x+1) matrices + sample sheets for common_score.R (log2 mode)
from GSE228309 (TPM; Veh/PLX/Ana/PLX+Ana CCI 5 d, sham) and GSE196121 (authors' normalised values; PLX vs Veh CCI 30 d, sex).
contrast: pre-specified contrasts with the animal as the unit (cell-mean model; GSE196121 with sex as a covariate)."""
import os  # GLIA_* path variables (publication export)
import sys, re
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "analysis/discovery_s4"))
from common import P, ci
W = Path(os.path.join(os.environ.get("GLIA_DATA_ROOT", "data"), "discovery_s4/perturbation")); OUT = Path(P) / "results/discovery_s4/stage4c"
if sys.argv[1] == "write":
    x = pd.read_csv(W / "GSE228309_TBI_PLX-Anakinra_TPM_allgenes.txt.gz", sep="\t", low_memory=False)
    sc = [c for c in x.columns if c.endswith(" - linear")]
    m = x.set_index("Feature ID")[sc].apply(pd.to_numeric, errors="coerce"); m = m[m.index.notna()].groupby(level=0).mean()
    grp = [re.search(r"_(Veh|PLX\+Ana|PLX|Ana|Sham) - linear", c).group(1).replace("PLX+Ana", "Combo") for c in sc]
    L = np.log2(m.fillna(0) + 1); L.columns = [f"{g}_{i}" for i, g in enumerate(grp)]; L = L[(L > 0).mean(1) >= 0.5]
    L.to_csv(W / "GSE228309_log2.tsv.gz", sep="\t"); pd.DataFrame({"sample": L.columns, "group": grp, "is_ctrl": [g == "Sham" for g in grp]}).to_csv(W / "GSE228309_sheet.tsv", sep="\t", index=False)
    y = pd.read_csv(W / "GSE196121_CCI_PLX-Vehicle_DeSeq2raw.txt.gz", sep="\t", index_col=0).groupby(level=0).mean()
    L2 = np.log2(y.fillna(0) + 1); L2 = L2[(L2 > 0).mean(1) >= 0.5]
    g2 = ["PLX" if "PLX" in c else "Veh" for c in L2.columns]
    L2.to_csv(W / "GSE196121_log2.tsv.gz", sep="\t")
    pd.DataFrame({"sample": L2.columns, "group": g2, "is_ctrl": [g == "Veh" for g in g2], "sex": [c[0] for c in L2.columns]}).to_csv(W / "GSE196121_sheet.tsv", sep="\t", index=False)
    print("written", L.shape, L2.shape); sys.exit(0)
rows = []
def add(ds, pg, cn, est, se, df, n):
    lo, hi = ci(est, se, df); rows.append(dict(dataset=ds, programme=pg, contrast=cn, est=est, se=se, df=df, lo=lo, hi=hi, n=n))
s = pd.read_csv(W / "GSE228309_scores.tsv", sep="\t")
C = {"anakinra_minus_vehicle": {"Ana": 1, "Veh": -1}, "PLX_minus_vehicle": {"PLX": 1, "Veh": -1}, "injury_vehicle_minus_sham": {"Veh": 1, "Sham": -1},
     "interaction_combo": {"Combo": 1, "PLX": -1, "Ana": -1, "Veh": 1}}
for pg, d in s.groupby("programme"):
    m = d.groupby("group").score.mean(); n = d.groupby("group").size(); r = d.score - d.group.map(m); dfr = len(d) - len(m); s2 = (r**2).sum() / dfr
    for cn, w in C.items():
        est = sum(w[k] * m[k] for k in w); se = np.sqrt(s2 * sum(w[k]**2 / n[k] for k in w)); add("GSE228309", pg, cn, est, se, dfr, dict(n))
s = pd.read_csv(W / "GSE196121_scores.tsv", sep="\t")
for pg, d in s.groupby("programme"):
    X = np.column_stack([np.ones(len(d)), (d.group == "PLX").astype(float), (d.sex == "F").astype(float)]); b, *_ = np.linalg.lstsq(X, d.score.values, rcond=None)
    r = d.score.values - X @ b; dfr = len(d) - 3; s2 = (r**2).sum() / dfr; se = np.sqrt(s2 * np.linalg.inv(X.T @ X)[1, 1])
    add("GSE196121", pg, "PLX_repopulated_minus_vehicle_30d", b[1], se, dfr, dict(d.group.value_counts()))
R = pd.DataFrame(rows); OUT.mkdir(exist_ok=True); R.to_csv(OUT / "il1_plx_contrasts.tsv", sep="\t", index=False)
K = ["homeo_microglia", "microglial_index_M", "dam_lipid", "nfkb_cytokine", "ifn_type1", "mhc2_antigen", "complement", "reactive_astro_pan", "homeo_astrocyte", "proliferation"]
pd.set_option("display.width", 200); print(R[R.programme.isin(K)][["dataset", "contrast", "programme", "est", "lo", "hi"]].round(2).to_string(index=False))
