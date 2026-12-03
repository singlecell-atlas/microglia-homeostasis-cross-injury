#!/usr/bin/env python3
"""discovery_s4 / proteomics / 03 (Addendum 4c-2): PXD055588 sorted microglia, tMCAO 24 h, ipsilateral (IL) vs contralateral (CL).
Sample key from the authors' DEP object (exp_design_input; 6 retained replicates per side; replicate number pairs IL and CL of
one animal). PG.Quantity log2, median-centred; proteins quantified in all 12 samples; programme scores with the identical
background rule (bins from CL means; >= 4 proteins); paired donor-level t (IL − CL). Runs on gpu-03."""
import os  # GLIA_* path variables (publication export)
import re, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "analysis/discovery_s4"))
from common import P, one_sample, ci
D = os.path.join(os.environ.get("GLIA_DATA_ROOT", "data"), "discovery_s4/proteomics/PXD055588")
key = pd.read_csv(f"{D}/an/exp_design_input.tsv", sep="\t")
X = pd.read_csv(f"{D}/Protein_Level_Output_LFQ_Qty_MS1_MS2.tsv", sep="\t", low_memory=False)
qc = {c: re.search(r"BrookeW_(S\d+(?:_\d+)?)\.raw\.PG\.Quantity", c).group(1) for c in X.columns if c.endswith("PG.Quantity") and "BrookeW_S" in c}
lab2col = {l.split("BrookeW_")[1]: c for c, l in [(c, "BrookeW_" + s) for c, s in qc.items()]}
cols = {r.label.split("BrookeW_")[1]: lab2col[r.label.split("BrookeW_")[1]] for r in key.itertuples()}
L = np.log2(X[list(cols.values())].apply(pd.to_numeric, errors="coerce").replace(0, np.nan)); L.columns = list(cols.keys())
L = L - L.median(); L.index = X["PG.Genes"].astype(str).str.split(";").str[0]; L = L.groupby(level=0).mean().dropna()
key["s"] = key.label.str.split("BrookeW_").str[1]
il = key[key.condition == "Isotype_IL"].set_index("replicate").s; cl = key[key.condition == "Isotype_CL"].set_index("replicate").s
pairs = [(il[r], cl[r]) for r in il.index if r in cl.index]
pr = pd.read_csv(f"{P}/analysis/discovery_s2_programs/programmes_curated.tsv", sep="\t")
sets = {r.programme: r.genes.split(",") for r in pr.itertuples() if not r.genes.startswith("PATTERN:")}
cur = set(g for v in sets.values() for g in v)
cm = L[[c for _, c in pairs]].mean(1); bins = pd.qcut(cm.rank(method="first"), 20, labels=False); pool = ~L.index.isin(cur)
bm = {b: L[pool & (bins.values == b)].mean() for b in range(20)}
rows = []
for k, v in sets.items():
    g = [x for x in v if x in L.index]
    if len(g) < 4: continue
    w = bins.loc[g].value_counts(normalize=True); sc = L.loc[g].mean() - sum(w[b] * bm[b] for b in w.index)
    d = np.array([sc[a] - sc[b] for a, b in pairs]); e = one_sample(d); lo, hi = ci(*e)
    rows.append(dict(programme=k, n_proteins=len(g), est=e[0], se=e[1], df=e[2], lo=lo, hi=hi, n_pairs=len(d), n_pairs_down=int((d < 0).sum())))
R = pd.DataFrame(rows).sort_values("est"); R.to_csv(f"{P}/results/discovery_s4/proteomics/PXD055588_microglia_IL_vs_CL.tsv", sep="\t", index=False)
pd.set_option("display.width", 200); print("pairs", pairs, "proteins complete", len(L)); print(R.round(2).to_string(index=False))
