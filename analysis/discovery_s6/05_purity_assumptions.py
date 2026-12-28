#!/usr/bin/env python3
"""discovery_s6 / 05 (D90 plan E4; EXPLORATORY): sensitivity of the sort-purity-corrected homeostatic protein effect
(discovery_s4/proteomics/06_tp_purity.py, unchanged and not edited) to its reference-gene definition. Reference set =
non-curated microglia-enriched genes (reference profile Microglia >= F x max over non-myeloid types and above the median of
non-zero microglial values), F in {2, 4 (as 06), 8}; and the F = 4 set restricted to genes with small transcript effect
(|t| < 0.5), removing injury-responsive reference genes. Corrected effect = mean homeostatic protein effect - median reference
protein effect; t interval over homeostatic genes as in 06 (reference-median uncertainty not propagated, as in 06).
Output: results/discovery_s6/s6_E4_purity_assumptions.tsv"""
import os  # GLIA_* path variables (publication export)
import numpy as np, pandas as pd
from scipy import stats
P = os.environ.get("GLIA_REPO_ROOT", ".")
R = pd.read_csv(f"{P}/results/discovery_s4/spatial/reference_full_profiles.tsv.gz", sep="\t", index_col=0)
NONMY = ["Astrocyte", "Oligodendrocyte", "OPC", "Neuron_In", "Neuron_pan", "Endothelial", "Pericyte", "Fibroblast", "Ependymal"]
pr = pd.read_csv(f"{P}/analysis/discovery_s2_programs/programmes_curated.tsv", sep="\t")
CUR = set(g for r in pr.itertuples() if not r.genes.startswith("PATTERN:") for g in r.genes.split(","))
HOM = pr.set_index("programme").loc["homeo_microglia", "genes"].split(",")
G = pd.read_csv(f"{P}/results/discovery_s4/stage4d/tp_gene_level.tsv.gz", sep="\t").set_index("gene")
o = R[NONMY].max(1); thr = R.loc[R["Microglia"] > 0, "Microglia"].median()
rows = []
for pname, M in G.groupby("protein"):
    h = M[M.index.isin(HOM)]
    for F in [2, 4, 8]:
        en = set(R.index[(R["Microglia"] >= F * o.clip(lower=1e-6)) & (R["Microglia"] > thr)])
        for restrict in [False, True]:
            if restrict and F != 4: continue
            mg = M[M.index.isin(en) & ~M.index.isin(CUR)]
            if restrict: mg = mg[mg.t.abs() < .5]
            sh = np.median(mg.p); se = h.p.std(ddof=1) / np.sqrt(len(h)); tq = stats.t.ppf(.975, len(h) - 1)
            rows.append(dict(protein=pname, enrichment_fold=F, reference_restricted_tx_abs_t_lt_0_5=restrict, n_reference=len(mg), reference_median_protein=sh,
                             homeostatic_protein_mean=h.p.mean(), n_homeostatic=len(h), corrected=h.p.mean() - sh, lo=h.p.mean() - sh - tq * se, hi=h.p.mean() - sh + tq * se))
T = pd.DataFrame(rows); T.to_csv(f"{P}/results/discovery_s6/s6_E4_purity_assumptions.tsv", sep="\t", index=False, float_format="%.4g")
pd.set_option("display.width", 220); print(T.round(3).to_string())
