#!/usr/bin/env python3
"""discovery_s4 / proteomics / 06 (EXPLORATORY, not in the stage4d plan; prompted by TP5, where homeostatic excess disappeared
from the genome-wide residual after adjustment for microglial transcript abundance): does sort purity explain the homeostatic
transcript–protein dissociation? Microglia-enriched genes = reference profile (spatial/reference_full_profiles.tsv.gz,
scRNA/snRNA cell-type means) Microglia >= 4x the maximum over non-myeloid types and Microglia above the median of non-zero
microglial values. Quantities (gene-level table from 05):
 (1) purity shift: median protein effect of non-curated genes enriched for each cell type (bootstrap CI over genes);
 (2) purity-corrected homeostatic protein effect = homeostatic mean protein effect − microglia-enriched shift;
 (3) homeostatic attenuation vs non-curated microglia-enriched genes whose transcripts fall (t < −0.5): Welch difference;
 (4) the same comparison for protein effect alone."""
import os  # GLIA_* path variables (publication export)
import sys
import numpy as np, pandas as pd
from scipy import stats
P = os.environ.get("GLIA_REPO_ROOT", "."); OUT = f"{P}/results/discovery_s4/stage4d"
rng = np.random.default_rng(1)
R = pd.read_csv(f"{P}/results/discovery_s4/spatial/reference_full_profiles.tsv.gz", sep="\t", index_col=0)
NONMY = ["Astrocyte", "Oligodendrocyte", "OPC", "Neuron_In", "Neuron_pan", "Endothelial", "Pericyte", "Fibroblast", "Ependymal"]
def enriched(ct, others):
    o = R[others].max(1); thr = R.loc[R[ct] > 0, ct].median()
    return set(R.index[(R[ct] >= 4 * o.clip(lower=1e-6)) & (R[ct] > thr)])
EN = {"Microglia": enriched("Microglia", NONMY)}
for ct in ["Astrocyte", "Oligodendrocyte", "Endothelial", "Pericyte", "Neuron_pan"]:
    EN[ct] = enriched(ct, [c for c in NONMY + ["Microglia", "Macrophage"] if c != ct])
pr = pd.read_csv(f"{P}/analysis/discovery_s2_programs/programmes_curated.tsv", sep="\t")
CUR = set(g for r in pr.itertuples() if not r.genes.startswith("PATTERN:") for g in r.genes.split(","))
HOM = pr.set_index("programme").loc["homeo_microglia", "genes"].split(",")
G = pd.read_csv(f"{OUT}/tp_gene_level.tsv.gz", sep="\t").set_index("gene")


def boot_med(x):
    x = np.asarray(x); b = [np.median(rng.choice(x, len(x))) for _ in range(2000)]; return np.median(x), np.quantile(b, .025), np.quantile(b, .975)


def welch(a, b):
    st = stats.ttest_ind(a, b, equal_var=False); d = np.mean(a) - np.mean(b); se = abs(d / st.statistic); t = stats.t.ppf(.975, st.df)
    return d, d - t * se, d + t * se


rows = []
for pname, M in G.groupby("protein"):
    M = M.copy()
    for ct, s in EN.items():
        x = M[M.index.isin(s) & ~M.index.isin(CUR)].p
        if len(x) >= 5: m, lo, hi = boot_med(x); rows.append(dict(protein=pname, quantity=f"purity_shift_{ct}_enriched_protein_median", n=len(x), est=m, lo=lo, hi=hi))
    mg = M[M.index.isin(EN["Microglia"]) & ~M.index.isin(CUR)]; h = M[M.index.isin(HOM)]
    sh = np.median(mg.p)
    rows.append(dict(protein=pname, quantity="homeostatic_protein_mean_purity_corrected", n=len(h), est=h.p.mean() - sh,
                     lo=h.p.mean() - sh - stats.t.ppf(.975, len(h) - 1) * h.p.std(ddof=1) / np.sqrt(len(h)), hi=h.p.mean() - sh + stats.t.ppf(.975, len(h) - 1) * h.p.std(ddof=1) / np.sqrt(len(h))))
    dn = mg[(mg.t < -.5)]
    rows.append(dict(protein=pname, quantity="n_microglia_enriched_noncurated_tx_down", n=len(dn), est=dn.t.mean(), lo=np.nan, hi=np.nan))
    if len(dn) >= 5:
        for q in ["A", "p"]:
            d, lo, hi = welch(h[q], dn[q]); rows.append(dict(protein=pname, quantity=f"homeostatic_minus_MGenriched_txdown_{q}", n=len(dn), est=d, lo=lo, hi=hi))
        rows.append(dict(protein=pname, quantity="MGenriched_txdown_protein_mean", n=len(dn), est=dn.p.mean(), lo=dn.p.mean() - 2 * dn.p.std(ddof=1) / np.sqrt(len(dn)), hi=dn.p.mean() + 2 * dn.p.std(ddof=1) / np.sqrt(len(dn))))
        rows.append(dict(protein=pname, quantity="MGenriched_txdown_attenuation_mean", n=len(dn), est=dn.A.mean(), lo=dn.A.mean() - 2 * dn.A.std(ddof=1) / np.sqrt(len(dn)), hi=dn.A.mean() + 2 * dn.A.std(ddof=1) / np.sqrt(len(dn))))
        dn[["t", "p", "A"]].assign(protein=pname).to_csv(f"{OUT}/tp_purity_MGenriched_txdown_{pname}.tsv", sep="\t", float_format="%.3f")
T = pd.DataFrame(rows); T.to_csv(f"{OUT}/tp_purity_exploratory.tsv", sep="\t", index=False, float_format="%.4g")
pd.set_option("display.width", 200); print(T.round(3).to_string()); print({k: len(v) for k, v in EN.items()})
