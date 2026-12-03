#!/usr/bin/env python3
"""discovery_s4 / proteomics / 04 (descriptive, follows Addendum 4c-2): per-protein effects of the curated microglial homeostatic
genes in the two sorted-microglia proteomes (PXD055588 tMCAO 24 h IL vs CL, paired; PXD033628 mFPI 3 d vs naive), next to the
D80/Stage 2 transcript effects of the same genes (category mean of laboratory logFC in microglia, v4/D80 gene-level tables)."""
import re, sys, zipfile, io
import numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "analysis/discovery_s4"))
sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "analysis/discovery_s4/proteomics"))
from common import P, one_sample, two_group, ci
H = "P2ry12,P2ry13,Tmem119,Cx3cr1,Sall1,Fcrls,Gpr34,Siglech,Olfml3,Hexb,Csf1r,Selplg,Tgfbr1,Slc2a5,Mef2c".split(",")
import os
D = os.environ.get("DATA", os.path.join(os.environ.get("GLIA_DATA_ROOT", "data"), "discovery_s4/proteomics"))
# PXD055588
key = pd.read_csv(f"{D}/PXD055588/an/exp_design_input.tsv", sep="\t"); key["s"] = key.label.str.split("BrookeW_").str[1]
X = pd.read_csv(f"{D}/PXD055588/Protein_Level_Output_LFQ_Qty_MS1_MS2.tsv", sep="\t", low_memory=False)
col = {re.search(r"BrookeW_(S\d+(?:_\d+)?)\.raw\.PG\.Quantity", c).group(1): c for c in X.columns if c.endswith("PG.Quantity") and "BrookeW_S" in c}
L = np.log2(X[[col[s] for s in key.s]].apply(pd.to_numeric, errors="coerce").replace(0, np.nan)); L.columns = list(key.s); L = L - L.median()
L.index = X["PG.Genes"].astype(str).str.split(";").str[0]; L = L.groupby(level=0).mean()
il = key[key.condition == "Isotype_IL"].set_index("replicate").s; cl = key[key.condition == "Isotype_CL"].set_index("replicate").s
rows = []
for g in H:
    if g not in L.index: rows.append(dict(gene=g, mcao_prot=np.nan)); continue
    d = np.array([L.at[g, il[r]] - L.at[g, cl[r]] for r in il.index if r in cl.index]); e = one_sample(d); lo, hi = ci(*e)
    rows.append(dict(gene=g, mcao_prot=e[0], mcao_lo=lo, mcao_hi=hi, mcao_n=int(np.isfinite(d).sum())))
R = pd.DataFrame(rows).set_index("gene")
# PXD033628 (protein_effects table from 01)
PE = pd.read_csv(f"{P}/results/discovery_s4/proteomics/protein_effects.tsv.gz", sep="\t")
f = PE[(PE.dataset == "PXD033628") & PE.primary].set_index("gene")
R["mfpi_prot"] = f.est.reindex(R.index); R["mfpi_lo"] = (f.est - 2.2 * f.se).reindex(R.index); R["mfpi_hi"] = (f.est + 2.2 * f.se).reindex(R.index)
# transcripts: microglial laboratory logFC, category means (TBI v4 lab_level; ischaemia D80 gene_level)
T = pd.read_csv(f"{P}/results/deg_v4/clean/lab_level.tsv.gz", sep="\t"); T = T[(T.analysis == "primary") & (T.celltype == "Microglia")]
G = pd.read_csv(f"{P}/results/discovery_s3_comparators/clean/gene_level.tsv.gz", sep="\t"); G = G[(G.celltype == "Microglia") & G.test.str.startswith("LAB_") & ~G.lab.str.startswith("Ninkovic")]   # D83 audit fix: stab wound excluded from the ischaemia mean
R["tbi_tx"] = T.groupby("gene").logFC.mean().reindex(R.index); R["isc_tx"] = G.groupby("gene").logFC.mean().reindex(R.index)
R.to_csv(f"{P}/results/discovery_s4/proteomics/microglial_homeostatic_protein_vs_transcript.tsv", sep="\t")
pd.set_option("display.width", 200); print(R.round(2).to_string())
