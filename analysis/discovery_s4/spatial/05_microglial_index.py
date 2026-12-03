#!/usr/bin/env python3
"""discovery_s4 / spatial / 05 (Addendum 4c-1), part 1: microglial abundance index M from scRNA only. Genes microglia-specific in
the clean Jha_Pitt reference (log2((mg+0.1)/(max other+0.1)) >= 2, mean >= 1 CP10k in microglia), stable under injury in all four
D80 TBI laboratories (|microglial logFC| < 0.3 in every laboratory, v4 lab_level primary), curated programme genes excluded.
Writes results/discovery_s4/stage4c/microglial_index_genes.tsv (programme, gene) for scoring."""
import os  # GLIA_* path variables (publication export)
import re, numpy as np, pandas as pd
P = os.environ.get("GLIA_REPO_ROOT", ".")
ref = pd.read_csv(f"{P}/results/discovery_s4/spatial/reference_full_profiles.tsv.gz", sep="\t", index_col=0)   # full Jha_Pitt (+ Ji fallback types) profiles
mg = ref["Microglia"]; other = ref.drop(columns=["Microglia", "Macrophage", "Monocyte"]).max(1)    # myeloid neighbours excluded from the comparison
spec = np.log2((mg + .1) / (other + .1)); cand = ref.index[(spec >= 2) & (mg >= 1)]
T = pd.read_csv(f"{P}/results/deg_v4/clean/lab_level.tsv.gz", sep="\t"); T = T[(T.analysis == "primary") & (T.celltype == "Microglia")]
labs = sorted(T.lab.unique()); print("labs", labs)
w = T.pivot_table(index="gene", columns="lab", values="logFC")
stable = w.index[(w.notna().sum(1) == w.shape[1]) & (w.abs().max(1) < 0.3)]
pr = pd.read_csv(f"{P}/analysis/discovery_s2_programs/programmes_curated.tsv", sep="\t")
cur = set(g for r in pr.itertuples() if not r.genes.startswith("PATTERN:") for g in r.genes.split(","))
M = [g for g in cand if g in set(stable) and g not in cur]
print("candidates", len(cand), "stable", len(stable), "index genes", len(M), M)
assert len(M) >= 8, "fewer than 8 index genes: stop (pre-specified)"
pd.DataFrame({"programme": "microglial_index_M", "gene": M}).to_csv(f"{P}/results/discovery_s4/stage4c/microglial_index_genes.tsv", sep="\t", index=False)
