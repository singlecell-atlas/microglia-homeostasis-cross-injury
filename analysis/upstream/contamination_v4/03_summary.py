#!/usr/bin/env python3
"""contamination_v4 / 03 — cohort-level summary of the cell-level assessment: cells flagged, ambient-profile validation,
contamination fractions."""
import os  # GLIA_* path variables (publication export)
import pandas as pd, numpy as np
from pathlib import Path
P = Path(os.environ.get("GLIA_REPO_ROOT", ".")); C = P/"results/contamination_v4"
ST = ["GSE101901", "GSE160763", "GSE180862", "GSE206940", "GSE290150", "GSE247339", "GSE269748", "GSE271769", "GSE277487"]
MAIN = ["Microglia", "Astrocyte", "Endothelial", "Oligodendrocyte", "OPC", "Neuron_pan", "Neuron_Ex", "Neuron_In", "Pericyte", "Ependymal"]
fl, rho, val = [], [], []
for s in ST:
    f = pd.read_csv(C/s/"cell_flags.tsv.gz", sep="\t", index_col=0); f["study"] = s; fl.append(f)
    r = pd.read_csv(C/s/"rho_clean.tsv", sep="\t"); r["study"] = s; rho.append(r); v = pd.read_csv(C/s/"ambient_profile_validation.tsv", sep="\t"); v["study"] = s; val.append(v)
F = pd.concat(fl); R = pd.concat(rho); V = pd.concat(val)
t = F.groupby("study").agg(cells=("dbl", "size"), predicted_doublets=("dbl", "sum"), ambiguous=("ambiguous", "sum"), removed=("dbl", lambda s: int((s | F.loc[s.index, "ambiguous"]).sum())),
                           ambiguous_strict=("ambiguous_strict", "sum")).reindex(ST)
t["pct_removed"] = (100*t.removed/t.cells).round(2); t["pct_removed_strict"] = (100*F.assign(x=F.dbl | F.ambiguous_strict).groupby("study").x.mean().reindex(ST)).round(2)
t["ambient_source"] = [V[V.study == s].source.iloc[0].split(" (")[0] for s in ST]
t["ambient_vs_allcell_spearman_median"] = V.groupby("study").spearman_vs_allcell.median().reindex(ST).round(3)
t.to_csv(C/"summary_cells_by_study.tsv", sep="\t"); print(t.to_string())
ct = F[F.celltype.isin(MAIN)].assign(rm=lambda d: d.dbl | d.ambiguous).groupby(["study", "celltype"]).agg(cells=("rm", "size"), pct_removed=("rm", lambda s: round(100*s.mean(), 2))).reset_index()
ct.to_csv(C/"summary_cells_by_study_celltype.tsv", sep="\t", index=False); print(ct.pivot(index="celltype", columns="study", values="pct_removed").reindex(columns=ST).to_string())
rr = R[R.celltype.isin(MAIN)].groupby(["study", "celltype"])[["rho_min", "rho_max"]].median().round(3).reset_index(); rr.to_csv(C/"summary_rho_by_study_celltype.tsv", sep="\t", index=False)
print(rr.pivot(index="celltype", columns="study", values="rho_min").reindex(columns=ST).to_string()); print(rr.pivot(index="celltype", columns="study", values="rho_max").reindex(columns=ST).to_string())
R.to_csv(C/"rho_all_profiles.tsv", sep="\t", index=False)
# ---- removal by condition (review RA-06) and marker-fraction validation of the proxy (review RA-04) ----
cm = pd.read_csv(P/"results/expanded_8study/pseudobulk/combined_pseudobulk_meta.tsv", sep="\t").drop_duplicates("sample").set_index("sample").injury
F["injury"] = F["sample"].map(cm); bc = F[F.celltype.isin(MAIN) & F.injury.notna()].assign(rm=lambda d: d.dbl | d.ambiguous).groupby(["study", "celltype", "injury"]).agg(cells=("rm", "size"), pct_removed=("rm", lambda s: round(100*s.mean(), 2))).reset_index()
bc.to_csv(C/"summary_cells_by_condition.tsv", sep="\t", index=False); w = bc.pivot_table(index=["study", "celltype"], columns="injury", values="pct_removed"); print("\nremoved %, control vs TBI (largest differences):"); print(w.assign(diff=w.TBI-w.Control).sort_values("diff").iloc[[0, 1, 2, -3, -2, -1]].to_string())
mv = pd.concat([pd.read_csv(C/s/"ambient_marker_fraction_validation.tsv", sep="\t").assign(study=s) for s in ST if ("empty" in V[V.study == s].source.iloc[0] or "sub-floor" in V[V.study == s].source.iloc[0])])
mv.to_csv(C/"marker_fraction_validation.tsv", sep="\t", index=False); print("\nall-cell / independent ambient profile, marker-set fraction ratio (median, min, max) by set:"); print(mv.groupby("marker_set").ratio_allcell_to_ambient.agg(["median", "min", "max"]).round(2).to_string())
