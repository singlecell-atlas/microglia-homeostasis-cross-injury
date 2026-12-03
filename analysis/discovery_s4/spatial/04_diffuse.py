#!/usr/bin/env python3
"""discovery_s4 / spatial / 04 (plan S6, diffuse injury): GSE319409 closed-skull impact 7 d, vehicle arms (TBI-Veh vs Sham-Veh),
whole-section per-animal mean spot scores (sham-spot SD units; no lesion, no gradient). 4-AP arms reported separately."""
import os  # GLIA_* path variables (publication export)
import sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "analysis/discovery_s4"))
from common import P, two_group, ci
SP = pd.read_csv(f"{P}/results/discovery_s4/spatial/GSE319409_exp1_spots.tsv.gz", sep="\t")
Q = ["homeo_microglia", "dam_lipid", "nfkb_cytokine", "ifn_type1", "mhc2_antigen", "complement", "reactive_astro_pan", "homeo_astrocyte", "proliferation"] + [c for c in SP.columns if c.startswith("ab_")]
rows = []
for arm in ["Veh", "4AP"]:
    m = SP[SP.treat == arm].groupby(["gsm", "injury"])[Q].mean().reset_index()
    for q in Q:
        e = two_group(m[m.injury == "TBI"][q], m[m.injury == "Sham"][q]); lo, hi = ci(*e)
        rows.append(dict(arm=arm, quantity=q, est=e[0], lo=lo, hi=hi, df=e[2], n_tbi=int((m.injury == "TBI").sum()), n_sham=int((m.injury == "Sham").sum())))
R = pd.DataFrame(rows); R.to_csv(f"{P}/results/discovery_s4/spatial/GSE319409_whole_section.tsv", sep="\t", index=False)
print(R[R.quantity.isin(Q[:9] + ["ab_Microglia", "ab_Astrocyte"])].round(3).to_string(index=False))
