#!/usr/bin/env python3
"""discovery_s4 / assay / 03 (plan stage4b C2): phase 1 writes per-preparation microglia pseudobulk inputs for common_score.R;
phase 2 (after scoring) computes per preparation: injury effect (MCAO − sham, 2 v 2 mice); interaction cells − nuclei
(difference of injury effects, SE = sqrt(se1^2 + se2^2), df = min); and the sham-only preparation difference (technical).
Usage: 03_assay_contrasts.py write|contrast"""
import os  # GLIA_* path variables (publication export)
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "analysis/discovery_s4"))
from common import P, two_group, ci
W = Path(os.path.join(os.environ.get("GLIA_DATA_ROOT", "data"), "discovery_s4/assay/x")); OUT = Path(P) / "results/discovery_s4/assay"
PREPS = ["LiveCells", "LiveNuclei", "FixedNuclei"]
if sys.argv[1] == "write":
    for feat in ["inex", "exon"]:
        X = pd.read_csv(W / f"pb_mg_{feat}.tsv.gz", sep="\t", index_col=0)
        for prep in PREPS:
            cols = [c for c in X.columns if c.startswith(prep + "|")]
            X[cols].to_csv(W / f"{feat}_{prep}_counts.tsv.gz", sep="\t")
            pd.DataFrame({"sample": cols, "group": [c.split("|")[1] for c in cols], "is_ctrl": [c.split("|")[1] == "Sham" for c in cols]}).to_csv(W / f"{feat}_{prep}_samples.tsv", sep="\t", index=False)
    sys.exit(0)
rows = []
for feat in ["inex", "exon"]:
    eff = {}
    for prep in PREPS:
        s = pd.read_csv(W / f"{feat}_{prep}_scores.tsv", sep="\t")
        for pg, d in s.groupby("programme"):
            e = two_group(d[d.group == "MCAO"].score, d[d.group == "Sham"].score); eff[(prep, pg)] = e; lo, hi = ci(*e)
            rows.append(dict(counting=feat, contrast=f"injury_effect_{prep}", programme=pg, est=e[0], se=e[1], df=e[2], lo=lo, hi=hi, n_genes=int(d.n_genes.iloc[0])))
    for nuc in ["LiveNuclei", "FixedNuclei"]:
        for pg in set(p for (_, p) in eff):
            if ("LiveCells", pg) not in eff or (nuc, pg) not in eff: continue
            a, b = eff[("LiveCells", pg)], eff[(nuc, pg)]
            if not (np.isfinite(a[1]) and np.isfinite(b[1])): continue
            e = (a[0] - b[0], np.sqrt(a[1]**2 + b[1]**2), min(a[2], b[2])); lo, hi = ci(*e)
            rows.append(dict(counting=feat, contrast=f"interaction_LiveCells_minus_{nuc}", programme=pg, est=e[0], se=e[1], df=e[2], lo=lo, hi=hi, n_genes=np.nan))
R = pd.DataFrame(rows); R.to_csv(OUT / "dostalova_assay_contrasts.tsv", sep="\t", index=False)
pd.set_option("display.width", 200)
print(R[R.programme.isin(["homeo_microglia", "dam_lipid", "nfkb_cytokine", "ifn_type1", "mhc2_antigen", "dissociation_ieg"])].round(2).sort_values(["counting", "programme", "contrast"]).to_string(index=False))
