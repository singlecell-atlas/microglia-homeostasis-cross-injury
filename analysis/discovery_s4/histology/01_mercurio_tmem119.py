#!/usr/bin/env python3
"""discovery_s4 / histology / 01 (Addendum PT1 §4): Mercurio et al. 2022 Front Cell Neurosci (Figshare 16952875), mouse
CCI 4 d / 7 d vs sham. (a) Western blot TMEM119/loading, per animal (Fig 2B; n = 4 v 4; tissue level, abundance-
confounded): two-group log ratio. (b) Per-cell TMEM119 immunofluorescence within Iba1 cells by distance from the contusion
edge (Fig 3C 4 d, 3D 7 d) and by morphology (Fig 4B/4C): values are not attributed to animals -> DESCRIPTIVE ONLY
(median per group and median log2 ratio; no inferential statistics). Usage: 01_mercurio_tmem119.py <dir with xlsx>"""
import os  # GLIA_* path variables (publication export)
import sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "analysis/discovery_s4"))
from common import P, two_group, ci
D = sys.argv[1]; OUT = f"{P}/results/discovery_s4/stage4d"; rows = []
x = pd.read_excel(f"{D}/Fig2B.xlsx", header=None)
for j, reg in [(0, "cortex"), (3, "hippocampus"), (6, "striatum")]:
    s = pd.to_numeric(x.iloc[2:, j], errors="coerce").dropna(); t = pd.to_numeric(x.iloc[2:, j + 1], errors="coerce").dropna()
    e = two_group(np.log2(t), np.log2(s)); lo, hi = ci(*e)
    rows.append(dict(source="Fig2B western blot (per animal)", measure_class="tissue level", time="4d", region=reg, est_log2_TBI_vs_sham=e[0], lo=lo, hi=hi, n_tbi=len(t), n_sham=len(s), inference="two-group t on animals"))
for fig, tp in [("Fig3C", "4d"), ("Fig3D", "7d")]:
    x = pd.read_excel(f"{D}/{fig}.xlsx", header=None)
    for j, reg in [(0, "contusion edge"), (3, "intermediate (~350 um)"), (6, "distance (~700 um)")]:
        s = pd.to_numeric(x.iloc[4:, j], errors="coerce").dropna(); t = pd.to_numeric(x.iloc[4:, j + 1], errors="coerce").dropna()
        rows.append(dict(source=f"{fig} per-cell TMEM119 IF in Iba1 cells", measure_class="per-cell protein", time=tp, region=reg,
                         est_log2_TBI_vs_sham=np.log2(t.median() / s.median()), lo=np.nan, hi=np.nan, n_tbi=len(t), n_sham=len(s), inference="descriptive (cells not attributed to animals)",
                         median_tbi=t.median(), median_sham=s.median(), frac_tbi_below_sham_q10=float((t < s.quantile(.1)).mean())))
for fig, tp in [("Fig4B", "4d"), ("Fig4C", "7d")]:
    x = pd.read_excel(f"{D}/{fig}.xlsx", header=None)
    for j, m in enumerate(["sham ramified", "sham hypertrophic", "sham ameboid", "TBI ramified", "TBI hypertrophic", "TBI ameboid"]):
        v = pd.to_numeric(x.iloc[2:, j], errors="coerce").dropna()
        rows.append(dict(source=f"{fig} per-cell TMEM119 IF by morphology", measure_class="per-cell protein by state", time=tp, region=m, est_log2_TBI_vs_sham=np.nan, lo=np.nan, hi=np.nan,
                         n_tbi=len(v), n_sham=np.nan, inference="descriptive", median_tbi=v.median()))
T = pd.DataFrame(rows); T.to_csv(f"{OUT}/histology_mercurio_tmem119.tsv", sep="\t", index=False, float_format="%.3f")
pd.set_option("display.width", 250); print(T.round(2).to_string(index=False))
