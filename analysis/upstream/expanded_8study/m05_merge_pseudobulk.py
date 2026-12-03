#!/usr/bin/env python3
"""
Expansion M05 — assemble one pseudobulk matrix + stratum-aware metadata across the
baseline and expansion cohorts.

Two structural points:

1. CONTROL REUSE. In GSE269748/GSE271769/GSE277487 there is ONE control group serving
   several TBI arms (three injury models at 24 h; three timepoints). A control profile
   therefore belongs to more than one stratum. We emit one METADATA ROW PER (stratum,
   profile) while the count COLUMN is stored once. edgeR subsets by stratum, so each model
   sees each control exactly once. The price is that strata of the same study are not
   independent of each other, which is why replication is only ever counted across
   studies and across labs.

2. FEATURE SPACE. Gene identifiers are harmonised on MOUSE SYMBOL, which is what the
   baseline vM25 quantification used. Per-sample gene lists in GSE247339 are
   detected-gene-filtered rather than the full reference, so a gene missing from one
   sample truly had zero counts there; outer-join-with-zero is correct, and filterByExpr
   removes genes too sparse to model. We intersect to genes present in the baseline
   feature space where a study is compared to it, but DEG itself is per study, so each
   study keeps its own measurable genes.

Baseline counts are read from the validated stage5 products and are NOT modified.
"""
import os  # GLIA_* path variables (publication export)
import numpy as np, pandas as pd
from pathlib import Path
ROOT = Path(os.environ.get("GLIA_DATA_ROOT", "data")); EXP = ROOT/"expansion"
OUT = EXP/"stage5_pb"; OUT.mkdir(parents=True, exist_ok=True)

LAB = {"GSE101901":"Yang_UCLA","GSE160763":"Godbout_OSU","GSE180862":"Yang_UCLA",
       "GSE290150":"Dietrich_Miami","GSE206940":"Lukens_UVA",
       "GSE269748":"Jha_Pitt","GSE271769":"Ramchandran_MCW","GSE277487":"Ji_Petretto",
       "GSE247339":"Yang_UCLA"}
MODEL = {"GSE101901":"FPI","GSE160763":"FPI_midline","GSE180862":"FPI","GSE290150":"CCI"}
WINDOW = {"6h":"acute","24h":"acute","D1":"acute","D2":"acute",
          "D4":"subacute","7d":"subacute","D7":"subacute",
          "21d":"chronic","D28":"chronic","6mo":"chronic"}

frames, metas = [], []

# ---------------------------------------------------------------- baseline
bc = pd.read_csv(ROOT/"stage5/pseudobulk_counts.tsv.gz", sep="\t", index_col=0)
bm = pd.read_csv(ROOT/"stage5/pseudobulk_meta.tsv", sep="\t")
bm = bm[bm.study != "GSE206940"].copy()          # n=1/group; baseline decision, kept
bm["timepoint"] = bm.timepoint.replace({"24hours":"24h","7days":"7d"})
bm["injury"] = bm.injury.replace({"Sham":"Control"})
bm["lab"] = bm.study.map(LAB)
bm["model_group"] = bm.study.map(MODEL)
bm["assay"] = "scRNA"; bm["sex"] = "unknown"; bm["control_type"] = "sham"
bm.loc[bm.study != "GSE101901", "sex"] = "male"   # sex unrecorded for GSE101901
bm["window"] = bm.timepoint.map(WINDOW)
bm["cohort"] = "baseline"
bc = bc[[c for c in bc.columns if c in set(bm.pseudobulk_id)]]
frames.append(bc); metas.append(bm)
print(f"baseline: {bc.shape[1]} profiles x {bc.shape[0]} genes, "
      f"{bm.study.nunique()} studies")

# ---------------------------------------------------------------- expansion
for S in ["GSE269748","GSE271769","GSE277487","GSE247339"]:
    cf = OUT/f"{S}_pseudobulk_counts.tsv.gz"; mf = OUT/f"{S}_pseudobulk_meta.tsv"
    if not (cf.exists() and mf.exists()):
        print(f"  {S}: not ready, skipped"); continue
    c = pd.read_csv(cf, sep="\t", index_col=0)
    m = pd.read_csv(mf, sep="\t")
    m["lab"] = LAB[S]; m["cohort"] = "expansion"
    # replicate control rows into each TBI stratum of this study
    tstrata = m[m.injury == "TBI"][["model","timepoint"]].drop_duplicates()
    ctrl = m[m.injury == "Control"]
    rows = [m[m.injury == "TBI"].assign(model_group=lambda d: d.model)]
    for _, t in tstrata.iterrows():
        rows.append(ctrl.assign(model_group=t.model, timepoint=t.timepoint))
    m2 = pd.concat(rows, ignore_index=True)
    m2["window"] = m2.timepoint.map(WINDOW)
    frames.append(c); metas.append(m2)
    print(f"  {S}: {c.shape[1]} profiles x {c.shape[0]} genes -> "
          f"{len(m2)} stratum-rows ({len(tstrata)} TBI strata, {len(ctrl)} controls reused)")

# ---------------------------------------------------------------- merge
genes = sorted(set().union(*[set(f.index) for f in frames]))
print(f"\nunion feature space: {len(genes)} symbols")
BIG = pd.concat([f.reindex(genes).fillna(0) for f in frames], axis=1).astype(np.int64)
MET = pd.concat(metas, ignore_index=True)
keep = [c for c in ["pseudobulk_id","sample","celltype","n_cells","study","lab","cohort",
                    "injury","model_group","tissue","timepoint","window","sex","assay",
                    "control_type"] if c in MET.columns]
MET = MET[keep]
MET = MET[MET.pseudobulk_id.isin(BIG.columns)]
BIG = BIG.loc[:, ~BIG.columns.duplicated()]

BIG.to_csv(OUT/"combined_pseudobulk_counts.tsv.gz", sep="\t")
MET.to_csv(OUT/"combined_pseudobulk_meta.tsv", sep="\t", index=False)
print(f"\ncombined: {BIG.shape[1]} unique profiles x {BIG.shape[0]} genes | "
      f"{len(MET)} stratum-rows")
MET["stratum"] = MET.study + "|" + MET.model_group.astype(str) + "|" + MET.timepoint.astype(str)
print("\n=== strata with >=2 samples in BOTH groups, by celltype availability ===")
g = (MET.groupby(["stratum","celltype","injury"]).size().unstack(fill_value=0)
       .reset_index())
if "Control" in g.columns and "TBI" in g.columns:
    ok = g[(g.Control >= 2) & (g.TBI >= 2)]
    print(f"testable stratum x celltype models: {len(ok)}")
    print(ok.groupby("stratum").size().rename("n_celltypes").to_string())
print(f"\n=== profiles per study ===")
print(MET.drop_duplicates("pseudobulk_id").groupby(["cohort","study"])
        .agg(profiles=("pseudobulk_id","size"), celltypes=("celltype","nunique"),
             samples=("sample","nunique")).to_string())
