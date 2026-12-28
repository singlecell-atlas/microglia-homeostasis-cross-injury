#!/usr/bin/env python3
"""Supplementary Figure 11. Dataset identification, assessment and retention, from the committed search records only.
Sources: results/discovery_s6/s6_E1_dataset_flow.tsv (counts read from docs/analysis_plans/dataset_search_log.md, the Phase 1 and
Stage 4 inventories and Table S1); docs/analysis_plans/public_dataset_inventory.tsv (proposed role per assessed row).
Counts not documented in the records (de-duplication across queries, overlap between inventories, exact number of full records
read) are shown as recorded ("overlapping", "about", "not recorded"); none is estimated."""
import os  # GLIA_* path variables (publication export)
import sys; sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "figures"))
from fcommon import *
start()
E = pd.read_csv(RES / "discovery_s6/s6_E1_dataset_flow.tsv", sep="\t"); n = dict(zip(E.stage, E.n))
inv = pd.read_csv(P / "docs/analysis_plans/public_dataset_inventory.tsv", sep="\t")
role = inv.proposed_role.astype(str).str.lower()
grp = pd.Series(np.select([role.str.startswith("existing"), role.str.contains("discovery|replication|comparator|validation \\(wt\\)") & ~role.str.startswith("descriptive"),
                           role.str.startswith("orthogonal"), role.str.startswith("descriptive"), role.str.startswith("not eligible")],
                          ["already in project", "eligible for animal-level single-cell contrasts", "orthogonal (sorted, bulk, spatial, protein, perturbation)",
                           "descriptive only (n = 1 per group or pooled)", "not eligible (no control, n = 1, not independent)"], "other / human / not classified"))
G = grp.value_counts()
s4 = E[E.stage.str.startswith("Stage 4 inventory")]
fig = plt.figure(figsize=(W2, 175 * 0.93 * MM)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 1); ax.set_ylim(0.07, 1); ax.axis("off")
def box(x, y, w, h, txt, fc="#F2F2F2"):
    ax.add_patch(plt.Rectangle((x, y), w, h, fc=fc, ec="#555555", lw=0.6)); ax.text(x + w / 2, y + h / 2, txt, ha="center", va="center", fontsize=7)
def arrow(x0, y0, x1, y1): ax.annotate("", (x1, y1), (x0, y0), arrowprops=dict(arrowstyle="-|>", lw=0.6, color="#555555"))
import textwrap
k1 = [k for k in n if k.startswith("identified")][0]; k2 = [k for k in n if k.startswith("after title")][0]; k3 = [k for k in n if k.startswith("series and sample")][0]
# layout only: line breaks re-wrapped for 7-pt text; wording and counts unchanged
LX, LW, RX, RW, XC = 0.025, 0.48, 0.545, 0.44, 0.265
box(LX, 0.89, LW, 0.08, f"Identified: {int(n[k1]):,} GEO DataSets hits from 9 queries\n(overlapping; not de-duplicated in the record)\n+ ENA, BioStudies, CELLxGENE, Single Cell Portal, PRIDE")
box(LX, 0.77, LW, 0.06, f"Brain-relevant after title/summary screen: {int(n[k2])}\n(overlapping across queries)"); arrow(XC, 0.89, XC, 0.83)
box(LX, 0.65, LW, 0.06, f"Series and sample records read in full:\n{n[k3]}"); arrow(XC, 0.77, XC, 0.71)
box(LX, 0.49, LW, 0.10, f"Phase 1 inventory: {int(n['Phase 1 inventory rows (assessed for eligibility)'])} rows assessed\n(screening rules: injured + uninjured control,\n≥ 2 independent units per group; sorted designs\northogonal; labs clustered)"); arrow(XC, 0.65, XC, 0.59)
box(RX, 0.60, RW, 0.37, "Phase 1 assessment (proposed role)\n\n" + "\n".join(textwrap.fill(f"{v}  {k}", 64) for k, v in G.items()), fc="#FFFFFF")
arrow(LX + LW, 0.54, RX, 0.64)
items = [f"{r.stage.split(' ')[3].replace('.tsv', '').replace('stage4d_inventory_', '4d ').replace('stage4_inventory_', '').replace('stage4d_', '4d ').replace('_', ' ')} {int(r.n)}" for r in s4.itertuples()]
box(LX, 0.30, LW, 0.13, "Stage 4 targeted inventories\n(rows; overlap with Phase 1 not recorded)\n" + ", ".join(items[:3]) + ",\n" + ", ".join(items[3:6]) + ",\n" + ", ".join(items[6:8]) + ",\n" + ", ".join(items[8:]), fc="#FFFFFF")
box(LX, 0.11, LW, 0.13, f"Retained and analyzed: {int(n['retained and analyzed (Table S1)'])} datasets\nfrom {int(n['independent data-producing groups among retained'])} independent data-producing groups (Table S1)\n4 TBI + 5 ischemia + 1 stab wound\n+ 2 corroboration (cell state);\n25 orthogonal, temporal, spatial, protein,\nperturbation, human")
arrow(XC, 0.49, XC, 0.43); arrow(XC, 0.30, XC, 0.24)
box(RX, 0.11, RW, 0.32, "Laboratories, not datasets, are the units\nof independence: multiple datasets from one\ngroup (Table S1 independence groups) are\nnever counted as independent replication.\n\nDependent contrasts within a laboratory\n(e.g. CCI and CCI + hemorrhagic shock vs\none control set; pooled time points vs one\nsham) form one contrast per laboratory\n(Table S15).", fc="#FFFFFF")
save(fig, "FigS11", {"a": E, "b_phase1_roles": G.rename_axis("assessment").reset_index(name="n")})
