#!/usr/bin/env python3
"""discovery_s6 / 04 (D90 plan D2, D3, E1, E2): reporting tables derived only from committed records and result files.
D2 assay boundary (whole-cell vs nuclear): Table S1 metadata (as submitted), family-C detection/UMI (s6_E3), B1 cell counts,
   canonical within-stratum estimates. Descriptive; no mechanism test.
D3 dependency: units, injured groups and time points per laboratory from the canonical per-cell tables (unit definitions of
   02_cellstate / 04_validation_capture), shared controls, independence groups from Table S1.
E1 dataset-selection flow: counts read from docs/analysis_plans/dataset_search_log.md (query table), the inventories and Table S1;
   counts the records do not document are written as 'not recorded'.
E2 prespecification status: first git commit time of each plan file and of its first result file.
Outputs: results/discovery_s6/s6_D2_*.tsv, s6_D3_*.tsv, s6_E1_*.tsv, s6_E2_*.tsv"""
import os  # GLIA_* path variables (publication export)
import importlib.util, re, subprocess, sys
import numpy as np, pandas as pd
P = os.environ.get("GLIA_REPO_ROOT", "."); OUT = f"{P}/results/discovery_s6"; DOC = f"{P}/docs/discovery"
spec = importlib.util.spec_from_file_location("s602", f"{P}/analysis/discovery_s6/02_cellstate_sensitivity.py"); s6 = importlib.util.module_from_spec(spec); spec.loader.exec_module(s6)
S1 = pd.read_excel(f"{P}/manuscript/glia_v1/archive_submitted_GLIA-26-00670/Tables_S1-S12.xlsx", sheet_name="Table S1", header=5)


def git_first(path):
    r = subprocess.run(["git", "-C", P, "log", "--diff-filter=A", "--follow", "--format=%h %cI", "--", path], capture_output=True, text=True).stdout.strip().splitlines()
    return r[-1] if r else "not committed"


def main():
    # ---------------- D2
    e3 = pd.read_csv(f"{OUT}/s6_E3_sd_scale_and_detection.tsv", sep="\t").set_index("lab")
    b1 = pd.read_csv(f"{OUT}/s6_B1_cells_per_animal_stratum.tsv", sep="\t")
    cat_ = pd.read_csv(f"{OUT}/s6_lab_effects.tsv", sep="\t"); w = cat_[(cat_.spec.str.startswith("primary")) & (cat_.quantity == "within")].set_index("lab")
    rows = []
    for lab, (cat, S) in s6.ALL.items():
        m = S1[S1.accession == S].iloc[0]; b = b1[b1.lab == lab]
        rows.append(dict(lab=lab, category=cat, accession=S, assay=m.technology, model=m.model, region=m.region, time=m.time, n_injured=int((b.injured).sum()), n_control=int((~b.injured).sum()),
                         microglia_per_unit_median=float(b.n_cells.median()), median_umi_ctrl=e3.loc[lab, "median_umi_ctrl"], median_genes_ctrl=e3.loc[lab, "median_genes_ctrl"],
                         det_ctrl_P2ry12=e3.loc[lab, "det_ctrl_P2ry12"], det_ctrl_Tmem119=e3.loc[lab, "det_ctrl_Tmem119"], det_ctrl_Sall1=e3.loc[lab, "det_ctrl_Sall1"],
                         det_ctrl_Gpr34=e3.loc[lab, "det_ctrl_Gpr34"], det_ctrl_Siglech=e3.loc[lab, "det_ctrl_Siglech"], det_ctrl_mean10=float(np.nanmean([e3.loc[lab, c] for c in e3.columns if c.startswith("det_ctrl_")])),
                         within_est=w.loc[lab, "est"], within_lo=w.loc[lab, "lo"], within_hi=w.loc[lab, "hi"]))
    D2 = pd.DataFrame(rows); D2["nuclear"] = D2.assay.str.contains("snRNA") & ~D2.assay.str.contains(r"scRNA \+")
    D2.to_csv(f"{OUT}/s6_D2_assay_boundary.tsv", sep="\t", index=False, float_format="%.4g")
    # ---------------- D3 dependency
    drow = []
    for lab, (cat, S) in s6.ALL.items():
        _, d = s6.load(lab)
        u = d.groupby("unit").agg(injured=("injured", "first"), group=("group", "first"), timepoint=("timepoint", "first"), samples=("sample", "nunique"))
        inj = u[u.injured]; ctl = u[~u.injured]; m = S1[S1.accession == S].iloc[0]
        drow.append(dict(lab=lab, category=cat, accession=S, independence_group=m.independence_group, unit_type=m.unit, n_injured_units=len(inj), n_control_units=len(ctl),
                         injured_groups="; ".join(sorted(inj.group.unique())), injured_timepoints="; ".join(sorted(inj.timepoint.astype(str).unique())),
                         control_groups="; ".join(sorted(ctl.group.unique())), samples_per_unit_max=int(u.samples.max()),
                         shared_control_note=("several injured groups or time points pooled against one control set (one contrast per laboratory)" if (inj.group.nunique() > 1 or inj.timepoint.nunique() > 1) else "one injured group vs its controls")))
    D3 = pd.DataFrame(drow)
    ig = S1.groupby("independence_group").accession.apply(lambda x: "; ".join(x)).rename("datasets_in_group")
    D3 = D3.join(ig, on="independence_group"); D3.to_csv(f"{OUT}/s6_D3_dependency.tsv", sep="\t", index=False)
    G = S1.groupby("independence_group").agg(n_datasets=("accession", "size"), datasets=("accession", lambda x: "; ".join(x)), labs=("producing_lab", lambda x: "; ".join(sorted(set(map(str, x))))))
    G[G.n_datasets > 1].to_csv(f"{OUT}/s6_D3_multi_dataset_groups.tsv", sep="\t")
    # ---------------- E1 flow
    log = open(f"{DOC}/dataset_search_log.md").read()
    q = re.findall(r"^\| (\w+) \| `.*?` \| (\d+) \| (\d+)", log, re.M)
    inv = pd.read_csv(f"{DOC}/public_dataset_inventory.tsv", sep="\t")
    erow = [dict(stage="identified: GEO DataSets query hits (9 queries; overlapping, not de-duplicated in the record)", n=sum(int(h) for _, h, _ in q), source="dataset_search_log.md §1.1"),
            dict(stage="after title/summary keyword screen (overlapping across queries)", n=sum(int(b) for _, _, b in q), source="dataset_search_log.md §1.1"),
            dict(stage="series and sample records read in full", n="about 175 (approximate in the record)", source="dataset_search_log.md §1.1"),
            dict(stage="Phase 1 inventory rows (assessed for eligibility)", n=len(inv), source="public_dataset_inventory.tsv")]
    for c, g in inv.groupby("category"): erow.append(dict(stage=f"  inventory category {c}", n=len(g), source="public_dataset_inventory.tsv"))
    for f in ["stage4_inventory_human.tsv", "stage4_inventory_paired_assay.tsv", "stage4_inventory_perturbation.tsv", "stage4_inventory_proteomics.tsv", "stage4_inventory_spatial.tsv",
              "stage4d_inventory_proteomics.tsv", "stage4d_inventory_turnover_translatome.tsv", "stage4d_spatial.tsv", "stage4d_human.tsv", "stage4d_histology.tsv", "stage4d_temporal.tsv"]:
        t = pd.read_csv(f"{DOC}/{f}", sep="\t"); erow.append(dict(stage=f"Stage 4 inventory {f} (rows; overlap with Phase 1 not recorded)", n=len(t), source=f))
    erow.append(dict(stage="retained and analyzed (Table S1)", n=len(S1), source="Table S1"))
    for r_, g in S1.groupby("role"): erow.append(dict(stage=f"  retained, role: {r_}", n=len(g), source="Table S1"))
    erow.append(dict(stage="independent data-producing groups among retained", n=S1.independence_group.nunique(), source="Table S1"))
    E1 = pd.DataFrame(erow); E1.to_csv(f"{OUT}/s6_E1_dataset_flow.tsv", sep="\t", index=False)
    ex = inv.assign(reason=inv.eligibility_reason.astype(str).str.split(r"[;(]").str[0].str.strip()).groupby(["category", "reason"]).size().rename("n").reset_index()
    ex.to_csv(f"{OUT}/s6_E1_inventory_eligibility_reasons.tsv", sep="\t", index=False)
    # ---------------- E2 prespecification status
    plans = [("Original TBI analysis (gene-level replication)", "none (original TBI analysis was not preregistered)", None, "designed before results; not preregistered"),
             ("Stage 2 programs (TBI)", "docs/analysis_plans/stage2_analysis_plan.md", "results/discovery_s2_programs/REPORT.md", None),
             ("Stage 3 ischemia comparators (cross-injury)", "docs/analysis_plans/stage3_analysis_plan.md", "results/discovery_s3_comparators/REPORT.md", None),
             ("Stage 4a cell-state decomposition", "docs/analysis_plans/stage4a_analysis_plan.md", "results/discovery_s4/REPORT.md", None),
             ("Stage 4b", "docs/analysis_plans/stage4b_analysis_plan.md", None, None),
             ("Stage 4d validation, translatome, proteomics, spatial, human", "docs/analysis_plans/stage4d_analysis_plan.md", "results/discovery_s4/REPORT.md", None),
             ("Stage 4d addendum translatome", "docs/analysis_plans/stage4d_addendum_translatome.md", None, None),
             ("Stage 4d addendum proteomics", "docs/analysis_plans/stage4d_addendum_proteomics.md", None, None),
             ("Stage 4d addendum protein/time/human", "docs/analysis_plans/stage4d_addendum_protein_time_human.md", None, None),
             ("Decomposition bootstrap (GLIA review response)", "none (script header states not prespecified)", "analysis/glia_sensitivity/01_decomposition_bootstrap.py", "post hoc"),
             ("Sort-purity adjustment", "none (script header: EXPLORATORY, not in the stage4d plan)", "analysis/discovery_s4/proteomics/06_tp_purity.py", "post hoc"),
             ("Stage 6 post-review sensitivity (this revision)", "docs/analysis_plans/stage6_post_review_analysis_plan.md", "analysis/discovery_s6/02_cellstate_sensitivity.py", "post-review; effect direction known")]
    prow = []
    for name, plan, res, cls in plans:
        pc = git_first(plan) if plan.startswith("docs/") else "—"; rc = git_first(res) if res else "—"
        prow.append(dict(analysis=name, plan_file=plan, plan_first_commit=pc, first_result_commit=rc, first_result_source=(res or "—") + (" (results/ is git-ignored; first commit of the stage REPORT.md or producing script used)" if res else ""),
                         external_registration="none", classification=cls or (("plan and first result in the same commit: order not verifiable from git" if pc.split()[0] == rc.split()[0] else
                                                ("plan committed before the first committed result" if rc != "—" and pc.split()[1] < rc.split()[1] else "plan commit time only; result commit not comparable")) + "; not externally registered")))
    E2 = pd.DataFrame(prow); E2.to_csv(f"{OUT}/s6_E2_prespecification_status.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 70)
    print(D2[["lab", "assay", "region", "time", "n_injured", "n_control", "median_umi_ctrl", "det_ctrl_P2ry12", "det_ctrl_mean10", "within_est"]].round(2).to_string())
    print(D3[["lab", "injured_groups", "injured_timepoints", "n_injured_units", "n_control_units", "shared_control_note"]].to_string())
    print(G[G.n_datasets > 1].to_string()); print(E1.to_string()); print(E2[["analysis", "plan_first_commit", "first_result_commit", "classification"]].to_string())


if __name__ == "__main__":
    main()
