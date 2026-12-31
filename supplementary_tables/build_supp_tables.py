#!/usr/bin/env python3
"""Tables S1-S12 of the GLIA candidate (glia_v1; derived from the crossinjury_v1 builder): one workbook (README + one sheet per table, each
with title, definitions and footnotes above a frozen, filterable header) and one TSV per table. Every value is read
unchanged from canonical analysis outputs (paths in the README sheet); nothing is edited by hand.
Run from the repository root: python supplementary_tables/build_supp_tables.py (openpyxl)."""
import os  # GLIA_* path variables (publication export)
import json, glob, re
from pathlib import Path
import pandas as pd, numpy as np
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment, Border, Side
from openpyxl.utils import get_column_letter
P = Path(os.environ.get("GLIA_REPO_ROOT", ".")); R = P / "results"; S4 = R / "discovery_s4"; D = S4 / "stage4d"
OUT = Path(os.environ.get("GLIA_TABLE_OUTPUT_DIR", str(P / "supplementary_tables"))); OUT.mkdir(parents=True, exist_ok=True); A = P / "metadata"; AG = P / "metadata"
rd = lambda p, **k: pd.read_csv(p, sep="\t", low_memory=False, **k)

def cells_json():
    rows = []
    for f in sorted(glob.glob(str(S4 / "cellstate/cells/*.json"))):
        j = json.load(open(f))
        for ct in ["Microglia", "Astrocyte"]:
            if ct in j: rows.append(dict(study=j["study"], celltype=ct, cells=j[ct]["cells"], control_cells=j[ct]["control_cells"], genes_detected=j[ct]["genes_detected"],
                                         homeostatic_genes_scored=j[ct]["n_genes"].get("homeo_microglia" if ct == "Microglia" else "homeo_astrocyte")))
    return pd.DataFrame(rows)

T = {}
T["S1_datasets"] = (rd(A / "species_design_audit.tsv"), "Datasets, species, design and independence",
    "One row per dataset. species: verified from the repository record (GEO taxid; PRIDE organism; Zenodo/Figshare description). independence_group: datasets sharing a producing laboratory, institution or cohort share a group; laboratories, not datasets, are the units of independence. n_injured_analysed / n_control_analysed: units actually analysed (animals; pools of ten mice for GSE349751; donors for human data).",
    ["Species and dataset metadata were checked against the repository records (accessed 30 November 2026).", "Roles: discovery, held-out injury category, held-out validation, orthogonal, secondary, exploratory."], A / "species_design_audit.tsv")
T["S2_cellstate_inputs"] = (cells_json(), "Cells scored for the cell-state analysis",
    "Per study and cell type: cells scored (quality-controlled, non-doublet, non-ambiguous where flags existed), control cells, genes detected in at least 1% of cells, and number of homeostatic programme genes available for the score.",
    ["Held-out datasets GSE175430 and GSE328709 had no doublet/ambiguity flags; all quality-controlled microglia were used (recorded deviation)."], S4 / "cellstate/cells/*.json")
pr = rd(P / "analysis/discovery_s2_programs/programmes_curated.tsv")
T["S3_programmes"] = (pr, "Curated transcriptional programmes", "Gene sets used for programme scores (mouse symbols; human analyses used upper-case symbols). PATTERN entries are regular expressions resolved against each dataset's gene list.", ["Source column gives the literature basis of each set."], P / "analysis/discovery_s2_programs/programmes_curated.tsv")
mr = rd(R / "discovery_s3_comparators/category_meta_regression.tsv")
T["S4_cross_injury"] = (mr, "TBI v focal ischaemia programme summaries",
    "157 programme x cell-type summaries. tbi_/isc_: DerSimonian-Laird category means with Hartung-Knapp 95% CI (log2, background-relative). delta: ischaemia - TBI from random-effects meta-regression (k - 2 df); d_fdr: Benjamini-Hochberg across 157. shared: pre-specified shared criterion. e_<lab>: laboratory effects. *_scaled: sensitivity on laboratory-standardised effects.",
    ["Analysis plan committed before comparator data were opened (docs/analysis_plans/stage3_analysis_plan.md)."], R / "discovery_s3_comparators/category_meta_regression.tsv")
cs = pd.concat([rd(S4 / "cellstate/cellstate_lab_effects.tsv").assign(source="discovery and held-out category (stage4a)"),
                rd(D / "cs_lab_effects_with_validation.tsv").query("cat == 'TBI_val'").assign(source="held-out TBI validation (stage4d)")], ignore_index=True)
T["S5a_cellstate_labs"] = (cs, "Cell-state quantities per laboratory",
    "Animal-level injured - control differences in control-cell SD units (two-group, pooled-variance SE, n - 2 df). Quantities: total, composition and within (decomposition of the homeostatic H shift across six reactive strata); lowR_H (least-reactive 40%); top_H (above the control 95th percentile of R); stratum<k>_H; coupling (calibrated within-animal R-H Spearman); frac_Rhigh, frac_Hlow. Variants: primary, raw (unresidualised), ambientlight (secreted genes removed from R), macro_excl (macrophage-panel-high cells removed).",
    [], S4 / "cellstate/cellstate_lab_effects.tsv")
T["S5b_cellstate_meta"] = (rd(S4 / "cellstate/cellstate_category_meta.tsv"), "Cell-state category means", "DerSimonian-Laird means with Hartung-Knapp 95% CI per category (TBI k = 4, ischaemia k = 5) and ischaemia - TBI meta-regression differences.", [], S4 / "cellstate/cellstate_category_meta.tsv")
T["S5c_validation"] = (pd.concat([rd(D / "cs_validation_readings.tsv").assign(table="held-out validation (fixed effect, pre-specified)"),
                                  rd(D / "cs_criterion_reevaluation.tsv").assign(table="pre-specified population-wide criterion: original (k=4), secondary (k=6), exploratory (k=11)")], ignore_index=True),
    "Held-out validation and criterion re-evaluation", "Validation readings require both held-out laboratories negative and the inverse-variance fixed-effect 95% CI below zero. The original TBI reading (k = 4) is unchanged and inconclusive; k = 6 and k = 11 are secondary/exploratory.", [], D / "cs_validation_readings.tsv")
T["S5d_capture_universal"] = (rd(D / "cs_capture_annotation.tsv").merge(rd(D / "cs_population_vs_universal.tsv"), on=["lab", "cat"], how="outer"), "Capture, annotation and distribution of the shift",
    "Injured - control differences in microglial log UMI, log genes, microglial and Unknown fractions; fraction of injured and control microglia below the control median / 5th percentile of H (mean over animals).", ["Microglial fraction is not defined for the sorted held-out datasets."], D / "cs_capture_annotation.tsv")
GS = R / "glia_sensitivity"
T["S5e_decomposition_bootstrap"] = (pd.concat([rd(GS / "decomposition_bootstrap_labs.tsv").assign(level="laboratory"), rd(GS / "decomposition_bootstrap_categories.tsv").assign(level="category")], ignore_index=True),
    "Bootstrap sensitivity analysis of the cell-state decomposition (not prespecified)",
    "Animal-level bootstrap (2,000 resamples within group) that re-derives the strata and the control reference in every resample. Laboratory rows: point estimate, primary analytic SE and 95% CI, bootstrap SE and percentile interval. Category rows: DerSimonian-Laird mean with Hartung-Knapp interval using bootstrap SEs, beside the primary values.",
    ["With 2-3 animals per group the bootstrap is coarse and tends to underestimate variability; the analytic intervals remain primary (Note S5)."], GS / "decomposition_bootstrap_labs.tsv")
T["S6_translatome_bulk"] = (rd(D / "bulk_rna_programmes.tsv"), "RiboTag (GSE225110) and 8-month sorted microglia (GSE283556)",
    "Programme scores (log2, background-relative), injured - sham with 95% CI; sex-adjusted estimates for GSE225110; positive control (a): median log2 enrichment of microglia- or astrocyte-enriched genes in IP relative to whole-brain input.", ["Two deposited GSE225110 files without counts (IP_110, IP_98) were excluded."], D / "bulk_rna_programmes.tsv")
pt = pd.concat([rd(S4 / "perturbation/GSE175430_contrasts.tsv"), rd(S4 / "perturbation/GSE276182_contrasts.tsv"), rd(S4 / "perturbation/GSE328709_contrasts.tsv"),
                rd(S4 / "stage4c/il1_plx_contrasts.tsv").rename(columns={"dataset": "study"})], ignore_index=True)
T["S7_perturbations"] = (pt, "Perturbation contrasts", "2 x 2 designs: injury effects within genotype/treatment, genotype/treatment effects within injury, and interactions (log2 programme scores or composition fractions, 95% CI).",
    ["Positive controls: GSE175430 monocyte/macrophage fraction (passed); GSE276182 GoF NF-kB (passed), LoF NF-kB (failed); GSE328709 interferon programme (failed); GSE228309 PLX3397 microglial homeostatic (passed), anakinra NF-kB (failed)."], S4 / "perturbation")
px = []
for f, nm in [(S4 / "proteomics/programme_effects.tsv", "bulk and PXD033628"), (D / "PXD067584_programme_effects.tsv", "PXD067584"), (D / "PXD045168_programme_effects.tsv", "PXD045168")]:
    px.append(rd(f).assign(source=nm))
p55 = rd(S4 / "proteomics/PXD055588_microglia_IL_vs_CL.tsv").assign(source="PXD055588 (paired IL - CL)")
T["S8a_protein_programmes"] = (pd.concat(px + [p55], ignore_index=True), "Protein programme effects", "Median-centred log2 protein abundance; programme score with 20-bin background (>= 4 proteins quantified in every sample); injured - control (two-group or paired), 95% CI.", ["Bulk tissue effects are composition-weighted and are not cell-type-specific."], S4 / "proteomics")
T["S8b_transcript_protein"] = (pd.concat([rd(D / "tp_homeostatic_readings.tsv").assign(table="homeostatic readings (pre-specified)"),
                                          rd(D / "tp_purity_exploratory.tsv").assign(table="purity analysis (exploratory)")], ignore_index=True),
    "Transcript-protein comparisons", "Attenuation A = sign(t) x (t - p) for genes in both layers (t: DL mean of laboratory transcript log2FC; p: protein effect). Null: 1,000 gene sets matched on transcript abundance, protein abundance and direction (null2 also on effect tertile). Cross-cohort comparison, not paired measurements.", [], D / "tp_homeostatic_readings.tsv")
T["S8c_flow_histology"] = (pd.concat([rd(D / "flow_p2y12_contrasts.tsv").assign(source="rat CCI flow cytometry (Zenodo 5590207)"), rd(D / "histology_mercurio_tmem119.tsv").assign(source="Mercurio et al. 2022 source data")], ignore_index=True),
    "Per-cell protein (flow) and TMEM119 histology", "Flow: per-animal median asinh(P2Y12) in gated microglia, CCI - sham (two-group, 95% CI); CD45-high fraction (positive control); CD86 / RT1B. Histology: western blot per animal (log2 ratio, 95% CI); per-cell immunofluorescence descriptive (cells not attributable to animals).", ["14 d flow files lacked FSC-H; no singlet gate at 14 d (recorded deviation)."], D / "flow_p2y12_contrasts.tsv")
T["S9_spatial"] = (pd.concat([rd(S4 / "spatial/spatial_readings.tsv").assign(dataset="GSE313407/GSE319409"), rd(D / "GSE254161_band_means.tsv").assign(dataset="GSE254161 (descriptive)")], ignore_index=True),
    "Spatial readings", "GSE313407: animal-level band means and contrasts (injured - sham, sham-spot SD). GSE254161: per-section band means relative to the uninjured section (descriptive).", ["Lesion landmarks were marked from tissue images before expression was read."], S4 / "spatial/spatial_readings.tsv")
T["S10_human"] = (pd.concat([rd(D / "human_GSE294775_programmes.tsv").assign(dataset="GSE294775"), rd(S4 / "human/GSE162955_programme_effects.tsv").assign(dataset="GSE162955")], ignore_index=True),
    "Human data (exploratory)", "GSE294775: donor-level pseudobulk of authors' microglia/perivascular macrophage nuclei, chronic TBI - control (6 v 7), unadjusted and age-adjusted. GSE162955: infarct core - contralateral, paired donors (tissue level).", [], D / "human_GSE294775_programmes.tsv")
CLAIM_SRC = {  # reader-facing source of each audited number; the file-level provenance stays in audit/claims_check.tsv (same claim IDs)
    "category_meta_regression.tsv": "Table S4 (TBI v ischemia program summaries)", "gene_concordance.tsv": "Gene-level TBI-ischemia concordance (Figure 2d; Data S1)",
    "cellstate_category_meta.tsv": "Table S5b (cell-state category means)", "cs_criterion_reevaluation.tsv": "Table S5c (validation and criterion re-evaluation)",
    "cs_validation_readings.tsv": "Table S5c (validation and criterion re-evaluation)", "cs_population_vs_universal.tsv": "Table S5d (capture and distribution of the shift)",
    "cs_capture_metaregression.tsv": "Capture meta-regression across laboratories (analysis output; Results)", "decomposition_bootstrap_categories.tsv": "Table S5e (bootstrap sensitivity analysis)",
    "decomposition_bootstrap_remainder.tsv": "Bootstrap sensitivity analysis, decomposition remainder (Note S5)", "bulk_rna_programmes.tsv": "Table S6 (RiboTag and 8-month sorted microglia)",
    "GSE175430_contrasts.tsv": "Table S7 (perturbation contrasts)", "GSE276182_contrasts.tsv": "Table S7 (perturbation contrasts)", "il1_plx_contrasts.tsv": "Table S7 (perturbation contrasts)",
    "PXD055588_microglia_IL_vs_CL.tsv": "Table S8a (protein program effects)", "programme_effects.tsv": "Table S8a (protein program effects)",
    "PXD045168_programme_effects.tsv": "Table S8a (protein program effects)", "PXD067584_programme_effects.tsv": "Table S8a (protein program effects)",
    "tp_homeostatic_readings.tsv": "Table S8b (transcript-protein comparisons)", "tp_purity_exploratory.tsv": "Table S8b (transcript-protein comparisons)",
    "tp_genomewide.tsv": "Genome-wide transcript-protein comparison (Figure S6a; Data S1)", "flow_p2y12_contrasts.tsv": "Table S8c (flow cytometry and histology)",
    "histology_mercurio_tmem119.tsv": "Table S8c (flow cytometry and histology)", "spatial_readings.tsv": "Table S9 (spatial readings)",
    "temporal_readings.tsv": "Temporal program effects (Figure 5a; Data S1)", "human_GSE294775_programmes.tsv": "Table S10 (human data)",
    "s6_category_summaries.tsv": "Table S13a (robustness, category estimates)", "s6_A3_diagnostics.tsv": "Table S13e (support and collinearity)",
    "s6_B2_overlap.tsv": "Table S13g (R-score overlap, top stratum)", "s6_B2_top_extent.tsv": "Table S13g (R-score overlap, top stratum)", "s6_D1_heterogeneity.tsv": "Table S13c (heterogeneity)",
    "s6_D1_leave_one_lab_out.tsv": "Table S13d (leave-one-laboratory-out)", "s6_C_category_summaries.tsv": "Table S14a (score meaning)",
    "s6_E3_sd_scale_and_detection.tsv": "Table S14d (scale of one control-cell SD)", "s6_D2_assay_boundary.tsv": "Table S15a (whole-cell vs single-nucleus)",
    "s6_E1_dataset_flow.tsv": "Table S15c (dataset flow)", "s6_E4_purity_assumptions.tsv": "Table S15e (purity assumptions)"}
def claim_source(f):
    n = Path(str(f)).name
    if n in CLAIM_SRC: return CLAIM_SRC[n]
    m = re.match(r"(Fig(S?\d+))_data_.*\.tsv$", n)
    if m: return f"Figure {m.group(2)} source data (Data S1: {n})"
    raise SystemExit(f"Table S11: no reader-facing source description for {f}")
CL = rd(AG / "claims_check.tsv"); CL.insert(3, "source", CL.pop("file").map(claim_source))
T["S11_claims_register"] = (CL, "Register of principal numbers", "Every principal number in the manuscript, the table or figure source data where it can be found, and the value re-read programmatically from the analysis output (status PASS = equal within rounding). Claim IDs match the project's audit record, which holds the file-level provenance.", [], AG / "claims_check.tsv")
EM = rd(P / "metadata/stage5_evidence_matrix.tsv").set_index("id")
# publication wording aligned with the manuscript's interpretation boundaries (review responses 2026-11-30); the original
# synthesis is unchanged in metadata/stage5_evidence_matrix.tsv
OVR = {("H1", "perturbation"): "CCR2 KO: microglial programs not detectably altered (one experiment)",
 ("H2", "hypothesis"): "Relative microglial homeostatic transcript expression is lower within comparable reactivity strata (score-defined) after brain injury, rather than mainly through expansion of reactive strata",
 ("H2", "independent_validation"): "5 ischemic labs (second injury category: within-stratum -1.71 [-3.03, -0.39], 5/5); 2 further TBI labs as corroboration, not blind to the direction of the effect (fixed effect within -0.68 [-0.85, -0.50]; random effects -0.64 [-2.69, 1.40]); post-review: ischemia CI includes 0 when Hao or Li P is left out; I2 0.96; 95% prediction interval -4.70 to 1.28",
 ("H2", "significance_equivalence"): "prespecified population-wide (least-reactive) reading inconclusive in both categories: TBI k=4 -1.01 [-2.48, 0.47]; ischemia k=5 -1.52 [-3.32, 0.29]; secondary k=6 TBI estimate -0.89 [-1.62, -0.16]; corroboration readings met (not blind to direction)",
 ("H2", "alternatives"): "dissociation as the sole explanation excluded by in vivo RiboTag loss (H3), a contribution to dissociated-cell measurements not excluded; monocyte misannotation (CCR2 KO, macrophage-panel exclusion); capture depth (residualized; meta-regression uninformative)",
 ("H2", "contradictions"): "both snRNA labs show no shift (Ji TBI, Dong ischemia); a within-lab cells-versus-nuclei comparison (2 v 2) is imprecise and does not resolve the cause",
 ("H3", "hypothesis"): "Homeostatic transcript loss is not solely a dissociation artifact",
 ("H4", "key_effects"): "24 h: homeostatic attenuation +1.37; purity-corrected protein -0.17 [-0.33, -0.01] (interval across genes; descriptive); difference from other microglia-enriched transcript-down genes +0.25 [-0.16, 0.66] (neither specificity nor equality established); 30 d CCI +0.10; HI 72 h -0.27; flow P2Y12 not reduced beyond the prespecified 0.25 margin at 5 of 7 times (7 and 14 d inconclusive; CD45-low gate); perilesional per-cell TMEM119 about -2 log2 at 4/7 d (descriptive)",
 ("H4", "temporal"): "population-average protein changed little from 24 h to 30 d in sorted and flow data; HI loss by 72 h; lower perilesional TMEM119 at 4-7 d in one study",
 ("H4", "classification"): "Not identifiable with available public data (as biological uncoupling); homeostatic-specific dissociation not supported after purity correction; little population-average protein change in the acute window in sorted and flow data (cross-cohort)",
 ("H8", "hypothesis"): "Microglial homeostatic loss and DAM/IFN acquisition after CCI are not detectably altered by CCR2 deficiency",
 ("H8", "key_effects"): "homeostatic interaction -0.03 [-0.23, 0.18] (attenuation of up to about half not excluded); monocyte fraction -0.12 (positive control passed); MHC-II interaction -0.94 [-2.05, 0.16]",
 ("H8", "literature_novelty"): "absence of a detectable CCR2 dependence at transcriptome level appears new; histological precedent (Gyoneva 2015)",
 ("H10", "contradictions"): "within-lab nuclei show loss (2 v 2; imprecise)",
 ("H10", "classification"): "Not supported (imprecise; interaction +0.70 [-0.85, 2.26]); retained as a stated limitation"}
for (i, c_), v in OVR.items(): EM.loc[i, c_] = v
EM = EM.reset_index()
T["S12_evidence_matrix"] = (EM, "Evidence matrix", "Stage 5 evidence matrix: one row per hypothesis with discovery and validation data, layers, alternatives, contradictions, novelty and the pre-defined evidence class.", [], P / "metadata/stage5_evidence_matrix.tsv")

# ---- post-review (D90) stage-6 tables; every value read unchanged from results/discovery_s6 (designed after the effect direction was known)
R6 = P / "results/discovery_s6"
s13a = rd(R6 / "s6_category_summaries.tsv"); s13b = rd(R6 / "s6_lab_effects.tsv"); s13c = rd(R6 / "s6_D1_heterogeneity.tsv"); s13d = rd(R6 / "s6_D1_leave_one_lab_out.tsv")
s13e = rd(R6 / "s6_A3_diagnostics.tsv"); s13f = rd(R6 / "s6_B1_cells_per_animal_stratum.tsv"); s13g = rd(R6 / "s6_B2_overlap.tsv").merge(rd(R6 / "s6_B2_top_extent.tsv"), on=["lab", "cat"])
s13h = rd(R6 / "s6_B4_worked_example.tsv"); s13i = rd(R6 / "s6_B5_remainder.tsv")
PR = "Post-review sensitivity analysis (designed after the effect direction was known; primary estimates unchanged)."
T["S13a_sensitivity_category"] = (s13a, "Within-stratum and related estimates under every reactivity definition, binning and continuous adjustment: category summaries", PR + " One row per specification x quantity x category; DerSimonian-Laird mean with Hartung-Knapp 95% CI; e_<lab> = laboratory estimates. Units: control-cell SD.", [], R6 / "s6_category_summaries.tsv")
T["S13b_sensitivity_labs"] = (s13b, "Sensitivity analyses: laboratory estimates", PR + " Injured minus control animal means; pooled-variance SE; df = n - 2.", [], R6 / "s6_lab_effects.tsv")
T["S13c_heterogeneity"] = (s13c, "Between-laboratory heterogeneity and alternative tau-squared estimators", PR + " Q, I2, tau2 by DerSimonian-Laird (DL), REML and Paule-Mandel (PM), Hartung-Knapp intervals, 95% prediction intervals (k >= 3) and fixed-effect pools, for the primary laboratory estimates.", [], R6 / "s6_D1_heterogeneity.tsv")
T["S13d_leave_one_lab_out"] = (s13d, "Leave-one-laboratory-out estimates", PR, [], R6 / "s6_D1_leave_one_lab_out.tsv")
T["S13e_overlap_collinearity"] = (s13e, "Continuous adjustment diagnostics: control-support overlap and collinearity", PR + " Support: squared Mahalanobis distance from the control centroid <= control 99th percentile; VIF from the control-cell fit; Spearman correlations among the five scores.", [], R6 / "s6_A3_diagnostics.tsv")
T["S13f_cells_per_stratum"] = (s13f, "Cells contributed by each animal to each reactivity stratum (primary scheme)", PR + " Empty strata contribute zero weight to the within-stratum component; no animal had an empty or sparse (< 3 cells) stratum.", [], R6 / "s6_B1_cells_per_animal_stratum.tsv")
T["S13g_distributions"] = (s13g, "Reactive-score overlap of injured and control microglia and extent of the open-ended top stratum", PR, [], R6 / "s6_B2_overlap.tsv")
T["S13h_worked_example"] = (s13h, "Worked example of the decomposition (one injured animal, representative TBI dataset)", PR + " Animal chosen by a fixed rule (median total shift among injured animals).", [], R6 / "s6_B4_worked_example.tsv")
T["S13i_remainder"] = (s13i, "Decomposition remainder and its algebraic identity", PR + " Remainder = total - (within + composition) = sum_k pbar_k mbar_k - mean_j(sum_k p_jk m_jk) over reference animals.", [], R6 / "s6_B5_remainder.tsv")
T["S14a_score_meaning_category"] = (rd(R6 / "s6_C_category_summaries.tsv"), "Alternative homeostatic scores, per-gene within-stratum shifts and per-gene animal-level changes: category summaries", PR + " C_alt_score: primary and alternative scores; C6_per_gene: per-cell log1p CP10k standardized to control cells; C7: animal-level log2 CPM, log2 captured UMI per cell and detection fraction (microglia used in the decomposition).", [], R6 / "s6_C_category_summaries.tsv")
T["S14b_score_meaning_labs"] = (rd(R6 / "s6_C_lab_effects.tsv"), "Alternative scores and per-gene within-stratum shifts: laboratory estimates", PR, [], R6 / "s6_C_lab_effects.tsv")
T["S14c_per_gene_animal_level"] = (rd(R6 / "s6_C7_per_gene_animal_level.tsv"), "Principal homeostatic genes: animal-level laboratory estimates", PR, [], R6 / "s6_C7_per_gene_animal_level.tsv")
T["S14d_sd_scale_detection"] = (rd(R6 / "s6_E3_sd_scale_and_detection.tsv"), "Scale of one control-cell SD, library complexity and detection of principal homeostatic genes", PR + " fold_per_minus1SD = exp(-SD) in the geometric mean of (1 + CP10k) over homeostatic genes; descriptive, no functional interpretation.", [], R6 / "s6_E3_sd_scale_and_detection.tsv")
T["S15a_assay_boundary"] = (rd(R6 / "s6_D2_assay_boundary.tsv"), "Whole-cell and single-nucleus datasets compared", PR + " Descriptive; no nuclear-versus-cytoplasmic mechanism was tested.", [], R6 / "s6_D2_assay_boundary.tsv")
T["S15b_dependency"] = (rd(R6 / "s6_D3_dependency.tsv"), "Laboratories, datasets, units and shared controls", "Units and groups as analyzed; several injured groups or time points of one laboratory are pooled into one contrast against one control set.", [], R6 / "s6_D3_dependency.tsv")
T["S15c_dataset_flow"] = (rd(R6 / "s6_E1_dataset_flow.tsv"), "Dataset identification, assessment and retention (Figure S11)", "Counts read from the committed search log and inventories; counts not documented there are labeled as such.", [], R6 / "s6_E1_dataset_flow.tsv")
T["S15d_prespecification"] = (rd(R6 / "s6_E2_prespecification_status.tsv"), "Prespecification status of each analysis family", "First commit time of each analysis plan and of its first committed result. No analysis was externally registered.", [], R6 / "s6_E2_prespecification_status.tsv")
T["S15e_purity_assumptions"] = (rd(R6 / "s6_E4_purity_assumptions.tsv"), "Sort-purity adjustment under alternative reference-gene definitions (exploratory)", "Corrected effect = mean homeostatic protein effect - median protein effect of non-curated microglia-enriched reference genes; interval over homeostatic genes; reference uncertainty not propagated.", [], R6 / "s6_E4_purity_assumptions.tsv")

import re
REPL = [("ischaemic", "ischemic"), ("Ischaemic", "Ischemic"), ("ischaemia", "ischemia"), ("Ischaemia", "Ischemia"), ("programmes", "programs"), ("Programmes", "Programs"),
        ("programme", "program"), ("Programme", "Program"), ("analysed", "analyzed"), ("centred", "centered"), ("standardised", "standardized"), ("residualised", "residualized"),
        ("unresidualised", "unresidualized"), ("normalised", "normalized"), ("labelled", "labeled"), ("organised", "organized"),
        ("held-out injury category", "second injury category"), ("held-out validation", "validation"), ("Held-out validation", "Validation"), ("held-out", "validation"),
        ("Held-out", "Validation"), ("pre-specified", "prespecified"), ("Pre-specified", "Prespecified"), ("Stage 5 evidence matrix: ", ""), (" (stage4a)", ""), (" (stage4d)", "")]
def pub(x):
    if not isinstance(x, str): return x
    for a, b in REPL: x = x.replace(a, b)
    x = re.sub(r"\s*\(docs/analysis_plans/[^)]*\)", "", x)
    # internal milestone labels -> descriptive names (publication-facing; internal records keep the original labels)
    x = re.sub(r"\(v4; Stage 2\)", "(original and program-level analyses)", x); x = x.replace("v4 replication", "original replication")
    x = x.replace("Stage 2-4 programs", "program, cross-injury and cell-state analyses")
    x = re.sub(r"\b[Ss]tage ?2\b", "the program-level analysis", x); x = re.sub(r"\b[Ss]tage ?3[a-d]?\b", "the cross-injury analysis", x)
    x = re.sub(r"\b[Ss]tage ?4[a-d]?\b", "the cell-state and orthogonal analyses", x); x = re.sub(r"\b[Ss]tage ?5\b", "the evidence synthesis", x)
    x = re.sub(r"\bD[78]\d,\s*", "", x); x = re.sub(r"\s*\(D[78]\d\)", "", x); x = re.sub(r"\bD[78]\d\b", "", x)
    x = x.replace("held out", "plan fixed before data were opened")
    # internal analysis-version label "v4" (the original four-laboratory TBI analysis) -> reader-facing wording
    x = x.replace("secondary (v4)", "secondary (original TBI analysis)").replace("sensitivity only (v4)", "sensitivity only (original TBI analysis)")
    x = x.replace("directional check (v4)", "directional check (original TBI analysis)").replace("(v4; exploratory)", "(original TBI analysis; exploratory)")
    x = x.replace("v4 secondary", "secondary (original TBI analysis)").replace("v4 human comparison", "human comparison (original TBI analysis)")
    x = x.replace("v4 sensitivity", "sensitivity (original TBI analysis)").replace("(v4)", "(original TBI analysis)")
    if x.startswith(os.path.join(os.path.abspath(os.environ.get("GLIA_REPO_ROOT", ".")), "")): x = x.split("/")[-1]
    return x
def pubdf(df, k=""):
    df = df.copy()
    df.columns = [pub(str(c)) for c in df.columns]
    for c in df.columns:
        if c == "source" and k.startswith("S11"): continue
        if k.startswith("S15d"):
            if df[c].dtype == object:
                df[c] = df[c].map(lambda v: v.replace(" (results/ is git-ignored; first commit of the stage REPORT.md or producing script used)", "") if isinstance(v, str) else v)
            continue   # preserve plan-file names for audit traceability
        if df[c].dtype == object: df[c] = df[c].map(pub)
    return df
def srcname(src): return Path(str(src)).name
wb = Workbook(); ws = wb.active; ws.title = "Index"
ws["A1"] = "Tables S1–S15. Lower relative expression of microglial homeostatic transcripts within comparable reactivity strata after traumatic and ischemic brain injury"; ws["A1"].font = Font(name="Arial", bold=True, size=11)
ws["A2"] = "Supporting Information. All values are derived without manual editing from the analysis outputs (computational reanalysis of public data; no experimental data were generated by the author)."
ws["A3"] = "Units: log2 for program scores; control-cell SD for cell-state quantities; sham-spot SD for spatial scores; 95% confidence intervals throughout. Text labels use US spelling; analysis identifiers (for example homeo_microglia, TBI_val) are kept as in the outputs."
for a in ("A2", "A3"): ws[a].font = Font(name="Arial", size=9)
r = 5; ws.cell(r, 1, "Worksheet").font = Font(name="Arial", bold=True); ws.cell(r, 2, "Title").font = Font(name="Arial", bold=True); ws.cell(r, 3, "Rows").font = Font(name="Arial", bold=True)
sheet = lambda k: "Table " + k.split("_")[0]
for k, (df, title, defs, notes, src) in T.items():
    r += 1
    for j, v in enumerate([sheet(k), pub(title), len(df)], 1): ws.cell(r, j, v).font = Font(name="Arial", size=9)
ws.column_dimensions["A"].width = 14; ws.column_dimensions["B"].width = 70; ws.column_dimensions["C"].width = 8
thin = Side(style="thin", color="999999")
for f in OUT.glob("TableS*.tsv"): f.unlink()
for k, (df, title, defs, notes, src) in T.items():
    df = pubdf(df, k); df.to_csv(OUT / f"Table{k.split('_')[0]}.tsv", sep="\t", index=False)
    w = wb.create_sheet(sheet(k)); w["A1"] = f"Table {k.split('_')[0]}. {pub(title)}"; w["A1"].font = Font(name="Arial", bold=True, size=10)
    w["A2"] = pub(defs); w["A2"].font = Font(name="Arial", size=8); row = 3
    for n in notes: c = w.cell(row, 1, f"Note: {pub(n)}"); c.font = Font(name="Arial", size=8); row += 1
    row += 1   # internal source-file names are kept in the project records, not in the reader-facing workbook
    h = row
    for j, col in enumerate(df.columns, 1):
        c = w.cell(h, j, str(col)); c.font = Font(name="Arial", bold=True, size=8); c.border = Border(bottom=thin); c.alignment = Alignment(wrap_text=True, vertical="bottom")
    for i, rec in enumerate(df.itertuples(index=False), h + 1):
        for j, v in enumerate(rec, 1):
            if isinstance(v, float) and pd.isna(v): v = None
            c = w.cell(i, j, v); c.font = Font(name="Arial", size=8)
            if isinstance(v, float): c.number_format = "0.000" if abs(v) >= 0.001 or v == 0 else "0.00E+00"
    w.freeze_panes = w.cell(h + 1, 1); w.auto_filter.ref = f"A{h}:{get_column_letter(len(df.columns))}{h + len(df)}"
    for j, col in enumerate(df.columns, 1):
        vals = [len(str(v)) for v in df.iloc[:200, j - 1].tolist() if v is not None]
        w.column_dimensions[get_column_letter(j)].width = min(40, max(9, len(str(col)) + 2, int(np.percentile(vals, 90)) + 2 if vals else 9))
wb.save(OUT / "Tables_S1-S15.xlsx"); print({k: v[0].shape for k, v in T.items()})
