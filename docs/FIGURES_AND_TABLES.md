# Figures and tables: scripts, inputs and outputs

Inputs were determined by tracing every file opened while each builder ran (not by reading the code), for the
source commit in `provenance/SOURCE_COMMIT`. Run all builders from the repository root.

`figures/Data_S1_index.tsv` is an unchanged copy of the Data S1 index published with the article. Its `derived_from`
column quotes the source names written in each script header, partly as short names and partly in the original project
layout (for example `manuscript/crossinjury_v1/audit/species_design_audit.tsv`, here `metadata/species_design_audit.tsv`;
`/log.json`, here `results/glia_viz/GSE269748/log.json`). The input lists below are the authoritative, traced paths.

## Figures

### Fig1: Figure 1. Study design and the cellular landscape of two representative single-cell datasets (mouse).

- Script: `figures/Fig1/Fig1.py`; outputs `figures/Fig1/Fig1.pdf`, `figures/Fig1/Fig1.png` (600 dpi)
- Panel source data (6): `Fig1_data_b.tsv`, `Fig1_data_cd_GSE174574.tsv`, `Fig1_data_cd_GSE269748.tsv`, `Fig1_data_e.tsv`, `Fig1_data_f_GSE174574.tsv`, `Fig1_data_f_GSE269748.tsv`
- Inputs: `metadata/species_design_audit.tsv`, `results/glia_viz/GSE174574/composition.tsv`, `results/glia_viz/GSE174574/markers_dot.tsv`, `results/glia_viz/GSE174574/microglia_cells.tsv.gz`, `results/glia_viz/GSE174574/tissue_umap.tsv.gz`, `results/glia_viz/GSE269748/composition.tsv`, `results/glia_viz/GSE269748/markers_dot.tsv`, `results/glia_viz/GSE269748/microglia_cells.tsv.gz`, `results/glia_viz/GSE269748/tissue_umap.tsv.gz`

### Fig2: Figure 2. A shared acute glial transcriptional programme after TBI and focal ischaemia (mouse; acute window).

- Script: `figures/Fig2/Fig2.py`; outputs `figures/Fig2/Fig2.pdf`, `figures/Fig2/Fig2.png` (600 dpi)
- Panel source data (3): `Fig2_data_a_c.tsv`, `Fig2_data_b.tsv`, `Fig2_data_d.tsv`
- Inputs: `results/discovery_s3_comparators/category_meta_regression.tsv`, `results/discovery_s3_comparators/gene_delta.tsv.gz`

### Fig3: Figure 3. Microglial homeostatic scores within approximately comparable reactivity strata: lower in ischemia, inconclusive in TBI.

- Script: `figures/Fig3/Fig3.py`; outputs `figures/Fig3/Fig3.pdf`, `figures/Fig3/Fig3.png` (600 dpi)
- Panel source data (4): `Fig3_data_ad.tsv`, `Fig3_data_e.tsv`, `Fig3_data_f.tsv`, `Fig3_data_g.tsv`
- Inputs: `results/discovery_s4/cellstate/cellstate_animals.tsv.gz`, `results/discovery_s4/stage4d/cs_lab_effects_with_validation.tsv`, `results/glia_viz/GSE269748/log.json`, `results/glia_viz/GSE269748/microglia_cells.tsv.gz`, `results/glia_viz/GSE269748/microglia_umap.tsv.gz`

### Fig4: Figure 4. Validation TBI laboratories, in vivo ribosome-bound mRNA and CCR2 deficiency (mouse).

- Script: `figures/Fig4/Fig4.py`; outputs `figures/Fig4/Fig4.pdf`, `figures/Fig4/Fig4.png` (600 dpi)
- Panel source data (8): `Fig4_data_a.tsv`, `Fig4_data_b.tsv`, `Fig4_data_c_effect3d.tsv`, `Fig4_data_c_heatmap.tsv`, `Fig4_data_d.tsv`, `Fig4_data_e.tsv`, `Fig4_data_f.tsv`, `Fig4_data_f_contrasts.tsv`
- Inputs: `results/discovery_s4/perturbation/GSE175430_composition.tsv`, `results/discovery_s4/perturbation/GSE175430_contrasts.tsv`, `results/discovery_s4/stage4d/bulk_rna_homeostatic_genes.tsv`, `results/discovery_s4/stage4d/bulk_rna_programmes.tsv`, `results/discovery_s4/stage4d/cs_animals_with_validation.tsv.gz`, `results/discovery_s4/stage4d/cs_lab_effects_with_validation.tsv`, `results/discovery_s4/stage4d/cs_validation_readings.tsv`, `results/glia_viz/ribotag/GSE225110_microglia_IP_homeostatic_genes_per_sample.tsv`, `results/glia_viz/ribotag/GSE225110_microglia_IP_programmes_per_sample.tsv`

### Fig5: Figure 5. Temporal course and spatial organization of the glial injury response (mouse).

- Script: `figures/Fig5/Fig5.py`; outputs `figures/Fig5/Fig5.pdf`, `figures/Fig5/Fig5.png` (600 dpi)
- Panel source data (3): `Fig5_data_a.tsv`, `Fig5_data_dg_spots.tsv`, `Fig5_data_h.tsv`
- Inputs: `external/GSE313407/GSM9367525_L0-33043.scalefactors_json.json` (GEO, not distributed), `external/GSE313407/GSM9367525_L0-33043.tissue_hires_image.png` (GEO, not distributed), `external/GSE313407/GSM9367528_L0-33046.scalefactors_json.json` (GEO, not distributed), `external/GSE313407/GSM9367528_L0-33046.tissue_hires_image.png` (GEO, not distributed), `results/discovery_s4/spatial/GSE313407_exp1_spots.tsv.gz`, `results/discovery_s4/spatial/lesion_landmarks.tsv`, `results/discovery_s4/spatial/spatial_readings.tsv`, `results/discovery_s4/stage4d/bulk_rna_programmes.tsv`, `results/discovery_s4/temporal/temporal_readings.tsv`

### Fig6: Figure 6. Transcript and protein measurements of microglial homeostatic genes (cross-cohort comparisons; different animals).

- Script: `figures/Fig6/Fig6.py`; outputs `figures/Fig6/Fig6.pdf`, `figures/Fig6/Fig6.png` (600 dpi)
- Panel source data (7): `Fig6_data_a.tsv`, `Fig6_data_b.tsv`, `Fig6_data_c.tsv`, `Fig6_data_d.tsv`, `Fig6_data_e.tsv`, `Fig6_data_e_contrasts.tsv`, `Fig6_data_f.tsv`
- Inputs: `results/discovery_s4/proteomics/PXD055588_microglia_IL_vs_CL.tsv`, `results/discovery_s4/proteomics/programme_effects.tsv`, `results/discovery_s4/stage4d/PXD045168_programme_effects.tsv`, `results/discovery_s4/stage4d/PXD067584_programme_effects.tsv`, `results/discovery_s4/stage4d/flow_p2y12_contrasts.tsv`, `results/discovery_s4/stage4d/flow_p2y12_per_sample.tsv`, `results/discovery_s4/stage4d/histology_mercurio_tmem119.tsv`, `results/discovery_s4/stage4d/tp_gene_level.tsv.gz`, `results/discovery_s4/stage4d/tp_programme_discordance.tsv`, `results/discovery_s4/stage4d/tp_purity_exploratory.tsv`, `results/glia_viz/proteomics/PXD055588_homeostatic_proteins_per_animal.tsv`

### FigS1: Supplementary Figure 1. Original four-laboratory TBI replication analysis, cell-state technical controls and sampling times.

- Script: `figures/FigS1/FigS1.py`; outputs `figures/FigS1/FigS1.pdf`, `figures/FigS1/FigS1.png` (600 dpi)
- Panel source data (4): `FigS1_data_a.tsv`, `FigS1_data_b.tsv`, `FigS1_data_c.tsv`, `FigS1_data_d.tsv`
- Inputs: `metadata/species_design_audit.tsv`, `results/core_markers_v4/tiers_by_celltype.tsv`, `results/discovery_s4/cellstate/cellstate_lab_effects.tsv`, `results/discovery_s4/stage4d/cs_capture_annotation.tsv`, `results/discovery_s4/stage4d/cs_lab_effects_with_validation.tsv`

### FigS2: Supplementary Figure 2. Microglial cell-state structure in the representative ischemia dataset and in every laboratory (mouse).

- Script: `figures/FigS2/FigS2.py`; outputs `figures/FigS2/FigS2.pdf`, `figures/FigS2/FigS2.png` (600 dpi)
- Panel source data (7): `FigS2_data_ac.tsv`, `FigS2_data_d.tsv`, `FigS2_data_e.tsv`, `FigS2_data_e_cells.tsv`, `FigS2_data_f.tsv`, `FigS2_data_g.tsv`, `FigS2_data_h.tsv`
- Inputs: `metadata/canonical_sample_metadata_v1.tsv`, `results/discovery_s2_programs/clean/sample_scores_curated.tsv.gz`, `results/discovery_s4/cellstate/cells/GSE174574.tsv.gz`, `results/discovery_s4/cellstate/cells/GSE180862.tsv.gz`, `results/discovery_s4/cellstate/cells/GSE226207.tsv.gz`, `results/discovery_s4/cellstate/cells/GSE245386.tsv.gz`, `results/discovery_s4/cellstate/cells/GSE269748.tsv.gz`, `results/discovery_s4/cellstate/cells/GSE277487.tsv.gz`, `results/discovery_s4/cellstate/cells/GSE290150.tsv.gz`, `results/discovery_s4/cellstate/cells/GSE319066.tsv.gz`, `results/discovery_s4/cellstate/cells/GSE332910.tsv.gz`, `results/discovery_s4/cellstate/cells/GSE349751.tsv.gz`, `results/discovery_s4/cellstate/cellstate_animals.tsv.gz`, `results/discovery_s4/cellstate/cellstate_category_meta.tsv`, `results/discovery_s4/stage4d/cs_lab_effects_with_validation.tsv`, `results/discovery_s4/stage4d/cs_population_vs_universal.tsv`, `results/glia_viz/GSE174574/microglia_umap.tsv.gz`

### FigS3: Supplementary Figure 3. Astrocyte reactive and homeostatic programmes across layers (mouse).

- Script: `figures/FigS3/FigS3.py`; outputs `figures/FigS3/FigS3.pdf`, `figures/FigS3/FigS3.png` (600 dpi)
- Panel source data (5): `FigS3_data_a.tsv`, `FigS3_data_b.tsv`, `FigS3_data_c.tsv`, `FigS3_data_d.tsv`, `FigS3_data_e.tsv`
- Inputs: `results/discovery_s4/cellstate/cellstate_lab_effects.tsv`, `results/discovery_s4/perturbation/GSE276182_contrasts.tsv`, `results/discovery_s4/proteomics/programme_effects.tsv`, `results/discovery_s4/stage4c/il1_plx_contrasts.tsv`, `results/discovery_s4/stage4d/PXD067584_programme_effects.tsv`, `results/discovery_s4/stage4d/bulk_rna_programmes.tsv`

### FigS4: Supplementary Figure 4. Perturbations whose prespecified positive controls failed (inconclusive), and microglial

- Script: `figures/FigS4/FigS4.py`; outputs `figures/FigS4/FigS4.pdf`, `figures/FigS4/FigS4.png` (600 dpi)
- Panel source data (4): `FigS4_data_a.tsv`, `FigS4_data_b.tsv`, `FigS4_data_c.tsv`, `FigS4_data_d.tsv`
- Inputs: `results/discovery_s4/perturbation/GSE276182_contrasts.tsv`, `results/discovery_s4/perturbation/GSE328709_contrasts.tsv`, `results/discovery_s4/stage4c/il1_plx_contrasts.tsv`

### FigS5: Supplementary Figure 5. Additional spatial analyses (mouse Visium; GSE313407 CCI; GSE254161 photothrombosis).

- Script: `figures/FigS5/FigS5.py`; outputs `figures/FigS5/FigS5.pdf`, `figures/FigS5/FigS5.png` (600 dpi)
- Panel source data (5): `FigS5_data_a.tsv`, `FigS5_data_b.tsv`, `FigS5_data_c.tsv`, `FigS5_data_d.tsv`, `FigS5_data_e.tsv`
- Inputs: `results/discovery_s4/spatial/GSE319409_whole_section.tsv`, `results/discovery_s4/spatial/spatial_readings.tsv`, `results/discovery_s4/stage4d/GSE254161_band_means.tsv`, `results/discovery_s4/stage4d/GSE254161_extent.tsv`

### FigS6: Supplementary Figure 6. Transcript-protein comparisons in detail (mouse; cross-cohort, not paired measurements).

- Script: `figures/FigS6/FigS6.py`; outputs `figures/FigS6/FigS6.pdf`, `figures/FigS6/FigS6.png` (600 dpi)
- Panel source data (5): `FigS6_data_a.tsv`, `FigS6_data_b.tsv`, `FigS6_data_c.tsv`, `FigS6_data_d.tsv`, `FigS6_data_e.tsv`
- Inputs: `results/discovery_s4/proteomics/PXD055588_microglia_IL_vs_CL.tsv`, `results/discovery_s4/stage4d/reference/fornasiero2018_cortex_halflife.tsv`, `results/discovery_s4/stage4d/tp_determinants.tsv`, `results/discovery_s4/stage4d/tp_gene_level.tsv.gz`, `results/discovery_s4/stage4d/tp_homeostatic_readings.tsv`, `results/discovery_s4/stage4d/tp_purity_exploratory.tsv`

### FigS7: Supplementary Figure 7. Human data (exploratory, inconclusive) and the within-laboratory cells vs nuclei comparison (mouse).

- Script: `figures/FigS7/FigS7.py`; outputs `figures/FigS7/FigS7.pdf`, `figures/FigS7/FigS7.png` (600 dpi)
- Panel source data (2): `FigS7_data_a.tsv`, `FigS7_data_b.tsv`
- Inputs: `results/discovery_s4/assay/dostalova_assay_contrasts.tsv`, `results/discovery_s4/stage4d/human_GSE294775_programmes.tsv`

### FigS8: Supplementary Figure 8. Sensitivity of the within-stratum microglial homeostatic (H-score) estimate (post-review analyses,

- Script: `figures/FigS8/FigS8.py`; outputs `figures/FigS8/FigS8.pdf`, `figures/FigS8/FigS8.png` (600 dpi)
- Panel source data (4): `FigS8_data_a.tsv`, `FigS8_data_b.tsv`, `FigS8_data_c_labs.tsv`, `FigS8_data_c_pooled.tsv`
- Inputs: `results/discovery_s6/s6_D1_heterogeneity.tsv`, `results/discovery_s6/s6_D1_leave_one_lab_out.tsv`, `results/discovery_s6/s6_category_summaries.tsv`, `results/discovery_s6/s6_lab_effects.tsv`

### FigS9: Supplementary Figure 9. Decomposition diagnostics (post-review, D90 plan family B).

- Script: `figures/FigS9/FigS9.py`; outputs `figures/FigS9/FigS9.pdf`, `figures/FigS9/FigS9.png` (600 dpi)
- Panel source data (3): `FigS9_data_a_densities.tsv`, `FigS9_data_a_overlap.tsv`, `FigS9_data_b.tsv`
- Inputs: `results/discovery_s6/s6_B2_R_densities.tsv`, `results/discovery_s6/s6_B2_overlap.tsv`, `results/discovery_s6/s6_B4_worked_example.tsv`

### FigS10: Supplementary Figure 10. What the homeostatic score measures, and assay dependence (post-review, D90 plan families C and D2).

- Script: `figures/FigS10/FigS10.py`; outputs `figures/FigS10/FigS10.pdf`, `figures/FigS10/FigS10.png` (600 dpi)
- Panel source data (4): `FigS10_data_a.tsv`, `FigS10_data_b.tsv`, `FigS10_data_c.tsv`, `FigS10_data_d.tsv`
- Inputs: `results/discovery_s6/s6_C_category_summaries.tsv`, `results/discovery_s6/s6_D2_assay_boundary.tsv`

### FigS11: Supplementary Figure 11. Dataset identification, assessment and retention, from the committed search records only.

- Script: `figures/FigS11/FigS11.py`; outputs `figures/FigS11/FigS11.pdf`, `figures/FigS11/FigS11.png` (600 dpi)
- Panel source data (2): `FigS11_data_a.tsv`, `FigS11_data_b_phase1_roles.tsv`
- Inputs: `docs/discovery/public_dataset_inventory.tsv`, `results/discovery_s6/s6_E1_dataset_flow.tsv`

### GA: Graphical abstract (optional GigaScience file). Deterministic; no generative image tool.

- Script: `figures/GA/GA.py`; outputs `figures/GA/GA.pdf`, `figures/GA/GA.png` (600 dpi)
- Panel source data (1): `GA_data_estimates.tsv`
- Inputs: `results/discovery_s6/s6_D1_heterogeneity.tsv`, `results/discovery_s6/s6_D2_assay_boundary.tsv`

## Supplementary tables

Builder: `supplementary_tables/build_supp_tables.py` (writes one TSV per table or sub-table and
`Tables_S1-S15.xlsx`). Inputs of the builder: `analysis/discovery_s2_programs/programmes_curated.tsv`, `metadata/claims_check.tsv`, `metadata/species_design_audit.tsv`, `metadata/stage5_evidence_matrix.tsv`, `results/discovery_s3_comparators/category_meta_regression.tsv`, `results/discovery_s4/cellstate/cells/GSE174574.json`, `results/discovery_s4/cellstate/cells/GSE175430.json`, `results/discovery_s4/cellstate/cells/GSE180862.json`, `results/discovery_s4/cellstate/cells/GSE226207.json`, `results/discovery_s4/cellstate/cells/GSE245386.json`, `results/discovery_s4/cellstate/cells/GSE269748.json`, `results/discovery_s4/cellstate/cells/GSE271769.json`, `results/discovery_s4/cellstate/cells/GSE277487.json`, `results/discovery_s4/cellstate/cells/GSE290150.json`, `results/discovery_s4/cellstate/cells/GSE319066.json`, `results/discovery_s4/cellstate/cells/GSE328709.json`, `results/discovery_s4/cellstate/cells/GSE332910.json`, `results/discovery_s4/cellstate/cells/GSE349751.json`, `results/discovery_s4/cellstate/cellstate_category_meta.tsv`, `results/discovery_s4/cellstate/cellstate_lab_effects.tsv`, `results/discovery_s4/human/GSE162955_programme_effects.tsv`, `results/discovery_s4/perturbation/GSE175430_contrasts.tsv`, `results/discovery_s4/perturbation/GSE276182_contrasts.tsv`, `results/discovery_s4/perturbation/GSE328709_contrasts.tsv`, `results/discovery_s4/proteomics/PXD055588_microglia_IL_vs_CL.tsv`, `results/discovery_s4/proteomics/programme_effects.tsv`, `results/discovery_s4/spatial/spatial_readings.tsv`, `results/discovery_s4/stage4c/il1_plx_contrasts.tsv`, `results/discovery_s4/stage4d/GSE254161_band_means.tsv`, `results/discovery_s4/stage4d/PXD045168_programme_effects.tsv`, `results/discovery_s4/stage4d/PXD067584_programme_effects.tsv`, `results/discovery_s4/stage4d/bulk_rna_programmes.tsv`, `results/discovery_s4/stage4d/cs_capture_annotation.tsv`, `results/discovery_s4/stage4d/cs_criterion_reevaluation.tsv`, `results/discovery_s4/stage4d/cs_lab_effects_with_validation.tsv`, `results/discovery_s4/stage4d/cs_population_vs_universal.tsv`, `results/discovery_s4/stage4d/cs_validation_readings.tsv`, `results/discovery_s4/stage4d/flow_p2y12_contrasts.tsv`, `results/discovery_s4/stage4d/histology_mercurio_tmem119.tsv`, `results/discovery_s4/stage4d/human_GSE294775_programmes.tsv`, `results/discovery_s4/stage4d/tp_homeostatic_readings.tsv`, `results/discovery_s4/stage4d/tp_purity_exploratory.tsv`, `results/discovery_s6/s6_A3_diagnostics.tsv`, `results/discovery_s6/s6_B1_cells_per_animal_stratum.tsv`, `results/discovery_s6/s6_B2_overlap.tsv`, `results/discovery_s6/s6_B2_top_extent.tsv`, `results/discovery_s6/s6_B4_worked_example.tsv`, `results/discovery_s6/s6_B5_remainder.tsv`, `results/discovery_s6/s6_C7_per_gene_animal_level.tsv`, `results/discovery_s6/s6_C_category_summaries.tsv`, `results/discovery_s6/s6_C_lab_effects.tsv`, `results/discovery_s6/s6_D1_heterogeneity.tsv`, `results/discovery_s6/s6_D1_leave_one_lab_out.tsv`, `results/discovery_s6/s6_D2_assay_boundary.tsv`, `results/discovery_s6/s6_D3_dependency.tsv`, `results/discovery_s6/s6_E1_dataset_flow.tsv`, `results/discovery_s6/s6_E2_prespecification_status.tsv`, `results/discovery_s6/s6_E3_sd_scale_and_detection.tsv`, `results/discovery_s6/s6_E4_purity_assumptions.tsv`, `results/discovery_s6/s6_category_summaries.tsv`, `results/discovery_s6/s6_lab_effects.tsv`, `results/glia_sensitivity/decomposition_bootstrap_categories.tsv`, `results/glia_sensitivity/decomposition_bootstrap_labs.tsv`

| File | Title |
|---|---|
| `TableS1.tsv` | Datasets, species, design and independence |
| `TableS2.tsv` | Cells scored for the cell-state analysis |
| `TableS3.tsv` | Curated transcriptional programs |
| `TableS4.tsv` | TBI v focal ischemia program summaries |
| `TableS5a.tsv` | Cell-state quantities per laboratory |
| `TableS5b.tsv` | Cell-state category means |
| `TableS5c.tsv` | Validation and criterion re-evaluation |
| `TableS5d.tsv` | Capture, annotation and distribution of the shift |
| `TableS5e.tsv` | Bootstrap sensitivity analysis of the cell-state decomposition (not prespecified) |
| `TableS6.tsv` | RiboTag (GSE225110) and 8-month sorted microglia (GSE283556) |
| `TableS7.tsv` | Perturbation contrasts |
| `TableS8a.tsv` | Protein program effects |
| `TableS8b.tsv` | Transcript-protein comparisons |
| `TableS8c.tsv` | Per-cell protein (flow) and TMEM119 histology |
| `TableS9.tsv` | Spatial readings |
| `TableS10.tsv` | Human data (exploratory) |
| `TableS11.tsv` | Register of principal numbers |
| `TableS12.tsv` | Evidence matrix |
| `TableS13a.tsv` | Within-stratum and related estimates under every reactivity definition, binning and continuous adjustment: category summaries |
| `TableS13b.tsv` | Sensitivity analyses: laboratory estimates |
| `TableS13c.tsv` | Between-laboratory heterogeneity and alternative tau-squared estimators |
| `TableS13d.tsv` | Leave-one-laboratory-out estimates |
| `TableS13e.tsv` | Continuous adjustment diagnostics: control-support overlap and collinearity |
| `TableS13f.tsv` | Cells contributed by each animal to each reactivity stratum (primary scheme) |
| `TableS13g.tsv` | Reactive-score overlap of injured and control microglia and extent of the open-ended top stratum |
| `TableS13h.tsv` | Worked example of the decomposition (one injured animal, representative TBI dataset) |
| `TableS13i.tsv` | Decomposition remainder and its algebraic identity |
| `TableS14a.tsv` | Alternative homeostatic scores, per-gene within-stratum shifts and per-gene animal-level changes: category summaries |
| `TableS14b.tsv` | Alternative scores and per-gene within-stratum shifts: laboratory estimates |
| `TableS14c.tsv` | Principal homeostatic genes: animal-level laboratory estimates |
| `TableS14d.tsv` | Scale of one control-cell SD, library complexity and detection of principal homeostatic genes |
| `TableS15a.tsv` | Whole-cell and single-nucleus datasets compared |
| `TableS15b.tsv` | Laboratories, datasets, units and shared controls |
| `TableS15c.tsv` | Dataset identification, assessment and retention (Figure S11) |
| `TableS15d.tsv` | Prespecification status of each analysis family |
| `TableS15e.tsv` | Sort-purity adjustment under alternative reference-gene definitions (exploratory) |

Table S11 is built from `metadata/claims_check.tsv`, the output of the project's claims-register check (it compares
each principal number of the manuscript with the analysis output; 172/172 PASS for this snapshot). The checking script
reads the manuscript text, which is not distributed, so it is not included.
