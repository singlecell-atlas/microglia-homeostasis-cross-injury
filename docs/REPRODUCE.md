# Reproduction

Run every command from the repository root. Paths are configured by environment variables; the defaults are relative
to the repository root.

| Variable | Meaning | Default |
|---|---|---|
| `GLIA_REPO_ROOT` | repository root (code, `results/`, `metadata/`) | `.` |
| `GLIA_DATA_ROOT` | downloaded public data and large intermediates of a full re-run | `data` |
| `GLIA_FIGURE_OUTPUT_DIR` | where figure packages are written | `figures/` (overwrites the shipped files) |
| `GLIA_TABLE_OUTPUT_DIR` | where Tables S1–S15 are written | `supplementary_tables/` (overwrites the shipped files) |
| `GLIA_GSE313407_DIR` | the four GEO files needed by Figure 5 | `external/GSE313407` |
| `SCANPY_SIF`, `BIOC_SIF` | Apptainer images built from `environment/containers/` (shell and Slurm wrappers) | none |

## 1. Figures and tables from the shipped results

See the [README](../README.md#4-regenerate-the-figures-and-supplementary-tables-minutes-no-raw-data). Inputs of each
builder: [FIGURES_AND_TABLES.md](FIGURES_AND_TABLES.md).

## 2. Analysis map

Stages in execution order. "Shipped" outputs are in `results/`; the others are large intermediates written under
`GLIA_DATA_ROOT` or `results/` by a full re-run. The Slurm and shell wrappers (`*.sbatch`, `run_*.sh`) record how each
step was run (CPUs, memory, array layout); adapt partition names and node selection to your cluster. Their comments
name the original nodes (`gpu-01`, `gpu-03`), on which the data of each step were stored.

| Stage | Code | What it does | Main outputs |
|---|---|---|---|
| 0. Upstream preprocessing (original TBI analysis; unchanged) | `analysis/upstream/baseline_5study/` (`stage2`–`stage5`, `stage12`, `build_go_gmt.py`, `config.yaml`, run sheet) | QC, scVI integration, clustering, annotation and pseudobulk of the reprocessed TBI datasets (STARsolo quantification from SRA; workflow configuration in `config.yaml`) | annotated cell-level objects (not shipped) |
| | `analysis/upstream/expanded_8study/` (`m01`, `m02`, `m03`, `m05`, `m09`) | sample metadata and analysis strata; per-study QC/annotation/pseudobulk of count-matrix datasets (`m03` is reused unchanged for the comparator and perturbation datasets); orthologues | annotated objects, pseudobulk (not shipped) |
| | `analysis/upstream/contamination_v4/` | doublets, mixed-lineage cells, ambient-RNA estimates; clean pseudobulk variants | cell flags, `combined_counts_clean*.tsv.gz` (not shipped) |
| 1. Program scores (Stage 2) | `analysis/discovery_s2_programs/` | background-relative program scores (`programmes_curated.tsv` = Table S3) for every laboratory test (`01`, R); cross-laboratory summaries (`02`); prespecified follow-ups (`03`, `04`); post hoc temporal check (`05`) | `results/discovery_s2_programs/clean/sample_scores_curated.tsv.gz` (shipped) |
| 2. Second injury category (Stage 3) | `analysis/discovery_s3_comparators/` | download (`00`), processing with the unchanged upstream code (`01`), program and gene-level effects (`02`, R), TBI v ischemia meta-regression (`03`), stab-wound signature (`04`), prespecified questions (`05`), exploratory laboratory structure (`06`) | `category_meta_regression.tsv`, `gene_delta.tsv.gz`, `comparator_sample_metadata.tsv` (shipped) |
| 3. Cell states (Stage 4a, 4d) | `analysis/discovery_s4/cellstate/` | per-cell H and R scores (`01`); animal-level decomposition into within-stratum and composition parts (`02`); state occupancy over time (`03`); validation in two further TBI laboratories and capture checks (`04`) | `results/discovery_s4/cellstate/` and `results/discovery_s4/stage4d/cs_*` (shipped) |
| 4. Orthogonal layers (Stage 4b–4d) | `analysis/discovery_s4/{temporal,spatial,perturbation,translatome,proteomics,histology,human,assay}/`, shared `common.py`, `common_score.R`, downloads in `fetch/` | time course; Visium spot scores, lesion-distance readings, diffuse-injury and photothrombosis sections; perturbation contrasts; RiboTag and bulk RNA; proteomes and transcript–protein comparisons; flow cytometry; TMEM119 histology; human data; cells v nuclei | `results/discovery_s4/**` (shipped where read by figures or tables) |
| 5. Sensitivity analysis | `analysis/glia_sensitivity/01_decomposition_bootstrap.py` | animal-level bootstrap of the decomposition (not prespecified; Table S5e) | `results/glia_sensitivity/` (shipped) |
| 5b. Post-review sensitivity analyses (Stage 6) | `analysis/discovery_s6/` | alternative homeostatic scores from raw counts (`01`, cell-level inputs of stage 3); reactivity definitions, binning and continuous adjustment (`02`); score meaning, heterogeneity, leave-one-laboratory-out, assay boundary and dependency (`03`); reporting tables incl. the dataset flow (`04`); purity assumptions (`05`); report (`06`). Designed after peer review, when the effect direction was known (plan `docs/analysis_plans/stage6_post_review_analysis_plan.md`, committed before any run) | `results/discovery_s6/` (shipped where read by figures or tables; Tables S13–S15) |
| 6. Visualization exports | `analysis/glia_viz_prep/` | UMAPs, marker dot plots, compositions and per-sample values for Figures 1, 3, 4 and 6 (no inference) | `results/glia_viz/` (shipped, except the GEO images) |
| 7. Dataset registry | `analysis/dataset_registry/` | species, laboratories and publications from the repository records (`01`, network access); design table and single-species pooling check (`02`) | `metadata/repository_metadata.tsv`, `metadata/species_design_audit.tsv` (Table S1) |
| 8. Figures and tables | `figures/`, `supplementary_tables/` | see [FIGURES_AND_TABLES.md](FIGURES_AND_TABLES.md) | `figures/*/`, `supplementary_tables/` |

Lesion landmarks (inputs of `spatial/02`, `spatial/07` and Figure 5) are `results/discovery_s4/spatial/lesion_landmarks.tsv`
and `results/discovery_s4/stage4d/spatial_landmarks/GSE254161_lesion_landmarks.tsv`
([LESION_LANDMARKS.md](LESION_LANDMARKS.md)). `spatial/00`, `00b` and `06` draw image contact sheets and crops for marking;
they write third-party image content and their outputs must not be redistributed.

### Inputs of a full re-run that are not shipped

- Public data: [DATA_ACCESSIONS.md](DATA_ACCESSIONS.md) and the download definitions named there.
- Upstream intermediates of the original TBI analysis: annotated cell-level objects and per-cell flags
  (regenerate with `analysis/upstream/`). Shipped here so that stage 1 runs without them: the clean pseudobulk matrices
  and metadata (`results/contamination_v4/combined_counts_clean.tsv.gz`, `combined_counts_clean_amb.tsv.gz`,
  `combined_meta_clean.tsv`), `results/expanded_8study/meta/expansion_sample_metadata.tsv` and the replicated-marker table
  read by `proteomics/02_concordance.py` (`results/core_markers_v4/FINAL_markers_v4.tsv`). The GO gene-set file
  (`results/resources/go_bp_mouse.gmt`, used only for the secondary GO family of stage 1) is not shipped; it is rebuilt by
  `analysis/upstream/baseline_5study/build_go_gmt.py` from the MGI and Gene Ontology files.
- Comparator, perturbation and spatial intermediates (annotated objects, per-sample count matrices, spot tables of all
  sections) are regenerated by stages 2–4 from the public data.
- `discovery_s6/01` reads the cell-level objects of stage 3 (regenerated from the public data). The dataset-flow part of
  `discovery_s6/04` (Table S15c) also reads the author's internal dataset-search log and Stage 4 inventories, which are
  not distributed (they contain the names of repository contact persons); the resulting counts are shipped
  (`results/discovery_s6/s6_E1_dataset_flow.tsv`), and the Phase 1 inventory read by Figure S11 is shipped as
  `docs/analysis_plans/public_dataset_inventory.tsv` without its `lab_pi` column.
- `proteomics/05_transcript_protein.py` and `07_sorted_glia_px1.py` read small staged protein tables from `$DATA`
  (default `$GLIA_DATA_ROOT/staging/s4d/proteomics`); `05` takes the half-life covariate from `$HALFLIFE`
  (`results/discovery_s4/stage4d/reference/fornasiero2018_cortex_halflife.tsv`).

## 3. Conventions and terms in the code

- **Laboratory, not dataset, is the unit of independence**; the animal (pool, donor) is the unit of analysis.
- `v4` = the original TBI replication analysis; `D80`, `D81`, … = internal decision-log identifiers (log not
  distributed); `Stage 2`–`Stage 4d`, `Q6`–`Q17`, `S1`–`S7`, `TP1`–`TP6`, `PT1`, `PX1`, `TR1` = sections of the analysis
  plans in [analysis_plans/](analysis_plans/README.md).
- Program names (`homeo_microglia`, `dam_lipid`, …) are defined in `analysis/discovery_s2_programs/programmes_curated.tsv`;
  laboratory keys (`Jha_Pitt`, …) in `analysis/discovery_s4/common.py`.
- Seeds are fixed in the scripts that sample (UMAP subsamples, bootstrap).

## Verification of this snapshot

See [VERIFICATION.md](VERIFICATION.md).
