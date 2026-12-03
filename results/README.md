# Derived results

Derived files read by the figure scripts and the table builder (traced; see `docs/FIGURES_AND_TABLES.md`), plus the
stage-1 inputs and a few small tables listed in `docs/REPRODUCE.md`. Directory names are those of the analysis stages:

| Directory | Produced by |
|---|---|
| `discovery_s2_programs/` | `analysis/discovery_s2_programs/` |
| `discovery_s3_comparators/` | `analysis/discovery_s3_comparators/` |
| `discovery_s4/` (`cellstate/`, `spatial/`, `temporal/`, `perturbation/`, `proteomics/`, `assay/`, `human/`, `stage4c/`, `stage4d/`) | `analysis/discovery_s4/` (`stage4c/`, `stage4d/` hold outputs of the addenda and of Stage 4d) |
| `glia_sensitivity/` | `analysis/glia_sensitivity/` |
| `glia_viz/` | `analysis/glia_viz_prep/` (the GEO tissue images are not included; see `external/`) |
| `contamination_v4/`, `expanded_8study/meta/`, `core_markers_v4/` | upstream steps of the original TBI analysis (`analysis/upstream/`) |

All values derive from public datasets ([docs/DATA_ACCESSIONS.md](../docs/DATA_ACCESSIONS.md)); third-party terms in
[THIRD_PARTY_NOTICES.md](../THIRD_PARTY_NOTICES.md).
