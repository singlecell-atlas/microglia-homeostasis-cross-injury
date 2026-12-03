# microglia-homeostasis-cross-injury

Analysis code, derived data, figures and supplementary tables for the study

> **Microglial homeostatic transcripts decline within activation states after traumatic and ischemic brain injury in
> mice** — Hongseok Ha (manuscript; not yet peer reviewed or published).

**Status.** Version 1.0.0, a pre-publication snapshot of the author's analysis repository at source commit
`02eb975` ([provenance/SOURCE_COMMIT](provenance/SOURCE_COMMIT)). No persistent identifier has been assigned to this
snapshot yet; when the archived version is published, its DOI is recorded in [CITATION.cff](CITATION.cff).
Original code is licensed under MIT; original derived results, figures, tables and documentation under CC BY 4.0;
third-party material keeps its own terms ([LICENSING.md](LICENSING.md), [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)).

## 1. Scientific question

Microglia lose expression of their homeostatic genes (for example *P2ry12*, *Tmem119*, *Cx3cr1*) after brain injury.
This study asks whether that loss is specific to traumatic brain injury (TBI), and whether it reflects a shift of
microglia into reactive states or a decline within comparable activation states. It reanalyses 37 public datasets
from 32 independent data-producing groups (single-cell and single-nucleus RNA-seq, spatial transcriptomics, bulk and
translatome RNA-seq, proteomics, flow cytometry and histology; mouse, rat and human):

- **Programs across injuries.** Background-relative program scores (Table S3) on animal-level pseudobulk profiles are
  compared between four TBI laboratories and five focal-ischemia laboratories by random-effects meta-regression
  (Figure 2; Table S4).
- **Cell-state decomposition.** Per cell, a homeostatic score (H) and a reactive score (R) are computed; the injured −
  control shift of H is decomposed into a within-stratum part (microglia of comparable R) and a composition part, with
  the animal as the unit (Figure 3; Tables S5a–e), and checked in two further TBI laboratories (Figure 4).
- **Orthogonal layers.** Time course, lesion-centred spatial profiles, perturbations, RiboTag translatome, sorted-cell
  proteomes, flow cytometry, histology and exploratory human data (Figures 4–6, S3–S7; Tables S6–S10).

Analysis plans for each stage after the original TBI analysis were committed before the respective data were opened
([docs/analysis_plans/](docs/analysis_plans/README.md)). Every principal number of the manuscript was checked
programmatically against the analysis outputs (Table S11, `metadata/claims_check.tsv`).

## 2. Relation to the earlier TBI analysis

The four discovery TBI datasets were processed, quality-controlled and annotated for an earlier cross-laboratory TBI
analysis by the same author, whose code and derived data are archived separately (Zenodo,
doi:[10.5281/zenodo.24366986](https://doi.org/10.5281/zenodo.24366986)). **That record is a different research object
and does not contain the analyses of this study.** This repository is self-contained for the present study: the
upstream preprocessing code it depends on is included under [`analysis/upstream/`](analysis/upstream) (no changes since
the commit archived in that record), and one result table of the earlier analysis is used as an input
(`results/core_markers_v4/tiers_by_celltype.tsv`, Figure S1; byte-identical to the archived copy).

## 3. Repository map

| Path | Content |
|---|---|
| `analysis/` | analysis code, one directory per analysis stage ([docs/REPRODUCE.md](docs/REPRODUCE.md#analysis-map)) |
| `figures/` | one package per figure (`Fig1`–`Fig6`, `FigS1`–`FigS7`): script `FigN.py`, rendered `FigN.pdf` and `FigN.png` (600 dpi), panel source data `FigN_data_<panel>.tsv`; `Data_S1_index.tsv` (panel → script → inputs) and `Data_S1_README.txt` describe the panel files, which are the Data S1 source data of the article; shared `fcommon.py`, vendored style module `figstyle.py` with profile `figstyle.toml`, wrapper `render_all.sh` |
| `supplementary_tables/` | Tables S1–S12 as TSV files (one per table or sub-table) and the workbook `Tables_S1-S12.xlsx`; builder `build_supp_tables.py` |
| `results/` | derived result files read by the figure scripts and the table builder (about 136 MB); directory names are those of the analysis stages |
| `metadata/` | dataset registry and design table (Table S1 source), sample metadata, claims register (Table S11 source), evidence matrix (Table S12 source) |
| `docs/` | [REPRODUCE.md](docs/REPRODUCE.md), [ENVIRONMENT.md](docs/ENVIRONMENT.md), [FIGURES_AND_TABLES.md](docs/FIGURES_AND_TABLES.md), [DATA_ACCESSIONS.md](docs/DATA_ACCESSIONS.md), [LESION_LANDMARKS.md](docs/LESION_LANDMARKS.md), [analysis plans](docs/analysis_plans/README.md) |
| `environment/` | container recipes and package inventories; exact Python packages used for figures and tables |
| `external/` | how to obtain the two third-party GEO images needed to redraw Figure 5 (not distributed) |
| `provenance/` | `SOURCE_COMMIT` and `mapping.tsv`: origin, SHA-256 before and after export, and transformation of every file |

## 4. Regenerate the figures and supplementary tables (minutes, no raw data)

Requirements: Python 3.12 with the packages in [environment/figure_python_packages.txt](environment/figure_python_packages.txt)
(numpy, pandas, scipy, matplotlib, pillow and openpyxl are the ones imported) and the Arial TrueType fonts (not
distributed; the figure scripts stop rather than substitute a font). Run from the repository root:

```bash
external/fetch_gse313407_images.sh                     # only for Figure 5 (third-party images from GEO; checksums verified)
GLIA_FIGURE_OUTPUT_DIR=$PWD/regenerated/figures figures/render_all.sh
GLIA_TABLE_OUTPUT_DIR=$PWD/regenerated/tables python3 supplementary_tables/build_supp_tables.py
```

Without the output variables the builders overwrite the shipped files. For this snapshot all 63 regenerated panel
source-data files and all 18 table TSV files were byte-identical to the shipped ones
([docs/REPRODUCE.md](docs/REPRODUCE.md#verification-of-this-snapshot)).

## 5. Reproduce the analyses from public data (cluster)

The upstream steps need the public datasets (about 95 GB of downloads and processed objects in the original run,
including SRA reads of the reprocessed TBI datasets), the Apptainer images of [docs/ENVIRONMENT.md](docs/ENVIRONMENT.md) and a Slurm-type batch system. Order,
inputs and outputs: [docs/REPRODUCE.md](docs/REPRODUCE.md). The upstream steps were run once to produce `results/`;
they were **not** re-run for this snapshot.

## 6. Provided, and not provided

- **Provided:** all analysis code of this study and the upstream preprocessing it depends on; the derived results read
  by the figures and tables; the rendered figures with panel source data; Tables S1–S12; analysis plans; dataset registry;
  container recipes and package lists.
- **Not provided:** raw or downloaded data (public at GEO/SRA, PRIDE, Zenodo and Figshare;
  [docs/DATA_ACCESSIONS.md](docs/DATA_ACCESSIONS.md)); large intermediates (cell-level objects and pseudobulk matrices);
  third-party images (the GEO tissue images of Figure 5b,c, image crops used for lesion marking); the manuscript,
  supporting-information text and submission documents; internal review records and decision logs. Code comments
  refer to internal decision identifiers (`D80` etc.) and analysis-plan sections; the plans are included, the decision
  log is not.

## 7. Figure 5 and lesion landmarks

Figure 5b,c reproduce two H&E images of GEO GSE313407 (Kounelis-Wuillaume et al., *J Neurotrauma* 2026;43:461–484,
doi:10.1177/08977151251390528), which the source authors published under CC BY 4.0 as their Supplementary Figures 1
and 2; the higher-resolution GEO files of the same images were used after their identity with the published images was
verified. The rendered `figures/Fig5/Fig5.pdf`/`.png` therefore contain third-party material under CC BY 4.0
(attribution in [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md#figure-5b-c-he-images)); the image files themselves are not
distributed. Lesion centres of the spatial analyses were placed initially with AI assistance on the deposited tissue
images before expression data were read; the author later approved the 27 saved coordinates without changing them.
That approval did not independently adjudicate the confidence grades or the 14 unmarked rows, no pathology review was
performed, and no spatial analysis was re-run because of it ([docs/LESION_LANDMARKS.md](docs/LESION_LANDMARKS.md)).

## 8. AI assistance

Claude Code (Anthropic; Claude Opus and Fable models; 2026) was used under the author's direction to write and run
analysis and figure code, to place the spatial lesion landmarks initially, and to check literature and dataset records;
the author reviewed this work and takes responsibility for it. No AI prompts, transcripts or review records are
included in this repository.

## 9. Citation and licence

Cite the article once published and this archived version ([CITATION.cff](CITATION.cff)). Please also cite the
data-producing studies ([docs/DATA_ACCESSIONS.md](docs/DATA_ACCESSIONS.md)). Licences: [LICENSING.md](LICENSING.md).

Author: Hongseok Ha (ORCID [0000-0002-0923-9187](https://orcid.org/0000-0002-0923-9187)), Department of Genomic
Medicine, Biomedical Research Institute, Seoul National University Hospital, Seoul, Republic of Korea.
