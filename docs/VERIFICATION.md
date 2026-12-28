# Verification of this snapshot

Checks run on 28 December 2026 on the exported tree of version 1.1.0, before archiving, by the exporter's verification
script (kept in the author's analysis repository with the exporter). The tree contains 426 files (about 220 MB).

## Provenance and integrity

- Every file except `provenance/mapping.tsv` and `provenance/SOURCE_COMMIT` has a row in `provenance/mapping.tsv`
  (424 rows: 319 copied unchanged, 105 transformed as described in [provenance/README.md](../provenance/README.md)).
- For every row, the SHA-256 of the published file was recomputed and matched, and the SHA-256 of the source was
  re-derived from the source commit (code, rendered figures, panel data, tables), from disk (derived results), from the
  vendored module or from the authored documentation, and matched. Files marked `copied unchanged` are byte-identical
  to their source.
- Python files parse; shell and Slurm wrappers pass `bash -n`.

## Regeneration from this tree (scratch copy, Python environment of `environment/figure_python_packages.txt`)

| Output | Result |
|---|---|
| `external/fetch_gse313407_images.sh` | downloaded the four GEO files from NCBI; all four SHA-256 checksums matched |
| 17 figures and the graphical abstract (`figures/render_all.sh`) | ran without error |
| 77 panel source-data files | 77/77 byte-identical to the shipped files |
| 18 PNG files (600 dpi) | 18/18 pixel-identical |
| 18 PDF files | 18/18 identical except the embedded creation and modification timestamps |
| 36 table TSV files (`supplementary_tables/build_supp_tables.py`) | 36/36 byte-identical |
| `Tables_S1-S15.xlsx` | cell values identical in all 37 sheets (file bytes differ by the workbook's internal timestamps) |

The upstream analyses (the stages of [REPRODUCE.md](REPRODUCE.md#2-analysis-map), including the post-review stage 6)
were not re-run for this snapshot; their outputs in `results/` are the files produced by the original runs.

## Comparison with version 1.0.0

All 63 panel source-data files, all 94 result files, all 66 analysis scripts and Tables S1–S10 of version 1.0.0 are
byte-identical in this version. Tables S11 (claims register) and S12 (evidence matrix wording) changed; 14 panel
source-data files, 20 result files, 6 analysis scripts and 18 table files were added.

## Content checks

- No image files other than the 18 rendered figure PNGs; no PDFs other than the 18 rendered figures; no office documents
  other than the table workbook; no raw-data formats or archives; no GEO tissue-image or scale-factor files, image crops or
  publisher documents.
- No manuscript text, cover letter, review or decision records, AI prompts or transcripts, ESP records or Zotero data.
  The stage-6 analysis plan is named `stage6_post_review_analysis_plan.md`; it is an analysis plan, not a review record.
- No credentials or secret patterns; no personal e-mail addresses or home-directory paths. The verbatim analysis plans
  contain node-local data paths of the original cluster (no personal information); they are left unedited on purpose
  ([analysis_plans/README.md](analysis_plans/README.md)). The `lab_pi` column of the Phase 1 dataset inventory was
  removed because it names repository contact persons.
- No file larger than 50 MB (largest: `results/discovery_s4/cellstate/cells/GSE269748.tsv.gz`, 27 MB).
- All relative links in the Markdown files resolve.
- `CITATION.cff`: title, ORCID, affiliation, version 1.1.0 and repository URL as intended; no DOI or release date (the
  version DOI of 1.1.0 is assigned when it is archived). Version labels are consistent (1.1.0; the README names 1.0.0
  only as the previous version, with its DOI and the concept DOI). The DOI of the earlier, separate TBI archive appears
  only where that record is described as related work.
