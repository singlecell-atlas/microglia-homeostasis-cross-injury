# Verification of this snapshot

Checks run on 3 December 2026 on the exported tree, before archiving, by the exporter's verification script (kept in
the author's analysis repository with the exporter). The tree contains 350 files (about 215 MB).

## Provenance and integrity

- Every file except `provenance/mapping.tsv` and `provenance/SOURCE_COMMIT` has a row in `provenance/mapping.tsv`.
- For every row, the SHA-256 of the published file was recomputed and matched, and the SHA-256 of the source was
  re-derived from the source commit (code, rendered figures, panel data, tables), from disk (derived results), from the
  vendored module or from the authored documentation, and matched. Files marked `copied unchanged` are byte-identical
  to their source.
- Python files parse; shell and Slurm wrappers pass `bash -n`; R files parse in the Bioconductor image.

## Regeneration from this tree (scratch copy, Python environment of `environment/figure_python_packages.txt`)

| Output | Result |
|---|---|
| `external/fetch_gse313407_images.sh` | downloaded the four GEO files from NCBI; all four SHA-256 checksums matched |
| 13 figures (`figures/render_all.sh`) | ran without error |
| 63 panel source-data files | 63/63 byte-identical to the shipped files |
| 13 PNG files (600 dpi) | 13/13 pixel-identical |
| 13 PDF files | 13/13 identical except the embedded creation and modification timestamps |
| 18 table TSV files (`supplementary_tables/build_supp_tables.py`) | 18/18 byte-identical |
| `Tables_S1-S12.xlsx` | cell values identical in all 19 sheets (file bytes differ by the workbook's internal timestamps) |

The upstream analyses (stages 0–7 of [REPRODUCE.md](REPRODUCE.md#2-analysis-map)) were not re-run for this snapshot;
their outputs in `results/` are the files produced by the original runs.

## Content checks

- No image files other than the 13 rendered figure PNGs; no PDFs other than the 13 rendered figures; no office documents
  other than the table workbook; no raw-data formats or archives; no GEO tissue-image or scale-factor files, image crops or
  publisher documents.
- No manuscript text, cover letter, review or decision records, AI prompts or transcripts, ESP records or Zotero data.
- No credentials or secret patterns; no personal e-mail addresses or home-directory paths. The verbatim analysis plans
  contain node-local data paths of the original cluster (no personal information); they are left unedited on purpose
  ([analysis_plans/README.md](analysis_plans/README.md)).
- No file larger than 50 MB (largest: `results/discovery_s4/cellstate/cells/GSE269748.tsv.gz`, 27 MB).
- All relative links in the Markdown files resolve.
- `CITATION.cff`: title, ORCID, affiliation, version 1.0.0 and repository URL as intended; no DOI or release date
  (none has been assigned yet). Version labels are consistent (1.0.0). The DOI of the earlier, separate TBI archive
  appears only where that record is described as related work.
