# Lesion landmarks of the spatial analyses

Distance-from-lesion readings (Figure 5h, Figure S5, Table S9) use a lesion centre ("landmark") per injured Visium
section. The landmarks are stored in two files and are used unchanged by the analyses and figures:

| File | Dataset | Coordinates |
|---|---|---|
| `results/discovery_s4/spatial/lesion_landmarks.tsv` | GSE313407 (CCI; H&E images) | `x_frac`, `y_frac`: fractions of the hires image width/height |
| `results/discovery_s4/stage4d/spatial_landmarks/GSE254161_lesion_landmarks.tsv` | GSE254161 (photothrombosis; fluorescence images) | `x_hires`, `y_hires`: hires-image pixels |

## How they were made

- Landmarks were placed initially with AI assistance on the deposited tissue images, **before any expression file was
  read**, with the GEO group labels visible, and were committed to the version-controlled analysis repository. Each
  saved landmark carries a confidence grade (`clear` or `probable`) and a short note.
- Sham sections received a pseudo-centre at the mean relative position of the injured centres (no saved coordinate).
- The sections shown in Figure 5b,c were chosen by a rule fixed before expression maps were drawn.

## Author approval (3 December 2026)

- The review form covers 41 rows: 28 injured and 6 sham GSE313407 sections and 7 GSE254161 entries.
- **27 rows carry a saved coordinate** (22 GSE313407, 5 GSE254161; 10 + 2 graded `clear`, 12 + 3 graded `probable`).
  The author approved these 27 existing coordinates as a set, without moving any point.
- **14 rows have no saved coordinate:** 6 GSE313407 injured sections graded `none`, 6 GSE313407 shams, 1 uninjured
  GSE254161 section (`none`) and 1 excluded GSE254161 section (deleter mouse).
- The approval **did not independently adjudicate the confidence grades or the 14 unmarked rows.** No independent
  pathology review was performed.
- The coordinates did not change, so **no spatial analysis or figure was re-run** because of the approval; the shipped
  spatial results are those computed with the original landmarks.

The images used for marking (contact sheets and crops; `analysis/discovery_s4/spatial/00_lesion_sheets.py`, `00b_lesion_crops.py`,
`06_isc_landmark_sheets.py`) are third-party material and are not distributed.
