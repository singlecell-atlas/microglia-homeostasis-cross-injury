---
title: "Stage 4d addendum PT1: per-cell P2Y12 protein time course (flow), chronic sorted microglia, human chronic TBI snRNA, TMEM119 histology"
date: 2026-11-30
decision: D82
status: pre-specified. Written from repository metadata only (file listings, column descriptions), before any data file is downloaded.
---

# Addendum PT1

Inventories: `stage4d_histology.tsv`, `stage4d_human.tsv`, `stage4d_spatial.tsv`, `stage4d_temporal.tsv`. No new eligible
spatial set was found (stage4d §6 closes after GSE254161).

## 1. Zenodo 10.5281/zenodo.5590207: rat CCI flow cytometry, 3 h, 1 d, 2 d, 7 d, 14 d, 21 d and 28 d (CC BY 4.0)
**Design** (from the record description):
- per time point, 24 CSV event tables;
- 2 panels × {CCI, sham} × {ipsilateral, contralateral} × (presumably) 3 animals.

**Channels:**
- F7 CD11b;
- F11 CD45;
- F8 P2Y12 (both panels);
- F10 CD86 (panel A) or RT1B/MHC-II (panel B);
- F9 dye (viability);
- F0–F3 scatter.

**Unit:** the animal (one CSV per animal × side × panel). If files cannot be assigned to group, side, panel and animal from
their names, the time point is excluded.

**Gating** (fixed here; identical for every file; asinh transform with cofactor 150 on fluorescence):
1. Singlets: FSC-H/FSC-A within ±20% of the file median.
2. Viable events: dye below the file median + 3 × MAD.
3. CD11b+: CD11b above the 2-component Gaussian-mixture split of the pooled sham-ipsilateral events of that time point and
   panel.
4. Microglia: among CD11b+ events, CD45 ≤ the 99th percentile of CD45 in pooled sham-ipsilateral CD11b+ events.
   "CD45-high" = above that threshold (infiltrating myeloid cells).

**Per animal:**
- median asinh P2Y12 in microglia (primary per-cell protein measure);
- fraction of microglia P2Y12-low (below the 5th percentile of pooled sham-ipsilateral microglia);
- median CD86 (panel A) or RT1B (panel B);
- CD45-high fraction of CD11b+ events.

**Primary contrast.** CCI-ipsilateral − sham-ipsilateral, per time point and panel; two-group t (df = n − 2).
- Panels A and B measure the same P2Y12 in the same animals' tissue split, so they are averaged per animal when both exist.
- **Secondary contrast:** CCI ipsilateral − CCI contralateral (paired by animal if identifiable).

**Positive control** (per time point): CD45-high fraction CCI-ipsi − sham-ipsi > 0, with CI excluding 0, at ≥ 1 of 1 d, 2 d
or 7 d. If none passes, the dataset is uninformative.

**Readings** (per time point; units: asinh difference; the margin is pre-set at 0.25 asinh units, about 25% intensity):
- **"per-cell P2Y12 reduced":** upper CI < 0;
- **"not reduced":** lower CI > −0.25;
- **otherwise:** inconclusive.

**Time pattern** (descriptive):
- **reduced only at ≥ 2–7 d after an early 1 d transcript loss →** consistent with lag;
- **reduced from 3 h–1 d →** fast protein loss (against persistence);
- **never reduced →** consistent with persistence or uncoupling.

## 2. GSE283556: sorted microglia, whole brain, 8 months after CCI vs sham (Ccr2-creER;Ai14; Altos Labs), 12 v 12
- Bulk RNA-seq counts.
- Programme scores (same rule as TR1).
- Microglial homeostatic, DAM, IFN, MHC-II and NF-κB programmes, TBI − sham.
- Temporal reading for chronic persistence: **"sustained"** if CI excludes 0 with |effect| > 0.5; **"recovered"** if within
  ±0.5.
- Microglia fraction only; MDM samples are not used. If the microglia/MDM label or the injury label is not resolvable from
  metadata, the dataset is excluded.

## 3. GSE294775: human orbitofrontal cortex snRNA, chronic TBI 7 v control 7 (open; same consortium paper)
- Microglia identified from the authors' metadata labels if present. Otherwise use the v4 marker panel on a donor-level
  pseudobulk of nuclei with P2RY12/CX3CR1/CSF1R-positive clusters; the method is recorded at run time.
- Donor-level pseudobulk; microglial homeostatic, DAM, IFN, MHC-II and NF-κB programme scores; TBI − control, two-group t.
- **Reading:** "homeostatic transcripts reduced" (upper CI < 0); "not reduced" (lower CI > −0.5); otherwise inconclusive.
- **Interpretation:** a chronic human snRNA test. A null is expected under both acute-and-recovering and snRNA-insensitive
  scenarios, so a null is weak evidence.

## 4. Mercurio et al. 2022 (Figshare 10.6084/m9.figshare.16952875): CCI 4 d and 7 d, TMEM119
- **Western blot** (per animal, n = 4): tissue-level TMEM119, CCI − sham. **Abundance-confounded** (measure class "tissue
  level").
- **Per-cell immunofluorescence (Fig 3C):** values without animal identifiers. Descriptive only; no inferential statistics
  (pseudoreplication).
