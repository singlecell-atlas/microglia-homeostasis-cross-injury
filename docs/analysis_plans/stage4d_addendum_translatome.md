---
title: "Stage 4d addendum TR1: microglial ribosome-bound mRNA after stroke (GSE225110; GSE232244 secondary) and healthy-brain turnover context"
date: 2026-11-30
decision: D82
status: pre-specified. Written from GEO metadata only (titles, characteristics, file formats), before any expression file is downloaded.
---

# Addendum TR1

## Why
**Two open questions.**
1. Is the dissociated-cell microglial homeostatic transcript loss also present in **in vivo ribosome-bound mRNA** obtained
   without tissue dissociation? This tests a dissociation or isolation artefact.
2. Does the mRNA that is actually on ribosomes fall?
   - **If it falls** while protein in sorted microglia does not (24 h, 30 d), the dissociation is downstream of translation
     input. That is consistent with protein persistence or slow turnover, not translational compensation.
   - **If ribosome-bound homeostatic mRNA does not fall**, translation could sustain protein despite lower total transcript.

The inventory is `stage4d_inventory_turnover_translatome.tsv`.

## Data
**GSE225110** (Buckwalter, Stanford; PMID 37067534):
- Cx3cr1-CreER;RiboTag microglia IP (RSEM per sample) after stroke or sham, at 4 h and 3 d, both sexes.
- Whole-brain inputs exist but are **not** microglial input, so input enters only an IP-enrichment check.
- Independent of every laboratory used so far.
- The astrocyte RiboTag arms (same series) are used secondarily for the astrocyte programmes.

**GSE232244** (Kriz, Laval; CD11b-TRAP, stroke 24 h vs control, 3 v 3, Affymetrix):
- Secondary, used only if the deposited table holds per-sample values.
- CD11b also captures infiltrating myeloid cells.

## Processing
- Expected counts → CPM.
- Genes with CPM ≥ 1 in ≥ 3 samples of the comparison.
- log2(CPM + 1).
- Programme score = mean of the programme genes minus the bin-matched background: 20 bins from sham means, curated genes
  excluded, ≥ 4 genes. This is the same rule as Addendum P, applied to RNA.
- Two-group animal-level t: stroke − sham within time point.
- **Sensitivity:** sex-adjusted OLS (stroke + sex).

## Positive controls (assay validity)
- **(a)** IP enrichment: microglia-enriched genes (definition as `06_tp_purity.py`) higher in IP than in the whole-brain
  inputs of the same time point (median log2 IP/input > 1).
- **(b)** Injury response: at 3 d, DAM/lipid **or** IFN programme stroke − sham with CI > 0.
- **If (a) or (b) fails, the arm is uninformative.**

## Primary quantity and readings
**Microglia IP, 3 d, homeostatic programme, stroke − sham:**
- **"ribosome-bound homeostatic mRNA reduced":** upper CI < 0;
- **"not reduced":** lower CI > −0.5;
- **otherwise:** inconclusive.

**Secondary:**
- 4 h (the same reading);
- per-gene effects for the 15 homeostatic genes;
- DAM, IFN, NF-κB and MHC-II programmes;
- astrocyte IP: astrocyte pan-reactive and astrocyte homeostatic (3 d).

**Interpretation (descriptive across cohorts):**

| Ribosome-bound homeostatic mRNA | Sorted-microglia protein | Interpretation |
|---|---|---|
| Reduced | Not reduced | Supports translation-input loss without protein loss over the window: protein persistence/lag, not translational compensation |
| Not reduced | Not reduced | The total-mRNA loss in dissociated cells is not reflected on ribosomes. This points to dissociation-dependent or non-ribosomal transcript changes |

Both are cross-cohort comparisons.

## Healthy-brain turnover (context, from `stage4d_inventory_turnover_translatome.tsv`)
- **Fornasiero 2018** in vivo cortex half-lives enter TP5 as the HALFLIFE covariate (genome-wide correlation with
  attenuation).
- **The homeostatic-vs-matched half-life test (stage4d §3) is not readable:** fewer than 4 homeostatic proteins have values
  (Hexb; P2ry12 low confidence). This is recorded as not readable, not as a negative result.
- No microglia-specific in vivo half-lives exist publicly.
