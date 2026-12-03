---
title: "Stage 4d addendum PX1: later-time and secondary sorted-glia proteomes (PXD067584, PXD045168)"
date: 2026-11-30
decision: D82
status: pre-specified. Written after the metadata search (file names only), before any quantitative file is downloaded.
---

# Addendum PX1

**Search outcome.** The metadata search is recorded in `stage4d_inventory_proteomics.tsv`. **No sorted-microglia proteome
exists after focal TBI or adult focal ischaemia at 3–14 d with a sham.** Two eligible sets remain:

## 1. PXD067584: CCI 30 dpi, isolated ipsilateral microglia and astrocytes (Patel/Stevens, USF; 10.3390/cells14171304)
**Key.** From the raw file names (`PB_SA_<age>Sham_Ipsi_n`, `<age>TBI_Ipsi_n`, `<age>TBI_Exo_Ipsi_n`; astrocytes
`PB_SA_Ast_<age>mo_...`):
- 5 animals per group per age (3, 15, 20 months).
- `TBI` without `Exo` is the vehicle (PBS) arm.
- The EV-treated arm (`Exo`) is **not** used; it is a treatment.
- If the DIA-NN matrix columns cannot be mapped unambiguously to these names, the dataset is excluded.

**Processing.** As Addendum P / 4c-2:
- DIA-NN `pg_matrix` → log2, median-centred;
- complete case within each comparison;
- programme scores with the 20-bin background (bins from sham means; curated genes excluded; ≥ 4 proteins);
- two-group animal-level t (df = n − 2).

**Primary.** Microglia, 3 months, TBI-vehicle − sham, microglial homeostatic programme. Readings (stage4d §2):
- **protein loss:** upper CI < 0;
- **no loss:** lower CI > −0.5;
- **otherwise:** inconclusive.

**Interpretation rule.** The time-matched transcript state comes from the only CCI time course with ≥ 28 d:
- GSE271769, 28 d, microglial homeostatic still reduced at cell level (H −0.70; Stage 4a);
- the programme-level temporal reading for the homeostatic programme at 28 d (`temporal_readings.tsv`).

| Transcript at about 30 d | Protein reading | Interpretation |
|---|---|---|
| Still reduced | Protein loss | Consistent with lag (protein follows transcript later) |
| Still reduced | No loss | Against a simple lag over 30 d (persistent dissociation) |
| Recovered | Any | Lag cannot be judged |

Different laboratories and different CCI parameters apply throughout.

**Secondary analyses.**
- 15 and 20 months (same readings).
- DAM, IFN, MHC-II, complement and proliferation programmes.
- Per-protein homeostatic effects.
- **Purity shift:** median protein effect of non-curated microglia-enriched genes (definition as `06_tp_purity.py`, now
  pre-specified) and the purity-corrected homeostatic effect.
- **Astrocytes (3 months primary):** astrocyte homeostatic and astrocyte pan-reactive programmes, with the same readings for
  homeostatic loss.

**TP1–TP4.** Against the TBI transcript reference (acute laboratories). This is labelled time-mismatched (30 d protein vs
1–7 d transcripts) and is descriptive only.

## 2. PXD045168: neonatal rat hypoxia–ischaemia, 72 h, MACS CD11b/c microglia (Baud, Inserm/Geneva; 10.1186/s12974-024-03022-w)
**Key.** Raw names `Microgli_S_1..5` (sham) and `Microgli_HI_6..10` (HI, untreated). Treatment arms (HT, Sild, SildHT) are
not used.

**Status.** Secondary or sensitivity only:
- neonatal P10 rat;
- one deposited hemisphere, presumed ipsilateral;
- CD11b/c also captures infiltrating myeloid cells.

**Quantities.** Same as PX1 §1 primary and purity, HI − sham (5 v 5). **Rat gene symbols** are mapped to mouse symbols by
case-insensitive symbol identity only.

**Exclusion.** If `Results.zip` lacks a per-sample protein matrix with columns mappable to the raw names, the dataset is
excluded.

**Interpretation.** A "protein loss" result at 72 h in this set would indicate that homeostatic proteins can fall within 3 d of
ischaemic injury. "No loss" would extend the 24 h finding to 72 h, in a developmental model.
