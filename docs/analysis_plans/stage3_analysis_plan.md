# Stage 3 analysis plan: TBI versus focal ischaemia and penetrating injury (pre-specified)

Written 2026-11-29, decision D80. It was written **before** any comparator count matrix was opened. The fetch job
(`src/analyses/discovery_s3_comparators/00_fetch.sh`, Slurm 10321) only writes files to gpu-03.
- Code: `src/analyses/discovery_s3_comparators/`.
- Results: `results/discovery_s3_comparators/`.
- Comparator data: node-local on **gpu-03**, `/data/local/projects/P0003-tbi-scrna/comparators/` (raw processed matrices,
  QC, annotation). Only pseudobulks and results return to the workspace.

The TBI side is unchanged: the four acute laboratories and the Stage 2 programme effects
(`results/discovery_s2_programs/{clean,clean_amb}/effects_curated.tsv.gz`). Nothing in v4 or Stage 2 is recomputed.

## 1. Comparator eligibility (fixed rules)
Rules:
- mouse;
- whole-tissue sc/snRNA-seq without lineage sorting;
- sham or naive controls from the same study;
- ≥ 2 independent biological replicates per arm (animals, or pools of animals; a pool counts as one replicate);
- processed counts per library deposited;
- the arm used is untreated, wild-type or vehicle.

Acute window ≤ 3 d.

| Lab (label) | Accession | Model, tissue | Arm used (n) | Primary contrast | Assay | Status |
|---|---|---|---|---|---|---|
| Hao (`Hao_GSE174574`) | GSE174574 (Zheng 2022 JCBFM, 10.1177/0271678X211026770) | MCAO, brain, 24 h; 6–8 wk | sham 3, MCAO 3 | MCAO − sham | 10x scRNA | eligible |
| Lv, Nanchang (`Lv_GSE245386`) | GSE245386 (Ruan 2023 J Neuroinflammation, 10.1186/s12974-023-02941-4) | tMCAO 1 h / 24 h reperfusion, left hemisphere; male 8–10 wk | WT sham 3, WT MCAO 2 (Lrg1-KO arms not used) | MCAO − sham | 10x scRNA | eligible. Its Fig. 1 reuses GSE174574, but the WT libraries are its own. Overlap is checked by barcode identity before use |
| Dong (`Dong_GSE332910`) | GSE332910 (Zhang 2026 Adv Sci, 10.1002/advs.77547) | tMCAO/R, ipsilateral striatum, frozen nuclei; 0 h, 24 h, 7 d, 14 d | sham 3, each time 3 | 24 h − sham (design with all times) | DNBelab C snRNA | eligible; the only snRNA comparator |
| Zhang W (`ZhangW_GSE349751`) | GSE349751 (Jiang 2026 Adv Sci, 10.1002/advs.78768) | dMCAO, peri-infarct cortex, 3 d (GEO and Methods; one Results sentence says 24 h); male | sham 3 pools, vehicle 3 pools (10 mice each); YZD-27 arm not used | vehicle − sham | 10x scRNA (one aggregated h5) | eligible (pools; window edge) |
| Li P, Renji (`LiP_GSE319066`) | GSE319066 (unpublished) | tMCAO, brain, 1 d and 3 d; Ms4a3-creERT2;Ai14 reporter, no sorting | sham 2, 1 d 2, 3 d 2 | 1 d − sham (design with both times) | BD Rhapsody | eligible **if** non-myeloid cell types are captured at normal proportions. Checked at QC before any contrast: astrocytes, oligodendrocytes and endothelium must each be ≥ 2% of cells in shams. Otherwise the dataset is restricted to microglia |
| Ninkovic (`Ninkovic_GSE226207`) | GSE226207 (Koupourtidou 2024 Nat Commun, 10.1038/s41467-024-46625-w) | cortical stab wound, 3 and 5 dpi; male | intact 5, 3 dpi CTRL 2, 5 dpi CTRL 3 (inhibitor arms not used) | 3 dpi − intact | 10x scRNA | eligible as **penetrating mechanical injury** (1 lab; descriptive) and as the source of the stab-wound signature (§4 Q8) |

Excluded, with reasons in `public_dataset_inventory.tsv`:
- one library per arm: GSE142445, GSE227651, GSE197731, GSE233813, GSE326241 and others;
- lineage-sorted: GSE225948, GSE240368, GSE189432 and others;
- no control: GSE291902;
- outside the window: GSE261494 (14 d) and GSE254162.

Five ischaemic laboratories are therefore available for the acute window. All are Chinese laboratories with mixed models
(proximal transient, distal permanent).

## 2. Processing (reused, not new)
- **Per study:** QC, clustering, marker-panel annotation and the Unknown gate run **unchanged**:
  `src/expanded_8study/m03_study_pipeline.py`, imported with its data root redirected to the comparator root.
- **Cleaning:** scrublet doublets and ambiguous cells removed, plus ambient subtraction. This is the `clean` and `clean_amb`
  logic of `src/analyses/contamination_v4/01_cells.py`, run unchanged with the paths redirected. The ambient profile is
  approximated by all cells of the sample, as for the added v4 studies.
- **Pseudobulk:** sample × cell type, ≥ 10 cells; GSE349751 libraries are split by the aggregation table.
- **Gates:**
  - a dataset failing the annotation gate (> 30% Unknown, or < 70% panels usable) is reported and excluded;
  - no parameter is tuned to make a dataset pass.

## 3. Common estimands
- **Programme effect, per laboratory × cell type × programme:**
  - identical to Stage 2: background-relative score, expression bins from the laboratory's controls, linear-model contrast,
    SE, residual df;
  - the curated programmes are unchanged;
  - data-driven identity sets for comparator laboratories come from the **v4 TBI controls of all four primary laboratories**,
    so they are independent of every comparator.
- **Major cell types:** microglia, astrocytes, oligodendrocytes, OPC, endothelium, pericytes, neurons (pan).
  - Infiltrating immune cells are excluded, as in Stage 2.
  - A cell type is not estimated in a laboratory with < 2 replicates per arm having ≥ 10 cells.
- **Category summaries:** TBI (4 labs) and ischaemia (up to 5 labs), each a DL random-effects mean with the Hartung–Knapp
  interval.
- **Primary between-category estimand:** Δ = ischaemia mean − TBI mean.
  - Estimated by random-effects meta-regression (`effect ~ category`).
  - τ² by the method of moments (DL extension); Hartung–Knapp SE with k − 2 df.
  - BH over all programme × cell-type Δ tests of the curated family.
- **Gene-level Δ (secondary):**
  - per-laboratory edgeR quasi-likelihood log2 fold changes, using the same design rules;
  - the same meta-regression per gene × cell type, with BH within cell type;
  - reported as concordance: the correlation of category means, and sign agreement of the v4 replicated responses against a
    background of expression-matched non-replicated genes.

## 4. Questions, predictions, criteria

**Q6 (Direction A). Shared core.** Is the acute TBI glial programme set also induced by focal ischaemia?
- **Shared:** both category means have the same sign with HK 95% intervals excluding 0, *and* the same sign in ≥ 3 of 5
  ischaemic laboratories.
- **Similar within bounds:** the 95% interval of Δ lies within ±0.5 log2. This is reported separately, because non-significant
  Δ is not evidence of similarity.
- **Falsification of a shared core:** the microglial NF-κB/cytokine, DAM and proliferation programmes and the astrocyte
  pan-reactive programme fail the shared criterion.

**Q7 (Direction A). Injury-selective responses.** Which programmes differ between categories?
- **Criterion (all required):**
  1. BH q < 0.05 for Δ;
  2. the sign of Δ is unchanged under leave-one-laboratory-out (every laboratory of either category);
  3. the sign is unchanged in the **scale-normalised** sensitivity analysis;
  4. the sign is unchanged in `clean_amb`.
- **Scale normalisation:** each laboratory's effects are divided by its root-mean-square effect over all curated programme ×
  major cell type estimates. This addresses dilution: whole hemispheres or brains in ischaemia against perilesional tissue
  in TBI. A difference only in magnitude that disappears after scaling is reported as "larger response, same pattern", not
  as selectivity.
- **Expected power:** low (4 vs ≤ 5 laboratories). If nothing passes, the result is "no injury-selective programme
  detectable", alongside the Q6 similarity bounds. It is not reported as specificity in either direction.
- **Required additional sensitivity analyses (sign agreement reported):**
  - excluding ZhangW (3 d, pools);
  - excluding Dong (snRNA, striatum);
  - excluding LiP (unpublished, reporter mice);
  - TBI without Ji_Petretto (snRNA).

**Q8. The Koupourtidou conflict.**
- **Background:** Koupourtidou et al. (2024) report that the stab-wound glial signature appears in MCAO glia but not in FPI
  glia (GSE180862).
- **Signature:**
  - derived **only** from GSE226207: 3 dpi CTRL vs intact, edgeR QL, FDR < 0.05 and log2FC > 1, top 100 by log2FC;
  - separately for astrocytes and microglia;
  - frozen before scoring any other dataset;
  - GSE226207 is then not used as a test dataset for it.
- **Test:** the background-relative score effect in every TBI laboratory (Yang_UCLA GSE180862 at 24 h, primary, and at 7 d)
  and every ischaemic laboratory.
- **Interpretation:**
  - a Yang_UCLA astrocyte effect > 0 with 95% CI excluding 0 means our animal-level analysis **disagrees** with the
    published absence in FPI;
  - an interval including 0 means agreement;
  - any disagreement is attributed first to method (cell-level vs animal-level pseudobulk; signature definition), not to
    biology.

**Q9 (Direction C, H2).** Identity loss vs acquisition in ischaemia.
- **Prediction from TBI:**
  - microglial homeostatic programme decreases (scRNA laboratories);
  - astrocyte homeostatic programme unchanged while the pan-reactive programme rises.
- **Falsification of the astrocyte part:** the ischaemic astrocyte homeostatic programme decreases, with the HK interval
  excluding 0 in the scale-normalised analysis.
- **Within animals:** coupling is estimated only where a laboratory has ≥ 6 animals in one cell type; otherwise not
  attempted.

**Q10 (Direction D, H1).** Temporal order in ischaemia: Dong at 0 h, 24 h, 7 d and 14 d; LiP at 1 d and 3 d.
- **Prediction:**
  - the microglial NF-κB/cytokine effect is higher at 24 h than at 7 d;
  - type-I IFN and MHC-II are higher at 7 d (Dong) or 3 d (LiP) than at 24 h / 1 d.
- **Within-study contrasts:** differences of time effects with model SE.
- **Falsification of H1 in ischaemia:** in Dong microglia, IFN or MHC-II at 7 d minus 24 h < 0, with 95% CI excluding 0; or
  NF-κB at 7 d minus 24 h > 0, with 95% CI excluding 0.
- **Status:** one snRNA laboratory, plus a 2-v-2 laboratory, can only confirm or contradict H1 descriptively.

**Q11 (H3).** Is the microglial homeostatic loss assay-dependent?
- **Comparison:** Dong (snRNA) against the scRNA ischaemic laboratories, and Ji_Petretto against the scRNA TBI laboratories.
- **Interpretation:** if both snRNA laboratories show less loss than their scRNA counterparts, H3 gains support. Two
  laboratories confounded with model and region cannot establish it.

## 5. Identification limits, stated in advance
- **Confounding:** injury category is completely confounded with laboratory, and largely with region and tissue extent,
  dissociation protocol, platform (DNBelab, BD Rhapsody) and model.
- **What Δ estimates:** a between-category difference of laboratory-level effects. It is not a causal effect of injury type.
- **Within-laboratory contrasts:** none exist between TBI and ischaemia in the eligible data.
- **Tissue extent:** dilution can only shrink ischaemic effects. A programme larger in ischaemia is therefore more robust to
  this confound than one larger in TBI.
- **Stab wound:** one laboratory, used for description and as the Q8 signature source.

## 6. Outputs
- `results/discovery_s3_comparators/`:
  - `REPORT.md`;
  - `{clean,clean_amb}/effects_curated.tsv.gz` (comparators);
  - `category_meta_regression.tsv`;
  - `koupourtidou_signature*.tsv`;
  - `temporal_stroke.tsv`;
  - figure D2 with its source tables.
- Docs:
  - updates to `feasibility_matrix.md`, the validation status and the ranking;
  - decision-log row D80;
  - a milestone handoff.
