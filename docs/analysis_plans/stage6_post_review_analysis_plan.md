# Stage 6 (D90): post-review sensitivity and reporting analyses for the cross-injury manuscript

**Status of every analysis in this plan: POST-REVIEW SENSITIVITY, designed after the direction of the primary effect was
known.** None is prespecified in the sense of the Stage 4a/4d plans, and none replaces a primary estimate. The primary
estimates (`results/discovery_s4/cellstate/cellstate_category_meta.tsv`, variant `primary`) stay primary and unchanged.

- Fixed: 2026-12-28, before any quantity below was computed, and committed before the first run.
- Trigger: rejection of GLIA-26-00670 after external review (review points P1–P9 in
  `manuscript/glia_v1/review/external_review_GLIA-26-00670/REVIEW_POINTS_AS_RELAYED_2026-12-28.md`).
- Rule against selection: **every specification listed here is reported** in one table, whatever its result. No
  specification is added, dropped or re-tuned after results are seen. Any deviation is recorded in the decision log with a
  reason before it is used, and labelled as a deviation in the report.
- Interpretation rule, fixed now: the central within-stratum claim is described as **robust to a sensitivity family** only
  if, in that family, every category estimate has the same sign as the primary estimate *and* the qualitative reading
  (CI excluding 0 or not) of the primary estimate is unchanged in the ischemia category. Any specification in which the
  ischemia within-stratum CI includes 0, or the sign reverses, is reported as **not robust** for that family and is named
  in the abstract-level summary if it concerns P1 or P3.

## Common elements (unchanged from Stage 4a unless stated)
- Cells: `results/discovery_s4/cellstate/cells/<study>.tsv.gz` (microglia). Units and animals: `02_cellstate.units_primary`.
  Laboratories: TBI discovery k = 4 (Jha_Pitt, Ji_Petretto, Dietrich_Miami, Yang_UCLA); ischemia k = 5 (Hao, Lv, Dong,
  ZhangW, LiP); stab wound Ninkovic (descriptive); TBI corroboration laboratories Hsieh_UCSF (GSE175430) and Newell_Iowa
  (GSE328709), wild-type arms, as in `04_validation_capture.py`.
- Laboratory effect: injured − control animal means, pooled-variance SE, df = n − 2. Category: DerSimonian–Laird (DL) +
  Hartung–Knapp (HK) (`common.dl`), unchanged.
- Decomposition: `02_cellstate.animal_table` (control-cell percentile strata; leave-one-out control reference).

## A. Reactivity definition (P1)
- **A1 separate axes.** R = standardized nfkb_cytokine alone; R = standardized dam_lipid alone. Six strata at the same
  control percentiles (20/40/60/80/95). Report total, composition, within, least-reactive H (strata 1–2) and top-stratum H.
- **A2 joint two-axis strata.** 3 × 3 strata from control tertiles of nfkb_cytokine and of dam_lipid (cut points from pooled
  control cells of the laboratory). Same decomposition formula with K = 9.
- **A3 continuous reference-surface adjustment.** Per laboratory, a linear model of H on covariates is fitted to control
  cells (ordinary least squares, main effects + squared terms, no interactions). For each cell, adjusted residual =
  H − Ĥ_control(x). Control animals use a fit that leaves out their own cells (as in the leave-one-out reference). Animal
  quantity = mean residual; laboratory effect and category summary as above. Covariate sets:
  - A3a: R (mean of nfkb_cytokine and dam_lipid) — continuous analogue of the primary strata;
  - A3b: nfkb_cytokine + dam_lipid;
  - A3c: nfkb_cytokine + dam_lipid + ifn_type1 + mhc2_antigen + proliferation (five-axis).
  Caveat fixed now: the covariates are themselves induced by injury, so A3 is a descriptive standardization ("H compared
  with control cells of the same score profile"), not a causal adjustment.
- **A3 diagnostics (reported for every laboratory):** Spearman correlations among the five scores in control and injured
  cells; variance inflation factors in the control fit (A3c); **overlap**: the fraction of injured cells whose covariate
  vector lies inside the control support, defined as a squared Mahalanobis distance from the control centroid (control
  covariance) ≤ the 99th percentile of control cells' own distances; **A3d** = A3c restricted to injured cells inside that
  support (overlap-restricted estimate).
- Minimum: a laboratory enters A3c only if each covariate has ≥ 4 genes (program present in the per-cell table); otherwise
  it is reported as NOT RUN for that laboratory with the reason.

## B. Decomposition diagnostics (P2)
- **B1** cells per animal per stratum (primary scheme), number of strata with 0 cells and with < 3 cells per animal; how the
  primary code treats them (0-cell strata contribute zero weight to within; m_k with < 3 cells are excluded from the
  stratum-specific shift but included, with their cells, in the decomposition) — documentation of existing behavior.
- **B2** R and H distributions, injured vs control, per laboratory: fraction of injured and of control cells above the
  control 95th percentile of R (top stratum), overlap coefficient of the injured and control R densities (histogram on 60
  common bins), and the H distribution of top-stratum cells.
- **B3 alternative binning (all reported):** (i) quintiles 20/40/60/80 (5 strata); (ii) deciles (10 strata); (iii)
  tertiles (3 strata); (iv) primary cuts + control 99th percentile (7 strata); (v) equal-width bins on R in control-SD
  units with edges −1, 0, 1, 2, 3 (6 strata). Plus A3a as the continuous version.
- **B4 worked example.** One real animal, chosen by a fixed rule: in the representative TBI dataset (Jha_Pitt), the
  injured animal whose primary total shift is the median of injured animals (lower median if even). Table of p_ik, m_ik,
  reference p̄_k, m̄_k, components, and the remainder.
- **B5 remainder.** Report per laboratory the maximum absolute per-animal remainder total − (within + composition), and
  verify numerically the algebraic identity: remainder = Σ_k p̄_k m̄_k − mean_j(Σ_k p_jk m_jk) over the reference animals
  (= −Σ_k cov_j(p_jk, m_jk) when no reference stratum is empty), i.e. it arises because the reference is an average of
  animal-level products rather than a product of averages.

## C. What the score measures (P3) — requires raw counts (new extraction job, script `src/analyses/discovery_s6/01_alt_scores.py`)
For the microglia of every laboratory in A (same clean cells, same samples), from the raw counts in the existing annotated
h5ad files (read only; job on the node that holds each file):
- **C1 no background:** mean log1p(CP10k) of the homeostatic genes, residualized and standardized as primary.
- **C2 detection-matched background:** as primary, but the 20 background bins are built on the fraction of control cells
  with ≥ 1 UMI instead of the mean expression.
- **C3 per-gene-standardized score:** mean over homeostatic genes of per-gene z-scores of log1p(CP10k) (each gene
  standardized to control cells), residualized and standardized.
- **C4 relative UMI fraction:** log((homeostatic UMI + 0.5)/(total UMI)), standardized to control cells (not residualized).
- **C5 absolute captured UMI:** log1p(homeostatic UMI per cell) with no library-size normalization, standardized to control
  cells (not residualized). Interpretation fixed now: C5 is confounded with per-cell capture efficiency and is reported
  only as the closest available proxy for an absolute per-cell count; no dataset contains spike-ins or smFISH, so absolute
  transcript loss per cell is **UNVERIFIED** whatever C5 shows.
- **C6 per-gene within-stratum:** for P2ry12, Tmem119, Cx3cr1, Sall1, Gpr34, Siglech, Csf1r, Hexb, P2ry13 and Fcrls,
  per-cell log1p(CP10k) standardized to control cells, decomposed with the primary R strata.
- Each of C1–C6 is decomposed with the **primary R and strata** (R taken from the canonical per-cell table by cell id).
- Detection diagnostics stored by the same job (for D2): fraction of control and injured microglia with ≥ 1 UMI for each
  of the ten genes, median UMI and genes per microglial cell, unstandardized control-cell SD of the primary-type H score
  (for E3).
- **C7 animal-level pseudobulk per gene** (no new job; existing pseudobulk counts and cell numbers:
  `results/contamination_v4/combined_counts_clean.tsv.gz`, comparator `contamination/<study>/pb_clean*`, validation
  pseudobulks if present): for the ten genes, injured − control (i) log2 CPM (edgeR TMM, prior count 2) and (ii) log2 mean
  raw UMI per microglial cell (pseudobulk count / number of cells + 0.5); DL/HK per category. This is a total (not
  within-stratum) shift.

## D. Cross-laboratory robustness and assay boundary (P4, P5)
- **D1 leave-one-laboratory-out** for the primary within-stratum and least-reactive estimates: TBI k = 4 → 3, ischemia
  k = 5 → 4, and the secondary TBI k = 6 (with corroboration laboratories) → 5.
- **D1 heterogeneity:** Cochran Q, I², τ² (DL), and τ² by **REML** and **Paule–Mandel**, each with the HK interval; the
  95% prediction interval (t, k − 2 df) where k ≥ 3. Justification fixed now: DL underestimates τ² when k is small; REML
  and PM are the recommended alternatives (Veroniki et al. 2016, Res Synth Methods; IntHout et al. 2014, BMC Med Res
  Methodol), and HK is retained for all.
- **D1 corroboration laboratories pooled by random effects** (k = 2, DL/HK and REML/HK) alongside the published fixed-effect
  pool, to show how wide the interval is once between-laboratory heterogeneity is allowed.
- **D2 single-nucleus boundary table:** for each discovery, ischemia and corroboration laboratory: assay (sc/sn), cell
  preparation, region, model, time point, animals per group, microglia per animal (median), median UMI and genes per
  microglial cell, detection of the ten principal homeostatic genes (C job), within-stratum estimate. Descriptive only; no
  test of a nuclear-versus-cytoplasmic mechanism is possible with these data and none will be claimed.
- **D3 dependency table:** laboratories, datasets, animals and pooled samples; shared controls and dependent contrasts
  (e.g. several injured groups against one sham), from Table S1 and the unit definitions.

## E. Reporting (P6, P8)
- **E1 dataset-selection flow** from the committed search records only (`docs/discovery/dataset_search_log.md`,
  `public_dataset_inventory.tsv`, Stage 4 inventories, Table S1). Counts that the records do not document are written as
  "not recorded", not estimated.
- **E2 prespecification status table:** for every analysis family, the plan file, its commit date and time, the first
  result commit, and the class (external registration: none; plan committed before analysis; designed after the effect
  direction was known).
- **E3 practical scale of 1 control-cell SD:** per laboratory, the unstandardized control-cell SD of H (natural-log units)
  converted to the approximate fold change in the geometric-mean homeostatic-gene expression per cell, and, from C6, the
  per-gene standardized within-stratum shift of P2ry12 and Tmem119 alongside their control-cell log2 SD. Descriptive; no
  functional interpretation.
- **E4 sort-purity adjustment assumptions (P6.2), exploratory:** rerun the existing purity correction (`06_tp_purity.py`
  logic, without editing it) with microglia-enriched reference sets at enrichment ≥ 2×, 4× (primary) and 8×, and with the 4×
  set restricted to genes whose transcript effect is small (|t| < 0.5) to remove injury-responsive reference genes. Report
  whether the corrected homeostatic protein effect keeps its sign; state the assumptions (purity loss shifts all
  microglia-enriched proteins equally; reference genes do not themselves respond to injury; contaminants carry negligible
  homeostatic protein).

## Outputs
`results/discovery_s6/` (one TSV per family + `REPORT.md`), figure source data, and a supplementary figure/table built from
these files only. Seeds: none of A–E is stochastic except E4 bootstrap CIs (seed 1, 2000 iterations, as in 06_tp_purity).

## Deviations (recorded before use)
- **Dev-1 (2026-12-28, before C7 was computed).** C7 was planned on the stored pseudobulk counts with edgeR TMM. The two
  corroboration datasets (GSE175430, GSE328709) have no stored gene-level pseudobulk, so the planned version would cover only
  10 of 12 laboratories. C7 is instead computed for all 12 laboratories from the raw UMI of exactly the microglia used in the
  decomposition (family-C extraction): per animal, log2 CPM = log2(10^6 × Σ gene UMI / Σ total UMI + 0.5 pseudo-count scaled
  per animal; prior 0.5 UMI) with library-size normalization (no TMM), log2 mean UMI per cell (Σ gene UMI / cells + 0.01),
  and the fraction of cells with ≥ 1 UMI. The TMM version is NOT RUN. Reason: identical units and cells across all
  laboratories; for ten single-cell-type genes the TMM factor is not expected to change the sign of a per-gene contrast, but
  this was not tested.
- **Dev-2 (2026-12-28, after the first results of A/B/D1 and before writing).** None of the A/B/D1 specifications was
  changed. The top stratum is open-ended, so B2 additionally reports how far injured top-stratum cells extend beyond the
  control range (already covered by B3iv and A3d; no new estimate).
