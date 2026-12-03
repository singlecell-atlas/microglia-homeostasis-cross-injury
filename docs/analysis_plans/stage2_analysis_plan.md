# Stage 2 analysis plan: programme-level biology from existing data (pre-specified)

Written 2026-11-27, **before** any of the analyses below were run (decision D79). Code: `src/analyses/discovery_s2_programs/`,
results: `results/discovery_s2_programs/`. Inputs are the validated v4 pseudobulks
(`results/contamination_v4/combined_counts_{clean,clean_amb}.tsv.gz`), and the exact sample sets of the v4 laboratory-level
tests (`results/deg_v4/clean/designs/`). No preprocessing is rerun and no v4 result is changed.

## Why programme level, and why sample level
- The v4 marker analysis is gene-level and dominated by one laboratory: Jha_Pitt is significant for 988 of the 1,019 reported
  responses, and only 34 remain without it. Neurons, pericytes and fibroblasts have no reported markers.
- Gene-set results so far come from gene-ranking GSEA within strata (`results/pathways_v4`). That approach does not use
  animals as the unit of replication for the set itself, and it cannot separate a set's change from a global shift of
  similarly expressed genes.
- The new analyses score each programme **per animal (pseudobulk)** and test injury effects with the animal as the unit,
  inside each laboratory's own design.

## Common definitions
- **Units and designs:** the four acute discovery laboratories, exactly as in v4:
  - Jha_Pitt: naive vs CCI / CCI+HS, `~0 + group + sex`, contrast mean(CCI, CCI+HS) − naive;
  - Ji_Petretto: control vs 6 h / D2, contrast mean − control;
  - Dietrich_Miami: GSE290150 24 h;
  - Yang_UCLA: GSE180862 24 h, cortex + hippocampus summed per animal.

  Other strata (time courses, chronic and subacute studies) are analysed descriptively with their own controls.
- **Expression:** TMM-normalised log2 CPM (edgeR, prior count 2) per laboratory × cell type, on genes passing `filterByExpr`.
- **Programme score of a sample:** mean logCPM of programme genes minus mean logCPM of **expression-matched background genes**.
  - Background: five genes per programme gene, drawn without replacement from the same control-mean logCPM decile.
  - All curated programme genes are excluded from the background.
  - Fixed seed; repeated over 20 background draws and averaged.
- **Effect:** the laboratory's contrast on the score (log2 units, an average log2 fold change of the programme relative to
  similarly expressed genes), with its SE from the linear model.
- **Cross-laboratory summary:**
  - DerSimonian–Laird random effects with the Hartung–Knapp interval;
  - I²;
  - partial conjunction u = 2 (≥ 2 laboratories) on one-sided P values, as in v4;
  - BH over all programme × cell-type tests of the family.
- **Programmes, curated before analysis, independent of P0003 results:** `programmes_curated.tsv`. Groups:
  - homeostatic identity per cell type: microglia, astrocyte, oligodendrocyte, OPC, endothelial BBB, pericyte, neuronal
    synaptic;
  - acquisition programmes:
    - immune signalling: type-I IFN, NF-κB/cytokine, MHC-II, complement;
    - glial activation: DAM/lipid-associated, pan-reactive astrocyte;
    - stress: heat shock, ER stress/UPR, ISR/ATF4;
    - growth: proliferation, ribosome biogenesis;
  - metabolic programmes: nuclear-encoded OXPHOS, mitochondrial-encoded (mt-), glycolysis, cholesterol synthesis, lipid
    handling, cytosolic ribosomal proteins;
  - technical indices: dissociation/immediate-early genes.
- **Data-driven identity programmes:** for each cell type and tested laboratory, the 50 most cell-type-specific genes in the
  **control** samples of the *other* laboratories. This is leave-one-laboratory-out, which prevents winner's-curse
  regression to the mean in the tested laboratory. Specificity = mean logCPM in the cell type − max mean over other cell types,
  requiring mean logCPM ≥ 5.

## Q1 (Direction C). Do injured cells lose homeostatic identity, beyond gaining injury programmes?
- **Hypothesis:** identity programmes decrease relative to expression-matched background in microglia and astrocytes, and
  possibly in oligodendrocytes and endothelium.
- **Estimand:** background-relative identity effect per laboratory and cell type; cross-laboratory summary.
- **Success:** partial-conjunction (u = 2) BH q < 0.05, the same sign in ≥ 3 of 4 laboratories, and robustness to the
  ambient-subtracted counts (`clean_amb`) and to a log(cells) covariate.
- **Falsification:** no consistent decrease; or a decrease explained by ambient contamination. Signatures of contamination:
  the decrease disappears in `clean_amb`; it is accompanied by gain of *other* cell types' identity genes; or it scales with
  the fraction of cells lost.
- **Boundaries:** reduced identity transcripts ≠ dedifferentiation or functional loss. A composition shift *within* a
  cell-type label, such as a new state replacing homeostatic cells, cannot be separated from per-cell down-regulation with
  pseudobulk data. That is stated, not resolved.

## Q2 (Direction B). How are inflammatory and metabolic programmes organised across cell types?
- **Hypothesis:** acquisition programmes rise in several cell types; nuclear OXPHOS falls in non-microglial cells; microglia
  instead show biosynthetic/proliferative programmes.
- **Estimand:** the background-relative effect for each programme × cell type.
- **Success:** as in Q1.
- **Required confound checks:**
  1. ambient-subtracted counts;
  2. log(cells) covariate;
  3. the injury effect on the mt- read fraction, and OXPHOS adjusted for it;
  4. the dissociation index;
  5. the single snRNA laboratory (Ji_Petretto) reported separately;
  6. background matching, which addresses global compression of abundant transcripts.
- **Falsification of a cell-intrinsic OXPHOS decrease:**
  - the effect is absent relative to matched background;
  - or it is fully explained by the mt- fraction or ambient correction;
  - or cytosolic ribosomal protein genes fall equally, which would indicate a global abundant-transcript or quality effect.
- **Boundary:** transcript abundance only. No inference about respiration, ATP or flux.

## Q3 (Direction B/D). Are programmes coupled within animals?
- **Estimand:** within-laboratory partial correlation across animals between programme scores (same cell type; and matched
  cell types of the same animal), after removing the design (group, sex). It is residual coupling, not driven by the injury
  contrast.
- **Feasibility:** only Jha_Pitt (22 animals) and, with fewer animals, Ji_Petretto give usable degrees of freedom. The
  analysis is **exploratory**. Correlations are reported with 95% intervals; no claims of causality or direction.

## Q4 (Direction D). Temporal organisation
- **Estimand:** programme effects per stratum versus the stratum's controls, within the studies that have time courses:
  - GSE180862: 24 h and 7 d, each with matched controls;
  - GSE277487: 6 h, D2 and D4 against shared controls;
  - GSE271769: D1, D7 and D28 against shared D1 controls;
  - plus single-time studies (GSE160763 7 d, GSE247339 21 d).
- **Descriptive:** which programmes are early, transient or persistent, and whether identity recovers. No trajectory is built
  across studies.

## Q5 (Direction H). Unbiased programme-level screen
- **Method:** the same background-relative, sample-level estimand for all 2,244 GO BP sets (15–500 genes) per acute
  laboratory × cell type; partial conjunction u = 2; BH within cell type.
- **Purpose:** to find replicated programme changes not visible at gene level (e.g. in neurons, which have no reported
  marker genes).
- **Status:** exploratory. Results that look like contamination are flagged, not interpreted. Contamination looks like
  immune programmes gained in neurons or oligodendrocytes, or neuronal programmes lost in glia. The flag uses each set's
  cell-type origin in control data: the cell type with the highest control expression of the set's genes.

## Not done in Stage 2
- Cross-injury comparison: needs comparator data (Stage 3).
- Regulators: only after reproducible programmes are established (Stage 4).
- Cell–cell communication: no specific hypothesis yet.
