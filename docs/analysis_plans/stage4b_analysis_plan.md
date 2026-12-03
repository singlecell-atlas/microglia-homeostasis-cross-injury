# Stage 4b analysis plan: spatial, perturbation, assay pairing, human (D81)

**Status and timing:**
- Fixed on 2026-11-30, after the metadata-only inventory verification and **before any expression matrix of these datasets is
  downloaded or opened**.
- The inventories are `docs/discovery/stage4_inventory_{spatial,perturbation,paired_assay,human}.tsv`. Proteomics follows in an
  addendum, committed before the proteomics data are opened.
- Shared rules: the animal or donor is the unit. Programme definitions are those of `programmes_curated.tsv`. Margins and
  thresholds are those of D80/Stage 4a. Nothing is changed after the data are seen.

## Common scoring for new count data
- **Pseudobulk or bulk scores:** background-relative programme scores, scored exactly as in `discovery_s2_programs/01_programme_scores.R`:
  filterByExpr + TMM logCPM, 20 bins from control means, curated genes excluded from the background, ≥ 4 genes per programme.
  - The code is copied verbatim into a generic scorer (`discovery_s4/common_score.R`): counts + sample sheet in, per-sample scores
    out.
- **Single-cell perturbation data:** the unchanged v4 QC and annotation (`m03_study_pipeline.py`) where it applies; pseudobulk
  per animal and cell type with ≥ 10 cells.
- **Spot data:** per-spot scores, computed as in `cellstate/01_cells.py` with control = sham spots. Abundance is estimated by
  non-negative least squares (NNLS) deconvolution.
  - Reference profiles: the mean CP10k of each cell type in the clean v4 TBI cells (Jha_Pitt, controls and injured pooled, so the
    reference is not state-specific).
  - Genes: the 2,000 most cell-type-specific genes from that reference, excluding all curated programme genes.

## S. Spatial transcriptomics
### Datasets and roles
| Dataset | Model | Role |
|---|---|---|
| GSE313407 exp. 1 | CCI, 2 d (3 v 3 sham) and 7 d (4 v 3) | **primary** |
| GSE313407 exp. 2, control-antibody CCI | CCI (2 d 4; 7 d 5) | within-laboratory replication (independent animals, separate experiment; compared with exp. 1 shams; batch caveat) |
| GSE313407 exp. 2, GR1 vs control antibody | CCI (2 d 5 v 4; 7 d 7 v 5) | perturbation (neutrophil depletion) |
| GSE319409 vehicle arms | diffuse closed-skull, 7 d (6 v 6) | no focal lesion; tests programmes without a lesion |
| GSE254161 | photothrombosis (rest 1; 2 d 1; 7 d 2) | ischaemia, **descriptive only** |

- **Excluded for n = 1 per time point or format:** GSE233814 (coordinates only in Loupe JSON / Seurat), GSE282909 (2 v 2, Seurat RDS only;
  borderline), and all n = 1 series. Each reason is recorded.

### Independent lesion landmark
- **Procedure:** before any expression file is read, the deposited hires tissue image of every injured section is inspected,
  and the lesion centre is marked in pixel coordinates.
  - The lesion centre is the centre of the visible cortical tissue defect or damaged area at the impact site.
  - Marks are saved to `results/discovery_s4/spatial/lesion_landmarks.tsv` and committed before the expression data are loaded.
  - Sections with no recognisable lesion are marked "none" and excluded from the gradient analyses. They are reported.
- **Sham reference:** a pseudo-centre at the mean bounding-box-relative position of the injured centres of the same experiment
  and time point.
- **Distance:** spot-to-centre distance in µm (55 µm spot diameter from `scalefactors_json`). Bands: 0–500, 500–1,000,
  1,000–1,500, 1,500–2,500 and > 2,500 µm.

### Quantities
Per animal and distance band: the mean spot score for the curated programmes and the NNLS abundances. Primary programmes:

| Cell type | Programmes |
|---|---|
| Microglia-related | homeostatic, DAM, NF-κB, IFN, MHC-II, complement |
| Astrocyte | pan-reactive, homeostatic |
| Abundance | microglia, astrocytes, macrophage/monocyte, neutrophil, neuron |

### Readings (pre-specified)
- **S1: gradient.**
  - Band effect = injured − sham (two-group, animal unit).
  - **Concentrated near the core:** the per-animal near (0–500 µm) − far (> 2,500 µm) difference, injured vs sham, has a CI
    excluding 0.
- **S2: extent.** Astrocyte pan-reactive vs microglial DAM.
  - Quantity: the paired within-animal difference of their **standardised** mid-band (1,000–2,500 µm) effects. Each effect is
    the animal's band mean minus the sham band mean, divided by the programme's sham-spot SD.
  - "Astrocyte reactivity extends further" if that difference has a CI > 0 across injured animals.
- **S3: homeostatic programme independent of abundance.**
  - The microglial homeostatic spot score is residualised on the NNLS microglia, macrophage and neutrophil fractions (fitted on
    sham spots); S1 is then repeated.
  - **Cell-intrinsic loss:** the residualised near-band effect keeps a CI excluding 0.
  - **Abundance-explained:** the residualised effect lies within ±0.2 sham SD.
- **S4: NF-κB vs IFN/MHC-II compartment.**
  - For each injured animal, the excess-weighted mean distance of each programme (weights = positive spot excess over the sham
    mean, within 3,000 µm).
  - Paired difference IFN − NF-κB and MHC-II − NF-κB, at 2 d and at 7 d separately. Two-sided; no directional prediction.
- **S5: coupling.** For each animal, the partial Spearman correlation of microglial DAM with the homeostatic score across
  injured-cortex spots within 2,500 µm, adjusted for the NNLS microglial fraction. Descriptive.
- **S6: replication and generalisation.**
  - Within-laboratory replication: S1 near-band effects in exp. 2 control-antibody CCI vs exp. 1 shams. Same sign and CI
    excluding 0 = replicated.
  - Diffuse injury (GSE319409): whole-section and cortex injured − sham effects, with no gradient.
  - Photothrombosis: per-animal band profiles, descriptive.
- **S7: perturbation.** GR1 vs control antibody (exp. 2): near-band and whole-section effects for each programme and for the
  neutrophil abundance.
  - **Positive control:** the neutrophil fraction or a neutrophil marker score (S100a8, S100a9, Retnlg, Csf3r, Mmp8 — a
    perturbation-specific check set, not a curated programme) is lower.
  - If the positive control fails, S7 is uninformative.
- **Interpretation limits:** a spot is a mixture. Abundance-adjusted effects remain model-dependent. One section per animal.
  The craniotomy confound: shams had no craniectomy.

## X. Perturbation (public interventions)
| Dataset | Intervention | Unit / data | Primary contrast | Positive control |
|---|---|---|---|---|
| GSE328709 | microglia-specific IFNAR KO, TBI 7 d (WT-TBI 4, KO-TBI 3, WT sham 3, KO sham 3) | sorted microglia, 10x | 2×2 interaction (KO-TBI − KO-sham) − (WT-TBI − WT-sham); also KO-TBI − WT-TBI | ifn_type1 lower in KO-TBI than WT-TBI |
| GSE175430 | Ccr2−/−, TBI 4 d (3/3/3/2) | CD45+ cells, 10x | microglia: as above | macrophage/monocyte fraction of CD45+ cells lower in KO-TBI |
| GSE276182 | astrocyte IKK2 loss and gain of function, CHI 3 d | sorted astrocytes, bulk | genotype × injury where sham exists; otherwise injured mutant − injured control | nfkb_cytokine in the expected direction |

- **Questions** (programmes: microglial homeostatic, DAM, NF-κB, IFN, MHC-II, proliferation; astrocyte pan-reactive,
  homeostatic, NF-κB):
  - X1: is the later microglial IFN/MHC-II component IFNAR-dependent, and does removing it change homeostatic loss or DAM?
  - X2: does monocyte recruitment (CCR2) shape the microglial state, i.e. homeostatic loss, NF-κB, IFN?
  - X3: does astrocyte NF-κB drive pan-reactive acquisition, and does it affect the homeostatic programme? This is the mechanism
    of acquisition without loss.
- **Readings:** an effect is "supported" when its CI excludes 0 and the dataset's positive control passed. Otherwise
  inconclusive.
- **Cell-level analysis:** for X1 and X2, also the Stage 4a reactive-high fraction and the within/composition decomposition.
- **Interpretation:** depletion or knockout effects are mechanism-consistent evidence for one model, laboratory and time point
  each. They do not establish that a regulator explains the injury response.
- **Inventory corrections:** GSE196121 is 30 dpi, not 5 d; GSE290194 has no vehicle-treated MCAO brain arm; GSE302808 has
  sequencing year confounded with arm. These are not used.

## C2. Within-laboratory cells vs nuclei (addendum to Stage 4a C2)
- **Dataset:** Zenodo 16737457 (Dostalova et al. 2026): permanent MCAO 7 d and sham. Live CD11b+ cells and nuclei from the same
  animals, Smart-seq3xpress; zUMIs dgecounts.
- **Cells:** microglia identified by the same marker-panel scoring, with ≥ 10 cells per animal and assay.
- **Quantities:**
  - (i) Sham, cells − nuclei, per animal (paired): a technical assay difference only.
  - (ii) Injury effect per assay (MCAO − sham).
  - (iii) Assay × injury interaction, i.e. the injury effect in cells minus that in nuclei. **The H3 prediction is that
    homeostatic loss is larger in cells.**
- If fewer than 2 animals per group and assay are recoverable, the analysis is descriptive.
- This tests assay without laboratory, model or region confounding, in one ischaemia model at 7 d. It is not a test at the acute
  TBI time points.

## Hu. Human
- **GSE162955:** human ischaemic stroke, infarct core vs paired contralateral, 6 donors, Affymetrix.
  - Programme scores on RMA log2 expression, with expression-matched background bins defined on the contralateral samples.
  - Paired donor-level t-test.
  - **Conservation reading:** the shared-core programmes (microglial DAM, NF-κB, complement; astrocyte pan-reactive) have CIs
    > 0.
  - **Composition:** identity scores for microglia, astrocytes, neurons and oligodendrocytes are reported alongside.
    Bulk-tissue effects are not cell-intrinsic.
  - Ortholog mapping: the curated mouse symbols, upper-cased with the established mouse-to-human mapping table of
    human_crossspecies_v4.
- **GSE209552** (human TBI snRNA, already analysed in v4): no rerun. Its existing programme-level results are cited. A new
  cell-state test there would face the snRNA limitation shown in Stage 4a, so it is not added.
- **Not used:** controlled-access sets (HRA017535, dbGaP, NIAGADS). No access request.

## Placement and resources
- **Downloads:** processed files only, to gpu-03 `/data/local/projects/P0003-tbi-scrna/discovery_s4/`, about 8–9 GB.
  - Excluded from the download: GSE233814 TIFFs, and the cytassist_image TIFFs of GSE319409 (the hires PNG suffices).
  - Rate: 2 streams with `--limit-rate 1525k`, size-verified.
- **Compute:** jobs run on gpu-03.

## Addendum P (2026-11-30): proteomics
Fixed after the metadata-only inventory (`docs/discovery/stage4_inventory_proteomics.tsv`) and before any quantitative table is
downloaded.

### Datasets: per-sample processed matrices only (no re-search of raw files)
| Role | Dataset | Model | Primary contrast | Secondary |
|---|---|---|---|---|
| TBI, bulk | PXD011418 (Salzet) | CHI | ipsilateral cortex 48 h vs sham | 1 wk; hippocampus; single vs repeated hit pooled if the sample key requires |
| TBI, bulk | PXD051093 (Fan) | CCI hippocampal subregions | 1 d vs sham (subregions averaged within animal) | 7 d |
| TBI, bulk | PXD053772 (Guglietta) | rmCHI | 21 d vehicle vs non-injured | late; descriptive |
| Ischaemia, bulk | PXD025077 (Wei) | DH-MCAO, TMT | 3 d ipsilateral vs sham | 1, 7, 14, 28 d (time course); within-batch normalisation to the batch's sham median |
| Ischaemia, bulk | PXD055505 (Deng) | MCAO | 24 h vs sham, brain | — |
| Ischaemia, bulk | PXD061081 (Bárath/Bonová) | MCAO penumbra | included only if its SDRF resolves conditions | — |
| Microglia, sorted | PXD033628 (Ziebell) | mFPI | 3 d vs naive | 7, 28 d; sex as covariate |
| Microglia, sorted | PXD031930 (Bauer) | tMCAO | 48 h WT vs naive WT | only arms mappable from the SDRF |
| Microglia, sorted | PXD055588 (Wong) | tMCAO | 24 h ipsilateral vs contralateral, paired within animal | weaker control |
| Stab wound | PXD008906 (Götz) | — | descriptive only (contralateral control) | — |

- **Not used:**
  - raw-only sets (PXD024317, PXD032141, PXD016538, PXD052899, PXD010602, PXD042951, PXD051812): re-searching is not
    justified at this stage;
  - PXD067754 (n = 3, 2.2 GB search archive);
  - PXD045802 (human database, lactylome only);
  - late sets (PXD048228, PXD067584);
  - pooled designs;
  - biofluids.

### Processing
- **Normalisation:** log2 intensity (LFQ, PG quantity or TMT reporter), median-centred per sample. For TMT, ratios to the
  within-batch median of the sham channels.
- **Proteins kept:** quantified in ≥ 2 samples of each compared group (complete-case, no imputation; primary).
  - Sensitivity: down-shifted imputation (1.8 SD, width 0.3) for proteins present in only one group. These "on/off" proteins
    are reported separately.
- **Identifiers:** protein groups map to gene symbols via the deposited gene names, else via UniProt accession. Rat symbols map
  to mouse via upper-case matching.
- **Effect:** per protein and contrast, the difference of means with pooled-variance SE and df = n − 2. The animal is the unit;
  technical runs are averaged within animal first.

### Questions and readings
- **P1: reproducible protein changes.**
  - Within each category, DL + HK across laboratories (one primary contrast per laboratory; TBI k ≤ 3, ischaemia k ≤ 3).
  - A protein is **reproducible** when every laboratory has the same sign and the HK CI excludes 0.
  - **Shared** = reproducible in both categories with the same sign.
  - Also reported: BH-adjusted per-dataset results and the count of proteins with same-sign effects in all laboratories.
- **P2: programme-level protein support.**
  - Background-relative programme scores on protein log2 abundance: identical rule, bins from control means, ≥ 4 quantified
    proteins.
  - In **bulk tissue**, the predictions from transcripts are: astrocyte pan-reactive up; astrocyte homeostatic within ±0.5;
    microglial DAM/complement up.
  - In **sorted microglia**: homeostatic programme down, DAM up. This is the protein-level test of microglial homeostatic loss.
  - A prediction is **supported** if the CI is in the predicted direction, and **contradicted** if the CI excludes 0 in the
    opposite direction.
- **P3: transcript–protein concordance.**
  - (i) For the v4 replicated cell-type gene responses and the Stage 3 shared-core programme genes with a quantified protein:
    the fraction with the same-sign protein change, against expression-matched non-replicated genes. This mirrors the D80
    background comparison.
  - (ii) Programme-level concordance (P2 vs D80 transcript effects).
  - Discordant programmes (transcript CI excludes 0 while the protein CI excludes 0 in the opposite direction, or lies within
    ±0.2) are listed with candidate explanations: cell-type dilution, secretion or turnover, detectability.
- **P4: temporal (PXD025077).** The Stage 4a readings (recovered / partial / sustained / delayed) applied to programme-level
  protein scores over 1–28 d.
- **Interpretation:** bulk tissue proteomics is a composition-weighted signal, never a cell-type-specific measurement. Sorted
  microglia proteomes are cell-type-enriched but carry sorting effects. Detectability limits low-abundance cytokines.

## Addendum 4c (2026-11-30): targeted follow-ups after the Stage 4 milestone
Fixed before the corresponding data are opened. GSE228309, GSE196121 and the PXD055588 R object have not been downloaded. The
spatial index below is derived from scRNA data only, before it is applied to the already-processed GSE313407 spots.

### 4c-1. Spatial microglial abundance index (replacing failed NNLS; resolves S3)
- **Index M:** genes that are microglia-specific in the clean Jha_Pitt reference (log ratio to the highest other type ≥ 2;
  mean ≥ 1 CP10k in microglia) **and** whose microglial injury effect is small in all four D80 TBI laboratories
  (|logFC| < 0.3 in every laboratory, v4 lab_level). Curated programme genes are excluded. At least 8 genes, otherwise stop.
- **Spot score:** spot score of M with the identical background-relative rule.
- **Adjusted homeostatic score:** the microglial homeostatic spot score residualised on M (fitted on sham spots), standardised
  to sham spots. S1 / S3 are then repeated with the pre-specified readings:
  - **cell-intrinsic loss:** the near-band (and whole-section) residualised effect has a CI < 0;
  - **abundance-explained:** the residualised effect lies within ±0.2 sham SD;
  - otherwise inconclusive.
- **Validity check (pre-specified):** the M score must rise where microglial abundance is expected to rise (whole-section
  injured − sham > 0 at 2 d). If not, the index is declared uninformative.

### 4c-2. Sorted microglia after tMCAO (PXD055588)
- The per-sample condition key is sought inside the deposited DEP/limma R object
  (`No_Normalisation_MS2_vsn_test-limma_DIA_output.RData`, colData).
- If it resolves, use ipsilateral vs contralateral microglia at 24 h, paired by animal where the key allows (otherwise
  two-group), the 6 retained replicates per side as in the authors' QC, and the same protein programme scoring.
  - **Prediction (transcript):** homeostatic programme down, DAM up.
  - Contralateral is a weaker control.
- If it does not resolve, the dataset stays excluded.

### 4c-3. IL-1 blockade and microglial depletion after CCI (GSE228309, bulk lesional cortex, 5 d)
- **Data and scoring:** authors' TPM (log2(TPM+1), log2 mode of common_score.R; bins from sham means).
- **Arms:** vehicle-CCI, PLX3397-CCI, anakinra-CCI, combination-CCI (n = 5 each); sham (n = 4).
- **Contrasts:**
  - **anakinra − vehicle (CCI).** Positive control: nfkb_cytokine lower. Questions: astrocyte pan-reactive, astrocyte
    homeostatic, microglial homeostatic, DAM.
  - **PLX3397 − vehicle (CCI).** Positive control: microglial identity (homeo_microglia and the index M) lower. Question:
    astrocyte pan-reactive and NF-κB without microglia, i.e. microglia-dependent astrocyte reactivity.
  - **Interaction:** combination − PLX − anakinra + vehicle. Descriptive.
- **Readings:** supported if the CI excludes 0 and the positive control passed. Bulk tissue: composition-weighted.

### 4c-4. Repopulated microglia at 30 dpi (GSE196121, CCI, transient PLX3397 d1–5, bulk perilesional cortex)
- **Data and design:** DESeq2 raw counts with common_score.R; PLX 10 v vehicle 10 (5 F + 5 M each), sex as a covariate.
- **Positive control:** none applicable, because the microglia have repopulated. The microglial index M is reported; a large
  difference flags incomplete repopulation.
- **Question:** are the late microglial programmes (DAM, IFN, MHC-II, complement) and homeostatic identity different after
  repopulation? This relates to persistent states.
- **Readings:** difference CI excludes 0 = "repopulation alters the persistent state". There is no sham, so the absolute
  injury effect is not estimable.
