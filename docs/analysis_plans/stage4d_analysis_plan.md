---
title: "P0003 discovery Stage 4d and Stage 5: pre-specified analysis plan"
project: P0003-tbi-scrna
date: 2026-11-30
decision: D82 (author directive "Complete the Biological Discovery and Validation Analyses", continuing D81c)
status: pre-specified. Committed before (i) any new dataset found in the Stage 4d searches is opened, (ii) any of the new
  quantities below is computed. Thresholds, margins and units are inherited unchanged from stage4a/4b plans and Addendum 4c.
---

# Stage 4d and Stage 5 plan

## 0. What is already known when this plan is written (disclosure)
- **Already seen** (Stage 4c):
  - PXD055588 per-gene values for the 12–15 curated microglial homeostatic proteins and all programme-level effects;
  - PXD033628 programme effects at 3 d and 7 d, and per-gene values for the homeostatic set.
- **Not yet computed:**
  - per-gene transcript–protein differences for any other programme;
  - genome-wide RNA–protein regression;
  - any association with abundance, detectability or turnover;
  - PXD033628 28 d per-gene homeostatic values (only computed inside protein_effects.tsv.gz; not examined).
- **Consequence:** analyses of the homeostatic set in these two datasets are confirmatory only in the sense of being **specified
  before computation**, not blind. Any new dataset found by the Stage 4d searches is analysed only under the rules below.
- **Unchanged rules:** the population-wide criterion, the ±0.5 temporal margin, the discovery–replication rule and the
  positive-control rule stay exactly as in stage4a/4b. None is relaxed.

## 1. 4d-TP: transcript–protein comparisons (existing data; no new download)
**Inputs.**
- **Protein:**
  - PXD055588, sorted microglia tMCAO 24 h, paired IL − CL per animal, 6 pairs. Proteins quantified in all 12 samples (as in
    Addendum 4c-2);
  - PXD033628, sorted microglia mFPI 3 d, 7 d and 28 d vs naive (two-group, from `protein_effects.tsv.gz`).
- **Transcript** (microglia, per gene):
  - ischaemia: the 5 D80 laboratory tests (`discovery_s3_comparators/clean/gene_level.tsv.gz`, `LAB_*`);
  - TBI: the 4 v4 laboratories (`deg_v4/clean/lab_level.tsv.gz`, primary);
  - per-gene category effect = DL random-effects mean of laboratory logFC (HK interval). This is a cross-laboratory
    transcript estimate, not a paired measurement.

**Matching.**
- PXD055588 is compared with the **ischaemia** transcript estimate (primary); PXD033628 with the **TBI** estimate.
- Cross-matches (protein vs the other category) are a sensitivity analysis.
- **Sensitivity:** transcript estimate from scRNA laboratories only (dropping snRNA Ji and Dong).

**Quantities.**
- **TP1. Per-gene discordance.** Δg = protein effect − transcript effect (log2), for genes quantified in both layers.
  - SE = √(SEp² + SEt²) (independent cohorts).
  - Attenuation Ag = sign(transcript effect) × (transcript − protein): the shortfall of the protein response in the direction
    of the transcript response.
- **TP2. Programme-level discordance** for every curated programme with ≥ 4 genes in both layers.
  - Mean Δ and mean A over the programme's genes; t-interval with genes as units.
  - **Primary contrast:** homeostatic A minus the A of 1,000 null gene sets. Null sets are drawn from non-curated genes
    quantified in both layers, matched to the homeostatic genes on control transcript abundance (5 bins of control microglial
    logCPM) × protein abundance (5 bins of control-side mean intensity), with transcript effects of the same sign. Matching on
    sign makes the null "genes whose transcript fell to a similar degree".
  - **Pre-specified secondary null:** additionally matched on |transcript effect| (tertiles within sign).
  - Empirical two-sided P = 2 × min(fraction ≤, fraction ≥).
- **TP3. Specificity.** Homeostatic A minus the A of each other scorable programme, and minus all other programmes pooled:
  Welch interval with genes as units.
- **TP4. Genome-wide concordance.**
  - OLS of protein effect on transcript effect over all genes quantified in both layers. Report slope, Spearman r, and the
    homeostatic genes' mean residual against the TP2 matched null.
  - Same for the "transcript-down" subset (transcript effect < −0.5 with HK CI excluding 0): the fraction of those genes whose
    protein CI excludes 0 downward.
- **TP5. Determinants of discordance** (all genes in both layers). Spearman correlation of A, and of protein-effect residual
  from TP4, with:
  - control protein abundance;
  - control transcript abundance;
  - detectability (fraction of samples with a non-missing value in the full, pre-complete-case matrix);
  - protein half-life from a public healthy-tissue turnover resource, if one with microglia or brain values is found (4d-TO).
  - Then a multiple regression of A on these covariates plus a homeostatic indicator: does the homeostatic excess remain after
    adjustment?
  - Bootstrap 95% CI over genes (2,000 resamples).
- **TP6. Time and injury type.** TP2 for PXD033628 at 3, 7 and 28 d (TBI transcript reference), and PXD055588 at 24 h.
  - Descriptive pattern only: a lag predicts homeostatic protein falling at later times; persistent uncoupling predicts no
    protein fall at any time while transcripts are down.
  - **Caveat:** the TBI transcript loss itself recovers by 7 d in several laboratories (temporal readings), so a late protein
    fall is only interpretable together with transcript state at the same time.

**Pre-specified readings.**
- **R-TP-a, "homeostatic-specific dissociation":** homeostatic A > 0 with CI excluding 0, **and** TP2 primary null P < 0.05
  (homeostatic attenuation exceeds that of matched transcript-down genes), **and** TP3 pooled contrast CI excluding 0.
- **R-TP-b, "generic protein attenuation":** homeostatic A > 0 with CI excluding 0, but TP2 null P ≥ 0.05 or TP3 CI includes
  0. Protein responses are generally damped relative to transcripts (cross-study, kinetic, dynamic-range); nothing
  identity-specific.
- **R-TP-c, "no dissociation":** homeostatic A CI includes 0.
- **Not readable:** fewer than 4 homeostatic genes in both layers.
- These readings are exploratory with respect to biology. RNA and protein come from different cohorts; no reading licenses
  "post-transcriptional regulation".

## 2. 4d-PX: additional proteomics (search, then analysis)
**Search.** PRIDE/ProteomeXchange, iProX, MassIVE, jPOST, GEO, BioStudies and supplementary/source data. Targets:
- sorted or cell-type-labelled microglial proteomes after focal TBI or focal ischaemia, especially ≥ 3 d;
- cell-type-resolved injury proteomes;
- matched RNA + protein cohorts.

Record queries and negatives (`docs/discovery/stage4d_inventory_proteomics.tsv`).

**Eligibility (unchanged sample-key rule).**
- A per-sample matrix, or raw data with a deposited search output.
- A resolvable sample → group key.
- ≥ 3 biological replicates per group.
- A sham, naive or contralateral control.

**Analysis for each eligible new sorted or cell-type-resolved proteome** (identical pipeline to Addendum P/4c-2):
- median-centred log2;
- complete-case;
- programme score with 20-bin background;
- two-group or paired animal-level t.

**Primary quantity:** the microglial homeostatic programme, injured − control. **Readings:**
- **"protein loss":** upper CI < 0;
- **"no loss":** CI excludes −0.5 (lower bound > −0.5);
- **otherwise:** inconclusive.

For a dataset at ≥ 3 d after **focal** injury:
- **"protein loss" → supports lag** (and argues against stable uncoupling);
- **"no loss" → argues against a simple lag over that interval;**
- either way, the reading must be set beside the transcript state at that time (which may have recovered).

Then TP1–TP5 on the new dataset.

**Bulk tissue proteomes:**
- not used for per-cell homeostatic protein questions (composition-weighted);
- only programme-level, labelled "tissue level".
- If a matched RNA + protein bulk cohort exists, TP4 on it is the only paired RNA–protein test and is reported as tissue-level
  coupling.

## 3. 4d-TO: turnover and translation resources (context only)
- **Healthy-tissue half-lives** (primary microglia or in vivo brain) enter TP5 as a covariate. Pre-specified question: are
  homeostatic proteins longer-lived than matched microglial proteins? Mann–Whitney on log half-life against the TP2-matched
  genes.
- **Readings:**
  - **"consistent with lag":** homeostatic median half-life > matched median, CI of the ratio excluding 1, **and** TP5
    half-life–attenuation correlation > 0 with CI excluding 0;
  - **otherwise:** "not supported".
- Healthy turnover is **context, not evidence of post-injury turnover**.
- **Translatome / RiboTag / Ribo-seq after injury:** if found with ≥ 2 v 2 animals, compare homeostatic transcript change in
  ribosome-bound vs input RNA (same animals). Otherwise record absence.
- No inference of translational compensation or altered degradation without such data.

## 4. 4d-HI: quantitative histology
**Eligibility.**
- Published per-animal (or per-section with animal ID) quantification, available as source data or a supplementary table, of
  P2RY12, TMEM119 or other homeostatic microglial proteins, or of reactive proteins (CD68), after focal TBI or focal ischaemia.
- A sham or contralateral control.
- ≥ 3 animals per group.
- Representative images are not used. Values read off bar charts are not used unless the paper deposits the numbers.

**Extraction** (each paper):
- model, time, region, measure class (per-cell intensity / % marker-positive among IBA1+ cells / tissue area fraction / cell
  density / localisation), control, n;
- per-animal values → standardised mean difference (Hedges g) and log ratio with CI.

**Pre-specified synthesis.**
- Grouped by measure class; no pooling across classes.
- **Per-cell protein:** per-cell intensity or % positive among microglia.
  - **Lag or uncoupling question:** per-cell loss at perilesional sites within 1–7 d would **contradict** "no protein loss" at
    the level of individual perilesional microglia. It would localise the sorted-cell result to a population average (sorting
    pools remote and perilesional microglia).
- **Area fraction and density** measure abundance; they are not evidence of per-cell protein.
- Contradictions are retained and explained only by recorded differences (time, region, model, measure).
- **Fewer than 2 eligible papers in a class:** descriptive only.

## 5. 4d-CS: finalising the cell-state analysis
**Held-out validation** (laboratories never used in stage4a; designs fixed before scoring):
- GSE175430 (Hsieh, UCSF; CCI 4 d; CD45+ scRNA; WT TBI 3 v WT naive 3);
- GSE328709 (Newell, Iowa; TBI 7 d; sorted microglia scRNA; WT TBI 4 v WT control 3).
- Knockout arms are **not** used for validation.

**Processing.**
- Cells: the unchanged v4 pipeline annotation (m03), as in Stage 4b.
- Per-cell scores by `cellstate/01_cells.py`, unchanged apart from its input path.
- **Recorded deviation:** these sets have no contamination-v4 doublet or ambiguity flags, so all m03 QC-passed microglia are
  used.

**Quantities.** Identical to stage4a Q12/Q13: within-stratum, composition, low-reactive (lowR) H, top-stratum H, and coupling,
in microglia, for the primary, raw and macro_excl variants.

**Validation readings** (pre-specified here):
- **V-CS1, within-stratum shift validated:** both laboratories' within-stratum point estimates < 0, **and** the
  inverse-variance fixed-effect pooled estimate of the two has a 95% CI < 0. Fixed effect is used because HK with k = 2 has
  1 df.
- **V-CS2, low-reactive shift validated:** the same rule for lowR H.
- **Composition-minor:** composition / total < 0.25 in both laboratories (descriptive).

**Original criterion.**
- The stage4a population-wide criterion (category DL lowR H CI excluding 0 with ≥ 3 laboratories same sign) is **re-evaluated
  unchanged on TBI** with the 4 discovery laboratories (unchanged) and, as a separately labelled secondary analysis, with the 2
  validation laboratories added (k = 6).
- The original reading is **not** overwritten. Both are reported.

**Capture and annotation** (descriptive; all 13 datasets):
- per laboratory, injured − control: microglial fraction of annotated cells; per-cell log UMI and log genes in microglia;
  Unknown fraction;
- the macro_excl variant;
- meta-regression across laboratories of within-stratum H on Δ log UMI. A slope CI excluding 0 would flag capture-linked
  depth.

**"Population-wide" vs "universal".** Report, per laboratory, the fraction of injured microglia with H below the control
median and below the control 5th percentile. "Population-wide" means a distribution shift; it never means every cell.

## 6. 4d-SP: spatial
- **GSE254161** (photothrombosis, Visium, n = 1–2 per time) and **GSE233814** (pMCAO, Visium, n = 1–2 per time): **descriptive
  only**.
  - Lesion centre or border marked from the H&E/DAPI or tissue image before expression is read, the same landmark protocol as
    `spatial/lesion_landmarks.tsv` (committed separately before scoring).
  - Same distance bands and programme scores as plan S.
  - Reported per section without inferential statistics across animals.
  - Questions: does the NF-κB/IFN/astrocyte-reactivity gradient appear, and does astrocyte reactivity extend beyond DAM?
- **GSE233814** has no tissue_positions file. If the Loupe alignment JSONs do not give spot coordinates unambiguously, it is
  recorded as not analysable (no reconstruction by guesswork).
- **Any newly found focal set with ≥ 2 v 2 per time:** full plan-S S1/S2 analysis, landmarks first. Readings as in plan S.
- **Abundance vs per-cell separation:** no further deconvolution method is tried unless the dataset has single-cell resolution
  (Xenium/MERFISH/Visium HD), where microglial cells can be segmented directly. Otherwise spatial conclusions stay at tissue
  or programme level (decision recorded in advance, to avoid method shopping).

## 7. 4d-TE: temporal and recovery
- **Eligible:** within-study time courses after focal or diffuse TBI or focal ischaemia with matched controls at ≥ 7 d, at
  programme level (sorted microglia or sc/snRNA or bulk), found in the Stage 4d search.
- **Same readings as stage4a Q17:** recovered / partial / sustained / delayed / unresolved, ±0.5 log2 margin. Primary
  programmes: microglial homeostatic, NF-κB, IFN, MHC-II, DAM, astrocyte pan-reactive and astrocyte homeostatic.
- **Bulk tissue:** labelled "tissue level"; microglial homeostatic tissue transcripts are abundance-confounded, so for bulk
  only the activation programmes are read.
- **Protein time:** PXD033628 3/7/28 d (TP6) and any new later-time sorted proteome.
- Transcriptional recovery is not functional recovery. No cell trajectories are inferred.

## 8. 4d-PT: perturbation
- **Integration only:** CCR2 KO, IKK2 GoF/LoF, IFNAR KO, PLX3397, anakinra, repopulation.
- A new perturbation analysis only if the Stage 4d search finds one that tests a specific open question. Candidate open
  questions:
  - an IFNAR/STING experiment with a working positive control (persistent IFN component);
  - a microglia-specific manipulation in which homeostatic protein is measured.
- Failed positive controls stay "inconclusive".
- Claims are restricted to the tested model, time and assay.

## 9. 4d-HU: human
- Final targeted search; record negatives.
- Analyse only a new open dataset that can test microglial homeostatic loss or the shared glial programme with ≥ 3 cases and
  ≥ 3 controls.
- Do not re-analyse GSE162955 or GSE209552 without a new hypothesis.
- If nothing new: conclude the direction.

## 10. 4d-LIT: novelty
- Findings F1–F6: transcript–protein discordance; protein lag; within-state vs composition; lesion-associated spatial
  organisation; astrocyte reactivity after microglial depletion; differential regulation of reactive and homeostatic
  programmes.
- Each is classed as already shown / partially shown / new principle / new only by scale or models / contradicted.
- Records verified against Europe PMC and Crossref. A RIS file is produced for import into the author's Windows Zotero.
  Zotero stays authoritative; no local database writes.

## 11. Stage 5 evidence classes (fixed before synthesis)
- **Confirmed within the available evidence:**
  - the pre-specified criterion is met in discovery **and** in a held-out set of independent laboratories;
  - at least one orthogonal layer is consistent;
  - there is no unexplained contradiction.
- **Independently supported:** the pre-specified criterion is met in held-out independent laboratories (or in ≥ 2
  independent laboratories each with CI excluding 0). There is no orthogonal layer, or orthogonal layers are uninformative.
- **Orthogonally corroborated:** a different measurement layer (spatial, protein, perturbation, histology) shows the
  predicted direction with CI excluding 0, but transcript-level replication criteria are not met.
- **Exploratory:** post hoc, or a single laboratory, or not pre-specified.
- **Inconclusive:** intervals compatible with both null and meaningful effects, or failed positive controls.
- **Contradicted:** a pre-specified prediction is opposed (opposite direction with CI excluding 0, or an equivalence result
  where an effect was predicted), in an eligible independent dataset.
- **Not identifiable with available public data:** the designs cannot separate the alternatives (e.g. spatial abundance vs
  per-cell change).

**Ranking criteria (equal weight, stated before synthesis):** novelty (literature class), robustness (independent
laboratories, intervals), biological significance (interpretability, mechanism), and independent evidence (number of
orthogonal layers). The ranking is recomputed from the matrix; it is not inherited from D81c.

## 12. Stopping rules
These follow the author directive §11. A direction closes when any of the following holds:
- no eligible public data after a documented search;
- the design cannot identify the effect;
- further analysis would be redundant;
- the hypothesis is contradicted;
- new experiments would be required.
