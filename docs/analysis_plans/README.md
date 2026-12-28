# Analysis plans

Verbatim copies of the analysis plans of each stage after the original TBI analysis, as committed to the author's
private, version-controlled analysis repository before the respective data were opened. They are historical records:
they are not edited for publication, so they still contain internal paths, node names (`gpu-01`, `gpu-03`), decision
identifiers (`D80` …) and references to documents that are not distributed. Deviations and post hoc analyses are
labelled as such in the code and the manuscript.

`PLAN_COMMITS.tsv` lists, for each plan, the commit that first added it, its commit date, the number of commits that
touched it up to the source commit of this snapshot, and the SHA-256 of the copy here. The commits themselves are in the
private repository and cannot be inspected publicly; the dates are given for transparency, not as independent proof.

| Plan | Stage |
|---|---|
| `stage2_analysis_plan.md` | program scores in the original TBI laboratories |
| `stage3_analysis_plan.md` | second injury category (focal ischemia, stab wound) |
| `stage4a_analysis_plan.md` | cell states, time course |
| `stage4b_analysis_plan.md` | spatial, perturbation, human, assay, proteomics; common scoring |
| `stage4d_analysis_plan.md` | validation laboratories, transcript–protein, photothrombosis spatial |
| `stage4d_addendum_*.md` | addenda (proteomics, translatome, protein/time/human) |
| `stage6_post_review_analysis_plan.md` | post-review sensitivity analyses (designed after peer review, when the effect direction was known; fixed before any run, with one recorded deviation) |

`public_dataset_inventory.tsv` is the Phase 1 dataset inventory (one row per assessed dataset; read by Figure S11). The
`lab_pi` column was removed for publication because it contains names of repository contact persons; no script reads it.
