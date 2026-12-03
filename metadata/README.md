# Metadata

| File | Content | Used by |
|---|---|---|
| `species_design_audit.tsv` | one row per dataset: species (from repository records), producing laboratory, independence group, model, design, n analysed, role | Table S1, Figures 1 and S1 |
| `repository_metadata.tsv` | repository records per accession (taxon, title, institute, PubMed ID); the GEO submitter-contact column was removed for publication | `analysis/dataset_registry/02_species_design_table.py` |
| `dataset_publications.tsv` | publication linked to each dataset (DOI, PMID, journal) and how it was verified | `docs/DATA_ACCESSIONS.md` |
| `species_pool_check.tsv` | check that every statistical pool contains one species | output of `02_species_design_table.py` |
| `canonical_sample_metadata_v1.tsv` | sample metadata of the reprocessed TBI datasets (from GEO sample records) | stage 1, Figure S2 |
| `claims_check.tsv` | claims register: each principal number of the manuscript, its source file and column, the stated and observed value, PASS/FAIL (file paths made repository-relative) | Table S11 |
| `stage5_evidence_matrix.tsv` | evidence matrix of the final synthesis (one row per hypothesis) | Table S12 |
