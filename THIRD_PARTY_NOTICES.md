# Third-party notices

This repository redistributes **no** third-party raw data, image files, publisher documents or third-party code. It
contains values **derived** from the public resources below and one rendered figure (Figure 5) that reproduces two
third-party images under CC BY 4.0. Third-party material keeps its own terms and is not relicensed by
[LICENSING.md](LICENSING.md).

## Figure 5b, c: H&E images

- **What is reproduced.** `figures/Fig5/Fig5.pdf` and `figures/Fig5/Fig5.png`, panels b and c, show cropped and resized
  H&E images of two Visium sections: sample 177 (CCI, 2 days; GEO GSM9367525, library L0-33043) and sample 182 (sham,
  2 days; GEO GSM9367528, library L0-33046) of GEO series GSE313407.
- **Source and licence.** Kounelis-Wuillaume SK, Frank AM, Goguet E, Alba C, Sukumar G, Wilkerson MD, Dalgard CL,
  McCabe JT, Doughty ML. *J Neurotrauma* 2026;43:461–484, doi:[10.1177/08977151251390528](https://doi.org/10.1177/08977151251390528),
  Supplementary Figures 1 and 2, licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The
  higher-resolution copies of the same images deposited by the same authors in GEO
  ([GSE313407](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE313407)) were used after their identity with the
  published images was verified by feature matching (all three published panels matched; no other 2-day section did).
- **Changes.** Cropped and resized; a lesion-landmark triangle, dashed 0.5- and 1.5-mm distance circles (panel b only) and
  1-mm scale bars added.
- **Residual uncertainty.** The CC BY 4.0 licence attaches to the published supplementary images. That it extends to the
  higher-resolution GEO copies of the same images is a reasonable interpretation, not a confirmation by the rights
  holders. GEO itself grants no licence (NCBI: "NCBI cannot provide comment or unrestricted permission concerning the use,
  copying, or distribution of the information contained in the molecular databases").
- **Not distributed.** The GEO image and scale-factor files, and any crops or contact sheets of GSE313407 or GSE254161
  tissue images used for lesion marking. `external/fetch_gse313407_images.sh` downloads the four files needed to redraw
  Figure 5 from GEO for the user's own use.

## Data published under CC BY 4.0 (derived values included)

| Material in this repository | Source | Changes |
|---|---|---|
| Figure 6f, Table S8c, `results/discovery_s4/stage4d/histology_mercurio_tmem119.tsv` | Mercurio D et al. *Front Cell Neurosci* 2022;16:820127; source data Figshare doi:[10.6084/m9.figshare.16952875.v1](https://doi.org/10.6084/m9.figshare.16952875.v1), CC BY 4.0 | per-animal values summarized and replotted |
| Figure 6e, Table S8c, `results/discovery_s4/stage4d/flow_p2y12_*.tsv` | Gottlieb A et al. *Sci Rep* 2022;12:6289, doi:10.1038/s41598-022-10419-1; event tables Zenodo doi:[10.5281/zenodo.5590207](https://doi.org/10.5281/zenodo.5590207), CC BY 4.0 | events re-gated (rule fixed before download) and summarized |
| Figure S7b, Table S10, `results/discovery_s4/assay/dostalova_assay_contrasts.tsv` | Dostalova D et al. *Cell Mol Neurobiol* 2026;46:113, doi:10.1007/s10571-026-01743-5; data Zenodo doi:[10.5281/zenodo.16737457](https://doi.org/10.5281/zenodo.16737457), CC BY 4.0 | pseudobulk, program scores and contrasts computed |
| `results/discovery_s4/stage4d/reference/fornasiero2018_cortex_halflife.tsv` (Figure S6 covariate; 2,392 genes) | Fornasiero EF et al. *Nat Commun* 2018;9:4230, doi:[10.1038/s41467-018-06519-0](https://doi.org/10.1038/s41467-018-06519-0), Supplementary Data 1, CC BY 4.0 (Crossref licence of the version of record) | gene symbol and in vivo cortex protein half-life (days) extracted; other columns omitted |

## Public datasets (inputs; not redistributed)

- **GEO/SRA** (27 series), **PRIDE/ProteomeXchange** (7 projects), **Zenodo** and **Figshare** records listed in
  [docs/DATA_ACCESSIONS.md](docs/DATA_ACCESSIONS.md). Derived per-sample, per-animal, per-cell and per-gene values
  (program scores, pseudobulk-based effects, spot scores and spot coordinates of GSE313407, sample annotations copied from
  repository records) are included in `results/`, `figures/` and `supplementary_tables/` with citation of the source
  studies. NCBI places no restrictions of its own on GEO data but notes that submitters may hold rights; no data-use
  restriction was found in the records used. GEO SOFT files and other raw metadata dumps are not included; the GEO
  submitter-contact column was removed from `metadata/repository_metadata.tsv`.
- Spot coordinates and expression of GSE313407 (Figure 5d–h, Figure S5) and of GSE254161 (Ewing-Crystal NA et al.
  *Nature* 2025, doi:10.1038/s41586-025-09449-2) and GSE319409 (Sullivan GM et al. *Acta Neuropathol Commun* 2026;14:36,
  doi:10.1186/s40478-025-02219-1): maps and profiles generated in this study; no tissue image is shown in Figures 5d–g or S5.

## Reference resources (inputs; not redistributed)

- **MGI** homology report and GO gene association file, **Gene Ontology** (`go-basic.obo`, CC BY 4.0), **GENCODE vM25 /
  GRCm38**, 10x Genomics barcode whitelists: used by the upstream preprocessing (`analysis/upstream/`).

## Software (invoked, not redistributed)

Python, R and the packages listed in `environment/` keep their own licences; the package inventories list them for
reproducibility only. `figures/figstyle.py` is the author's own module (MIT here). Arial is a commercial font and is not
included.
