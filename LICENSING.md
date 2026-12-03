# Licensing

Copyright (c) 2026 Hongseok Ha. The licences apply to the author's original contributions and do not replace
third-party terms. They follow the licence decision the author made for this project on 19 November 2026 (original code
MIT; original outputs and documentation CC BY 4.0).

| Component | Licence |
|---|---|
| Original code: analysis scripts and wrappers under `analysis/` (`*.py`, `*.R`, `*.sh`, `*.sbatch`), figure and table builders (`figures/*.py`, `figures/*/*.py`, `figures/render_all.sh`, `supplementary_tables/build_supp_tables.py`), the vendored figure-style module `figures/figstyle.py`, `external/fetch_gse313407_images.sh` and the container recipes under `environment/containers/` | MIT ([LICENSE](LICENSE)) |
| Original derived results under `results/`, figure graphics and panel source data under `figures/` (except the third-party image content of Figure 5b,c, below), supplementary tables under `supplementary_tables/`, author-compiled metadata under `metadata/`, configuration (`figures/figstyle.toml`, `analysis/**/*.tsv`, `analysis/**/*.yaml`), documentation (`README.md`, `docs/`, `external/README.md`, `provenance/`) | CC BY 4.0 ([legal code](LICENSES/CC-BY-4.0.txt)) |
| Third-party material: the H&E image content of Figure 5b,c (CC BY 4.0, Kounelis-Wuillaume et al.); values derived from public datasets and from CC BY 4.0 source data; reference resources; package inventories of third-party software | Their original terms; see [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) |
| The article when published | The publisher's separate publishing agreement |

Both licences allow academic and commercial reuse. For CC BY 4.0 material, credit Hongseok Ha and this repository, link
the licence and indicate changes. `CITATION.cff` lists both licences; the table above determines the licence of each
component. Zenodo records one licence per record (MIT); its description states the CC BY 4.0 scope.

Raw source files, the GEO tissue images and publisher documents are not redistributed. External software is invoked
rather than bundled; Arial is not redistributed.
