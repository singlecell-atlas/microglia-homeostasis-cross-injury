# Computational environment

## Analyses (Apptainer images)

The analysis steps ran inside Apptainer images built from the recipes in `environment/containers/`; the images are not
distributed (`apptainer build scanpy.sif environment/containers/scanpy.def`). Base images are pinned by digest, but the
packages installed on top are resolved at build time, so a rebuilt image can differ; the exact package versions of the
images used are listed in `environment/*_packages.*`.

| Image | Recipe | Image SHA-256 | Used for |
|---|---|---|---|
| scanpy | `scanpy.def` | `3c87892ea3885f38b1e55aa4995a6616e031e6f0b3167d463706f7713f1b22ca` | per-study processing, per-cell scores, cell-state decomposition, spatial, proteomics, flow, histology, human, sensitivity and visualization exports (Python 3.12, scanpy 1.12.1, pandas, numpy, scipy, statsmodels, scikit-learn, scrublet) |
| bioconductor | `bioconductor.def` | `d697540701645064e4952487d8ae15f755693cbce7ce988bdf61fde0f5a646f1` | program scores and edgeR quasi-likelihood fits (`*.R`; R 4.5, edgeR, limma, data.table) |
| scvi-tools | `scvi-tools.def` | see `environment/scvi-tools_packages.txt` | scVI integration of the upstream preprocessing only (GPU) |

Full lists: `environment/scanpy_packages.txt`, `environment/bioconductor_packages.tsv`, `environment/scvi-tools_packages.txt`
(the same images as in the earlier TBI analysis; inventories copied unchanged).

## Figures and tables

The shipped figures and tables were rendered with Python 3.12.13 and the packages in
`environment/figure_python_packages.txt` (matplotlib 3.11.2, pandas 2.3.3, numpy 2.5.3, scipy 1.18.1, pillow 12.3.0,
openpyxl 3.1.5; the list is the complete environment, of which only these and their dependencies are imported).
`figures/figstyle.py` is the author's figure-style module (vendored, v0.4) with the profile `figures/figstyle.toml`.
The Arial TrueType fonts must be installed (for example in `~/.local/share/fonts/`); they are not distributed and the
scripts stop rather than substitute another font. With a different matplotlib or font build, the PDF and PNG bytes can
differ while the panel source data stay identical.

## Resources used in the original run

Per-study cell-level steps: 4 CPUs and 48–64 GB per dataset (Slurm arrays; see the `*.sbatch` files). Most other steps:
a few CPUs, minutes to an hour. Figures and tables: a workstation, minutes.
