# Provenance

- `SOURCE_COMMIT`: full hash of the commit of the author's (private) analysis repository from which all code, rendered
  figures, panel source data and supplementary tables were taken.
- `mapping.tsv`: one row per exported file: origin (`git:<commit>` for files read from the source commit; `disk:` for
  git-ignored derived results and other files read from disk; `vendored:`; `authored:` for documentation written for this
  export; `generated:` for files written by the exporter), source path, published path, SHA-256 of the source bytes and
  of the published bytes, and the transformation applied.

Transformations are limited to: machine-specific paths replaced by the `GLIA_*` environment variables (with
repository-relative defaults) or by placeholders in comments; internal directory names mapped to the published ones
(`src/analyses/` → `analysis/`, `manuscript/glia_v1/figures` → `figures/`, …); site-specific Slurm node pins and log paths
removed; configurable output directories for the figure and table builders and a configurable input directory for the
Figure 5 GEO images; absolute paths in the claims-register file column made repository-relative; the GEO
submitter-contact column removed from `metadata/repository_metadata.tsv`; one machine path in a JSON log replaced by a
placeholder; shebang and site-specific comments of the vendored figure-style module generalized. Algorithms, parameters
and statistics are unchanged. The tree was built by a deterministic exporter from the source commit.
