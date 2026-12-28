#!/usr/bin/env bash
# Regenerate all figure packages (PDF, 600-dpi PNG and panel source data) into $GLIA_FIGURE_OUTPUT_DIR.
# Run from the repository root with a Python environment as in docs/ENVIRONMENT.md and Arial installed.
# Figure 5 needs the GEO images (external/fetch_gse313407_images.sh); the other figures need no external files.
set -euo pipefail
export GLIA_REPO_ROOT=${GLIA_REPO_ROOT:-$PWD}
export GLIA_FIGURE_OUTPUT_DIR=${GLIA_FIGURE_OUTPUT_DIR:-$PWD/regenerated/figures}   # keeps the shipped files untouched
mkdir -p "$GLIA_FIGURE_OUTPUT_DIR"
PY=${PYTHON:-python3}
for f in Fig1 Fig2 Fig3 Fig4 Fig5 Fig6 FigS1 FigS2 FigS3 FigS4 FigS5 FigS6 FigS7 FigS8 FigS9 FigS10 FigS11 GA; do
  echo "== $f"; "$PY" "figures/$f/$f.py"
done
