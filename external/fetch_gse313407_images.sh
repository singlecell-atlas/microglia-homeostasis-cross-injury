#!/usr/bin/env bash
# Download the two deposited GEO tissue images (and their Visium scale factors) needed to redraw Figure 5b-g.
# These files are third-party material and are NOT distributed in this repository (see THIRD_PARTY_NOTICES.md).
# Usage: external/fetch_gse313407_images.sh [target_dir]      (default: external/GSE313407)
set -euo pipefail
OUT=${1:-"$(dirname "$0")/GSE313407"}; mkdir -p "$OUT"
BASE=https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9367nnn
# expected SHA-256 of the decompressed files (the copies used for the published figure)
declare -A SUM=(
  [GSM9367525_L0-33043.tissue_hires_image.png]=aafc1463f17bbc424e607bdab644a40c94cf9ea839ecb48dbd0a7fb13554ab32
  [GSM9367525_L0-33043.scalefactors_json.json]=96b32496f980ef6027a83d58f4d8fe714c5418c446b67758097ebeb60faef9a0
  [GSM9367528_L0-33046.tissue_hires_image.png]=985579ecba6a1f5fb0eb1ff95db45ce816d2f9c954d6c7a19d0b637bc7d64b83
  [GSM9367528_L0-33046.scalefactors_json.json]=78c6591d935c9efd98ed189a2f490f72568db557966986e27ae36e48da3246b6 )
for f in "${!SUM[@]}"; do
  gsm=${f%%_*}
  [ -s "$OUT/$f" ] || curl -fsSL --retry 3 "$BASE/$gsm/suppl/$f.gz" | gunzip -c > "$OUT/$f"
  echo "${SUM[$f]}  $OUT/$f" | sha256sum -c -
done
