#!/bin/bash
# discovery_s3_comparators / 00: fetch processed count matrices (no raw reads) of the comparator datasets selected in
# docs/analysis_plans/stage3_analysis_plan.md, to node-local storage on gpu-03 (new research data go to gpu-03; EXECUTION_POLICY §4).
# gpu-03 has no ~/.curlrc, so the platform throttle (1525 KB/s per stream; ~12.5 MB/s aggregate target) is passed explicitly;
# at most 2 streams. Completeness check = byte size against GEO filelist.txt (GEO publishes no MD5 for supplementary files).
#SBATCH -J p0003_s3_fetch
#SBATCH -p analysis
#SBATCH -c 2
#SBATCH --mem=2G
#SBATCH -t 04:00:00
#SBATCH -o logs/fetch_%j.log
set -euo pipefail
ROOT=$GLIA_DATA_ROOT/comparators/raw
META=$GLIA_REPO_ROOT/results/discovery_s3_comparators/geo_meta
RATE=1525k
# study : GSM list (only the arms used: wild-type/vehicle/control arms and their controls)
declare -A SEL=(
  [GSE174574]="GSM5319987 GSM5319988 GSM5319989 GSM5319990 GSM5319991 GSM5319992"
  [GSE245386]="GSM7841720 GSM7841721 GSM7841722 GSM7841723 GSM7841724"
  [GSE332910]="GSM9755186 GSM9755188 GSM9755190 GSM9755192 GSM9755194 GSM9755196 GSM9755198 GSM9755200 GSM9755202 GSM9755204 GSM9755206 GSM9755208 GSM9755210 GSM9755212 GSM9755214"
  [GSE319066]="GSM9509105 GSM9509106 GSM9509107 GSM9509108 GSM9509109 GSM9509110"
  [GSE226207]="GSM7068147 GSM7068148 GSM7068149 GSM7068152 GSM7068153 GSM7068156 GSM7068157 GSM7068158 GSM7068159 GSM7068160"
)
list=$(mktemp)
for S in "${!SEL[@]}"; do
  for G in ${SEL[$S]}; do
    awk -F'\t' -v g="$G" '$2 ~ "^"g"_" {print $2"\t"$4}' "$META/$S.filelist.txt" | while IFS=$'\t' read -r f sz; do
      echo -e "$S\t$f\t$sz\thttps://ftp.ncbi.nlm.nih.gov/geo/samples/${G:0:7}nnn/$G/suppl/$f" >> "$list"
    done
  done
done
# series-level files (GSE349751 deposits one aggregated h5 + the aggregation table)
for f in GSE349751_filtered_feature_bc_matrix.h5 GSE349751_aggregation.csv.gz; do
  echo -e "GSE349751\t$f\t-\thttps://ftp.ncbi.nlm.nih.gov/geo/series/GSE349nnn/GSE349751/suppl/$f" >> "$list"
done
echo "files: $(wc -l < "$list")"
fetch() {  # study file size url
  local d="$ROOT/$1/files"; mkdir -p "$d"; local o="$d/$2"
  if [ -s "$o" ] && { [ "$3" = "-" ] || [ "$(stat -c %s "$o")" = "$3" ]; }; then echo "have $2"; return 0; fi
  curl -sS --fail --retry 5 --retry-delay 20 --limit-rate "$RATE" -o "$o.part" "$4" && mv "$o.part" "$o"
  if [ "$3" != "-" ] && [ "$(stat -c %s "$o")" != "$3" ]; then echo "SIZE MISMATCH $2"; return 1; fi
  echo "ok $2 $(stat -c %s "$o")"
}
export -f fetch; export ROOT RATE
tr '\t' '\n' < "$list" | xargs -d '\n' -n 4 -P 2 bash -c 'fetch "$@"' _
rm -f "$list"
# GSE332910 snRNA tarballs: unpack in place (one directory per library)
for t in "$ROOT"/GSE332910/files/GSM*_snRNA-seq_*.tar.gz; do
  d="${t%.tar.gz}"; [ -d "$d" ] || { mkdir -p "$d" && tar xzf "$t" -C "$d"; }
done
du -sh "$ROOT"/*
echo FETCH DONE
