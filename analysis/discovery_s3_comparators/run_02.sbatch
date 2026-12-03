#!/bin/bash
# discovery_s3_comparators / R steps. Inputs are small pseudobulks in the workspace; same resources as discovery_s2_programs/run_01.
#   sbatch run_02.sbatch scores <clean|clean_amb>          comparator programme + gene-level effects (02_scores.R)
#   sbatch run_02.sbatch sig_cmp <clean|clean_amb>         comparators, Koupourtidou signature as extra sets
#   sbatch run_02.sbatch sig_tbi <clean|clean_amb>         v4 TBI tests, Koupourtidou signature as extra sets (discovery_s2_programs/01)
#SBATCH -J p0003_s3_R
#SBATCH -p analysis
#SBATCH -c 2
#SBATCH --mem=24G
#SBATCH -t 02:00:00
#SBATCH -o logs/R_%x_%j.log
P=$GLIA_REPO_ROOT; SIG=$P/results/discovery_s3_comparators/koupourtidou_signature.tsv
rs() { apptainer exec --bind $GLIA_REPO_ROOT --bind $GLIA_DATA_ROOT ${BIOC_SIF:?path to bioconductor.sif} Rscript "$@"; }
case "$1" in
  scores)  rs $P/analysis/discovery_s3_comparators/02_scores.R "$2" ;;
  sig_cmp) rs $P/analysis/discovery_s3_comparators/02_scores.R "$2" "$SIG" ;;
  sig_tbi) rs $P/analysis/discovery_s2_programs/01_programme_scores.R "$2" curated "$SIG" ;;
esac
