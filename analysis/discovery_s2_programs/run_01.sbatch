#!/bin/bash
#SBATCH --job-name=P0003-s2-progs
#SBATCH --partition=analysis
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x_%j.log
# Usage: sbatch run_01.sbatch <variant> <family>
apptainer exec --bind $GLIA_REPO_ROOT --bind $GLIA_DATA_ROOT \
  ${BIOC_SIF:?path to bioconductor.sif} \
  Rscript $GLIA_REPO_ROOT/analysis/discovery_s2_programs/01_programme_scores.R "$1" "$2"
