#!/bin/bash
# discovery_s4 fetch (plan: docs/analysis_plans/stage4b_analysis_plan.md): processed files only, to gpu-03 node-local storage.
# gpu-03 has no ~/.curlrc, so the environment-wide per-process limit is passed explicitly; 2 streams.
#SBATCH -J p0003_s4_fetchp
#SBATCH -p analysis
#SBATCH -c 2
#SBATCH --mem=4G
#SBATCH -t 08:00:00
#SBATCH -o logs/fetch_%j.log
D=$GLIA_DATA_ROOT/discovery_s4; mkdir -p $D/proteomics/{PXD011418,PXD051093,PXD053772,PXD055505,PXD033628,PXD031930,PXD055588,PXD008906,PXD025077}
cd $D
cut -f1,2 $GLIA_REPO_ROOT/analysis/discovery_s4/fetch/urls_proteomics.tsv | \
  xargs -P 1 -L 1 $GLIA_REPO_ROOT/analysis/discovery_s4/fetch/fetch_one.sh
ls -la $D/*
