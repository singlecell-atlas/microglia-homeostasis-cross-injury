#!/bin/bash
# discovery_s4 / perturbation: phase 1 (inputs) -> common_score.R -> phase 2 (contrasts). Run on gpu-03 inside an allocation.
S=$1; P=$GLIA_REPO_ROOT; W=$GLIA_DATA_ROOT/discovery_s4/perturbation/score
B="--bind $GLIA_REPO_ROOT --bind $GLIA_DATA_ROOT"
PY="apptainer exec $B ${SCANPY_SIF:?path to scanpy.sif} python $P/analysis/discovery_s4/perturbation/02_contrasts.py $S"
$PY | grep PENDING | sed 's/PENDING //' | tr ' ' '\n' | while read t; do [ -z "$t" ] && continue
  apptainer exec $B ${BIOC_SIF:?path to bioconductor.sif} Rscript $P/analysis/discovery_s4/common_score.R $W/${t}_counts.tsv.gz $W/${t}_samples.tsv $W/${t}_scores.tsv; done
$PY
