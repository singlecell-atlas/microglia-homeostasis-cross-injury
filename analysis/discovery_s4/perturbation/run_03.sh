#!/bin/bash
P=$GLIA_REPO_ROOT; W=$GLIA_DATA_ROOT/discovery_s4/perturbation; B="--bind $GLIA_REPO_ROOT --bind $GLIA_DATA_ROOT"
PY="apptainer exec $B ${SCANPY_SIF:?path to scanpy.sif} python $P/analysis/discovery_s4/perturbation/03_il1_plx.py"
$PY write
for g in GSE228309 GSE196121; do apptainer exec $B ${BIOC_SIF:?path to bioconductor.sif} Rscript $P/analysis/discovery_s4/common_score.R $W/${g}_log2.tsv.gz $W/${g}_sheet.tsv $W/${g}_scores.tsv log2; done
$PY contrast
