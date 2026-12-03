#!/bin/bash
P=$GLIA_REPO_ROOT; W=$GLIA_DATA_ROOT/discovery_s4/assay/x; B="--bind $GLIA_REPO_ROOT --bind $GLIA_DATA_ROOT"
PY="apptainer exec $B ${SCANPY_SIF:?path to scanpy.sif} python $P/analysis/discovery_s4/assay/03_assay_contrasts.py"
$PY write
for f in inex exon; do for p in LiveCells LiveNuclei FixedNuclei; do
  apptainer exec $B ${BIOC_SIF:?path to bioconductor.sif} Rscript $P/analysis/discovery_s4/common_score.R $W/${f}_${p}_counts.tsv.gz $W/${f}_${p}_samples.tsv $W/${f}_${p}_scores.tsv; done; done
$PY contrast
