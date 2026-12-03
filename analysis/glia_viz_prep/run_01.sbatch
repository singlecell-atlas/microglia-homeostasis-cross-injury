#!/bin/bash
# GLIA viz prep 01 (visualization-only). Compute follows data: GSE269748 h5ad on gpu-01, GSE174574 on gpu-03.
#SBATCH -J p0003_glia_viz01
#SBATCH -p analysis
#SBATCH -c 4
#SBATCH --mem=48G
#SBATCH -t 03:00:00
#SBATCH -o logs/viz01_%x_%j_%N.log
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 NUMBA_NUM_THREADS=4 NUMBA_CACHE_DIR=/tmp
apptainer exec --bind $GLIA_REPO_ROOT --bind $GLIA_DATA_ROOT \
  ${SCANPY_SIF:?path to scanpy.sif} \
  /opt/conda/bin/python $GLIA_REPO_ROOT/analysis/glia_viz_prep/01_landscape.py --study $STUDY --lab $LAB --h5ad $H5AD
