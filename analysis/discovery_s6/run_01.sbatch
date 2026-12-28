#!/bin/bash
# discovery_s6 / 01 alternative homeostatic scores (D90). Compute follows data: TBI h5ads on gpu-01, comparators and the two
# corroboration datasets on gpu-03. Submit via slurm-ops (see handoff):
#   NODE=gpu-01 -w gpu-01 --array=0-3%2 ; NODE=gpu-03 -w gpu-03 --array=0-7
#SBATCH -J p0003_s6_alt
#SBATCH -p analysis
#SBATCH -c 4
#SBATCH --mem=64G
#SBATCH -t 04:00:00
#SBATCH -o logs/alt_%a_%N.log
if [ "$NODE" = "gpu-01" ]; then ST=(GSE269748 GSE277487 GSE290150 GSE180862); else ST=(GSE174574 GSE245386 GSE332910 GSE349751 GSE319066 GSE226207 GSE175430 GSE328709); fi
S=${ST[$SLURM_ARRAY_TASK_ID]}
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
apptainer exec --bind $GLIA_REPO_ROOT --bind $GLIA_DATA_ROOT \
  ${SCANPY_SIF:?path to scanpy.sif} \
  /opt/conda/bin/python $GLIA_REPO_ROOT/analysis/discovery_s6/01_alt_scores.py --study $S
