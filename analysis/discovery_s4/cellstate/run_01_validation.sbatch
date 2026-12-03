#!/bin/bash
# discovery_s4 / cellstate / 01 for the Stage 4d held-out validation sets (plan stage4d 4d-CS). Data on gpu-03.
# Submit: sbatch -w gpu-03 --array=0-1 run_01_validation.sbatch
#SBATCH -J p0003_s4d_cells
#SBATCH -p analysis
#SBATCH -c 4
#SBATCH --mem=48G
#SBATCH -t 03:00:00
#SBATCH -o logs/cells_%x_%a_%N.log
ST=(GSE328709 GSE175430)
S=${ST[$SLURM_ARRAY_TASK_ID]}
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 NUMBA_NUM_THREADS=4
apptainer exec --bind $GLIA_REPO_ROOT --bind $GLIA_DATA_ROOT \
  ${SCANPY_SIF:?path to scanpy.sif} \
  /opt/conda/bin/python $GLIA_REPO_ROOT/analysis/discovery_s4/cellstate/01_cells.py --study $S
