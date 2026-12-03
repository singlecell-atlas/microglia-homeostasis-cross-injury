#!/bin/bash
# discovery_s4 / cellstate / 01: per-cell programme scores. Compute follows data: TBI h5ads on gpu-01, comparators on gpu-03.
# Submit: sbatch --export=NODE=gpu-01 -w gpu-01 --array=0-4%2 run_01.sbatch   (TBI; at most 2 concurrent on the control node)
#         sbatch --export=NODE=gpu-03 -w gpu-03 --array=0-5 run_01.sbatch     (comparators)
#SBATCH -J p0003_s4_cells
#SBATCH -p analysis
#SBATCH -c 4
#SBATCH --mem=64G
#SBATCH -t 04:00:00
#SBATCH -o logs/cells_%x_%a_%N.log
if [ "$NODE" = "gpu-01" ]; then ST=(GSE269748 GSE277487 GSE290150 GSE180862 GSE271769); else ST=(GSE174574 GSE245386 GSE332910 GSE349751 GSE319066 GSE226207); fi
S=${ST[$SLURM_ARRAY_TASK_ID]}
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 NUMBA_NUM_THREADS=4
apptainer exec --bind $GLIA_REPO_ROOT --bind $GLIA_DATA_ROOT \
  ${SCANPY_SIF:?path to scanpy.sif} \
  /opt/conda/bin/python $GLIA_REPO_ROOT/analysis/discovery_s4/cellstate/01_cells.py --study $S
