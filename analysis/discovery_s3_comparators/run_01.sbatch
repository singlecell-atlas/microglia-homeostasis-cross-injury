#!/bin/bash
# discovery_s3_comparators / 01 on gpu-03 (comparator data are node-local there). Same resources as contamination_v4/run_01.
#SBATCH -J p0003_s3_proc
#SBATCH -p analysis
#SBATCH -c 4
#SBATCH --mem=48G
#SBATCH -t 06:00:00
#SBATCH -o logs/proc_%a.log
#SBATCH --array=0-5
ST=(GSE174574 GSE245386 GSE332910 GSE349751 GSE319066 GSE226207)
S=${ST[$SLURM_ARRAY_TASK_ID]}
apptainer exec --bind $GLIA_REPO_ROOT --bind $GLIA_DATA_ROOT \
  ${SCANPY_SIF:?path to scanpy.sif} \
  /opt/conda/bin/python $GLIA_REPO_ROOT/analysis/discovery_s3_comparators/01_process.py --study $S
