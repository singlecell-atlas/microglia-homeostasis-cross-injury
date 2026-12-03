#!/bin/bash
#SBATCH -J p0003_contam
#SBATCH -p analysis
#SBATCH -c 4
#SBATCH --mem=48G
#SBATCH -t 06:00:00
#SBATCH -o logs/log_%x_%a.txt
#SBATCH --array=4,6,0-3,5,7-8
ST=(GSE101901 GSE160763 GSE180862 GSE206940 GSE290150 GSE247339 GSE269748 GSE271769 GSE277487)
S=${ST[$SLURM_ARRAY_TASK_ID]}
apptainer exec --bind $GLIA_REPO_ROOT --bind $GLIA_DATA_ROOT ${SCANPY_SIF:?path to scanpy.sif} /opt/conda/bin/python $GLIA_REPO_ROOT/analysis/upstream/contamination_v4/01_cells.py --study $S
