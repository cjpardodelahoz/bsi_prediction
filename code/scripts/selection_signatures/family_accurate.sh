#!/bin/bash
#SBATCH --job-name=family_accurate
#SBATCH --output=analyses/selection_signatures/logs/family_accurate_%A_%a.out
#SBATCH --error=analyses/selection_signatures/logs/family_accurate_%A_%a.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=06:00:00
set -euo pipefail
source /admin/software/miniforge3/etc/profile.d/conda.sh
conda activate /data1/xavierj/carlos/conda_envs/pgap2
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python /data1/xavierj/carlos/bsi_prediction/code/scripts/selection_signatures/family_accurate.py --task "${SLURM_ARRAY_TASK_ID}"
