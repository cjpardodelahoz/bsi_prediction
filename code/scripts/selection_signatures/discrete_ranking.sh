#!/bin/bash
#SBATCH --job-name=discrete_rank
#SBATCH --output=analyses/selection_signatures/logs/discrete_rank_%A_%a.out
#SBATCH --error=analyses/selection_signatures/logs/discrete_rank_%A_%a.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
set -euo pipefail
source /admin/software/miniforge3/etc/profile.d/conda.sh
conda activate /data1/xavierj/carlos/conda_envs/pgap2
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python /data1/xavierj/carlos/bsi_prediction/code/scripts/selection_signatures/test_discrete_ranking.py
python /data1/xavierj/carlos/bsi_prediction/code/scripts/selection_signatures/discrete_ranking.py --task "${SLURM_ARRAY_TASK_ID}"
