#!/bin/bash
#SBATCH --job-name=selection_regional
#SBATCH --output=analyses/selection_signatures/logs/selection_regional_%A_%a.out
#SBATCH --error=analyses/selection_signatures/logs/selection_regional_%A_%a.err
#SBATCH --array=1-2
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=02:00:00
set -euo pipefail
source /admin/software/miniforge3/etc/profile.d/conda.sh
conda activate /data1/xavierj/carlos/conda_envs/pgap2
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
SCRIPTS=/data1/xavierj/carlos/bsi_prediction/code/scripts/selection_signatures
python "${SCRIPTS}/test_regional_linkage.py"
python "${SCRIPTS}/regional_linkage.py" --region "${SLURM_ARRAY_TASK_ID}"
