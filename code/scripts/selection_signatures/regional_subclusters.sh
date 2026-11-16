#!/bin/bash
#SBATCH --job-name=selection_subclusters
#SBATCH --output=analyses/selection_signatures/logs/selection_subclusters_%A_%a.out
#SBATCH --error=analyses/selection_signatures/logs/selection_subclusters_%A_%a.err
#SBATCH --array=1-2
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
set -euo pipefail
source /admin/software/miniforge3/etc/profile.d/conda.sh
conda activate /data1/xavierj/carlos/conda_envs/pgap2
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
SCRIPTS=/data1/xavierj/carlos/bsi_prediction/code/scripts/selection_signatures
python "${SCRIPTS}/test_regional_subclusters.py"
case "${SLURM_ARRAY_TASK_ID}" in
    1) METRIC=ari ;;
    2) METRIC=r2 ;;
    *) echo "[ERROR] Unknown task" >&2; exit 1 ;;
esac
python "${SCRIPTS}/regional_subclusters.py" --metric "${METRIC}"
