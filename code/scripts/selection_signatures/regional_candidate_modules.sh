#!/bin/bash
#SBATCH --job-name=selection_modules
#SBATCH --output=analyses/selection_signatures/logs/selection_modules_%A_%a.out
#SBATCH --error=analyses/selection_signatures/logs/selection_modules_%A_%a.err
#SBATCH --array=1-4
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:40:00
set -euo pipefail
source /admin/software/miniforge3/etc/profile.d/conda.sh
conda activate /data1/xavierj/carlos/conda_envs/pgap2
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
SCRIPTS=/data1/xavierj/carlos/bsi_prediction/code/scripts/selection_signatures
python "${SCRIPTS}/test_regional_candidate_modules.py"
case "${SLURM_ARRAY_TASK_ID}" in
    1) REGION=1900_2100kb; METRIC=ari ;;
    2) REGION=1900_2100kb; METRIC=r2 ;;
    3) REGION=2400_2500kb; METRIC=ari ;;
    4) REGION=2400_2500kb; METRIC=r2 ;;
    *) echo "[ERROR] Unknown array task" >&2; exit 1 ;;
esac
python "${SCRIPTS}/regional_candidate_modules.py" --region "${REGION}" --metric "${METRIC}"
