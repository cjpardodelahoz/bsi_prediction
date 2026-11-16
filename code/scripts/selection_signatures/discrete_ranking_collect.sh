#!/bin/bash
#SBATCH --job-name=discrete_collect
#SBATCH --output=analyses/selection_signatures/logs/discrete_collect_%j.out
#SBATCH --error=analyses/selection_signatures/logs/discrete_collect_%j.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:20:00
set -euo pipefail
source /admin/software/miniforge3/etc/profile.d/conda.sh
conda activate /data1/xavierj/carlos/conda_envs/pgap2
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
SCRIPTS=/data1/xavierj/carlos/bsi_prediction/code/scripts/selection_signatures
python "${SCRIPTS}/test_discrete_ranking.py"
python "${SCRIPTS}/discrete_ranking.py" --collect
