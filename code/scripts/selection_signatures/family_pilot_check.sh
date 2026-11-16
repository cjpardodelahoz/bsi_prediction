#!/bin/bash
#SBATCH --job-name=family_pilot_check
#SBATCH --output=analyses/selection_signatures/logs/family_pilot_check_%j.out
#SBATCH --error=analyses/selection_signatures/logs/family_pilot_check_%j.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
set -euo pipefail
source /admin/software/miniforge3/etc/profile.d/conda.sh
conda activate /data1/xavierj/carlos/conda_envs/pgap2
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python /data1/xavierj/carlos/bsi_prediction/code/scripts/selection_signatures/family_pilot_check.py
