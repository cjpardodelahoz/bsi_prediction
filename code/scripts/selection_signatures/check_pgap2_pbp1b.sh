#!/bin/bash
#SBATCH --job-name=pgap2_pbp1b_check
#SBATCH --output=analyses/selection_signatures/logs/pgap2_pbp1b_check_%j.out
#SBATCH --error=analyses/selection_signatures/logs/pgap2_pbp1b_check_%j.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
set -euo pipefail
source /admin/software/miniforge3/etc/profile.d/conda.sh
conda activate /data1/xavierj/carlos/conda_envs/pgap2
export PATH="/data1/xavierj/carlos/conda_envs/hmmerseqkit/bin:${PATH}"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
PROJECT=${PROJECT:-/data1/xavierj/carlos/bsi_prediction}
python "${PROJECT}/code/scripts/selection_signatures/check_pgap2_pbp1b.py" --project "${PROJECT}"
