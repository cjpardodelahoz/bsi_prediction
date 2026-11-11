#!/bin/bash
#SBATCH --job-name=pgap2_grid_report
#SBATCH --output=analyses/selection_signatures/logs/pgap2_grid_report_%j.out
#SBATCH --error=analyses/selection_signatures/logs/pgap2_grid_report_%j.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
set -euo pipefail
source /admin/software/miniforge3/etc/profile.d/conda.sh
PROJECT=${PROJECT:-/data1/xavierj/carlos/bsi_prediction}
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
conda activate /data1/xavierj/carlos/conda_envs/pgap2
python "${PROJECT}/code/scripts/selection_signatures/pgap2_grid.py" --project "${PROJECT}" --collect
conda activate /data1/xavierj/carlos/conda_envs/r-4.4.2
Rscript "${PROJECT}/code/scripts/selection_signatures/plot_pgap2_grid.R" "${PROJECT}"
