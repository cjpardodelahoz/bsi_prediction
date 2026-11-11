#!/bin/bash
#SBATCH --job-name=pbp1b_neighborhood
#SBATCH --output=analyses/selection_signatures/logs/pbp1b_neighborhood_%j.out
#SBATCH --error=analyses/selection_signatures/logs/pbp1b_neighborhood_%j.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
set -euo pipefail
source /admin/software/miniforge3/etc/profile.d/conda.sh
PROJECT=${PROJECT:-/data1/xavierj/carlos/bsi_prediction}
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
if [[ $# -eq 0 ]]; then
    conda activate /data1/xavierj/carlos/conda_envs/pgap2
    python "${PROJECT}/code/scripts/selection_signatures/pbp1b_neighborhood.py" --project "${PROJECT}"
    python "${PROJECT}/code/scripts/selection_signatures/pbp1b_neighborhood.py" --project "${PROJECT}" --compare-flanks
elif [[ $# -ne 1 || "$1" != "--plot-only" ]]; then
    echo "[ERROR] Usage: $0 [--plot-only]" >&2
    exit 1
fi
conda activate /data1/xavierj/carlos/conda_envs/r-4.4.2
Rscript "${PROJECT}/code/scripts/selection_signatures/plot_pbp1b_neighborhood.R" "${PROJECT}"
