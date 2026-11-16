#!/bin/bash
#SBATCH --job-name=selection_region_verify
#SBATCH --output=analyses/selection_signatures/logs/selection_region_verify_%j.out
#SBATCH --error=analyses/selection_signatures/logs/selection_region_verify_%j.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
set -euo pipefail
source /admin/software/miniforge3/etc/profile.d/conda.sh
conda activate /data1/xavierj/carlos/conda_envs/pgap2
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python /data1/xavierj/carlos/bsi_prediction/code/scripts/selection_signatures/regional_linkage_verify.py
