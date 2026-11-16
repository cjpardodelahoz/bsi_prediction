#!/bin/bash
#SBATCH --job-name=family_report
#SBATCH --output=analyses/selection_signatures/logs/family_report_%j.out
#SBATCH --error=analyses/selection_signatures/logs/family_report_%j.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=02:00:00
set -euo pipefail
source /admin/software/miniforge3/etc/profile.d/conda.sh
SCRIPTS=/data1/xavierj/carlos/bsi_prediction/code/scripts/selection_signatures
ROOT=/data1/xavierj/carlos/bsi_prediction/analyses/selection_signatures/family_discovery
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
conda activate /data1/xavierj/carlos/conda_envs/pgap2
python "${SCRIPTS}/family_report.py"
conda activate /data1/xavierj/carlos/conda_envs/r-4.4.2
Rscript "${SCRIPTS}/plot_family_discovery.R"
printf 'status\ncomplete\n' > "${ROOT}/report/complete.tsv"
