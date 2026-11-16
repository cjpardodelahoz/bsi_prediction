#!/bin/bash
#SBATCH --job-name=discrete_plot
#SBATCH --output=analyses/selection_signatures/logs/discrete_plot_%j.out
#SBATCH --error=analyses/selection_signatures/logs/discrete_plot_%j.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
set -euo pipefail
source /admin/software/miniforge3/etc/profile.d/conda.sh
conda activate /data1/xavierj/carlos/conda_envs/r-4.4.2
ROOT=/data1/xavierj/carlos/bsi_prediction/analyses/selection_signatures/family_discovery/discrete_ranking_1pct
[[ -s "${ROOT}/complete.tsv" ]] || { echo "[ERROR] Ranking is incomplete" >&2; exit 1; }
Rscript /data1/xavierj/carlos/bsi_prediction/code/scripts/selection_signatures/plot_discrete_ranking.R
