#!/bin/bash
#SBATCH --job-name=family_plots
#SBATCH --output=analyses/selection_signatures/logs/family_plots_%j.out
#SBATCH --error=analyses/selection_signatures/logs/family_plots_%j.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:20:00
set -euo pipefail
source /admin/software/miniforge3/etc/profile.d/conda.sh
conda activate /data1/xavierj/carlos/conda_envs/r-4.4.2
ROOT=/data1/xavierj/carlos/bsi_prediction/analyses/selection_signatures/family_discovery
[[ -s "${ROOT}/report/complete.tsv" ]] || { echo "[ERROR] Report is incomplete" >&2; exit 1; }
Rscript /data1/xavierj/carlos/bsi_prediction/code/scripts/selection_signatures/plot_family_discovery.R
