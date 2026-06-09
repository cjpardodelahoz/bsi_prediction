#!/bin/bash
#SBATCH --job-name=genomad_db
#SBATCH --output=log/enterococcus_diversity_III/genomad_db_%j.out
#SBATCH --error=log/enterococcus_diversity_III/genomad_db_%j.err
#SBATCH --time=04:00:00
#SBATCH --mem=8G
#SBATCH -c 2
#SBATCH --partition=cpu

set -euo pipefail

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate genomad

GENOMAD_DB=/data1/xavierj/carlos/dbs/genomad_db
mkdir -p "${GENOMAD_DB}"

echo "[1/1] Downloading geNomad database to ${GENOMAD_DB}..."
genomad download-database "${GENOMAD_DB}"
echo "[1/1] geNomad DB done"
echo "[DONE] $(date)"
