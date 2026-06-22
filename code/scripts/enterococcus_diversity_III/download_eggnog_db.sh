#!/bin/bash
#
# download_eggnog_db.sh
# One-time job: download eggNOG-mapper DIAMOND database (bacteria subset, ~12 GB)
#
# Run ONCE before run_eggnog.sh. Check if DB already exists before submitting.
#
# Usage:
#   ssh pardodc@islogin01.mskcc.org "sbatch --chdir=/data1/xavierj/carlos/bsi_prediction" \
#     < code/scripts/enterococcus_diversity_III/download_eggnog_db.sh

#SBATCH --job-name=eggnog_db_dl
#SBATCH --mem=8G
#SBATCH -c 4
#SBATCH --time=04:00:00
#SBATCH --error=log/enterococcus_diversity_III/eggnog_db_dl_%j.err
#SBATCH --output=log/enterococcus_diversity_III/eggnog_db_dl_%j.out
#SBATCH --partition=cpu

set -euo pipefail

source "$(conda info --base)/etc/profile.d/conda.sh"
source activate /data1/xavierj/carlos/conda_envs/eggnog

DB_DIR=/data1/xavierj/carlos/dbs/eggnog_db
mkdir -p "${DB_DIR}"

echo "[INFO] Downloading eggNOG-mapper DIAMOND database to ${DB_DIR}"
echo "[INFO] This downloads the full DIAMOND db (~7 GB) + annotation files (~5 GB)"

# Download: diamond db + annotations (no HMM profiles — DIAMOND mode only)
download_eggnog_data.py \
    --data_dir "${DB_DIR}" \
    -y \
    -M \
    2>&1 | tee "${DB_DIR}/download.log"

echo "[INFO] Verifying database files..."
ls -lh "${DB_DIR}/"

echo "[DONE] eggNOG database ready at ${DB_DIR}"
