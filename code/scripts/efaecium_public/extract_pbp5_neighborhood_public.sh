#!/bin/bash
#SBATCH --job-name=nbhd_public
#SBATCH --output=logs/nbhd_public_%j.out
#SBATCH --error=logs/nbhd_public_%j.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=2:00:00

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh
conda activate biopython

PROJECT=/data1/xavierj/carlos/bsi_prediction
cd "${PROJECT}"

echo "[$(date)] Starting pbp5 neighborhood extraction for public genomes"
python3 code/scripts/efaecium_public/extract_pbp5_neighborhood_public.py
echo "[$(date)] Done"
