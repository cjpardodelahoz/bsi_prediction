#!/bin/bash
#SBATCH --job-name=pbp1b_variation_profile
#SBATCH --output=logs/pbp1b_variation_profile_%j.out
#SBATCH --error=logs/pbp1b_variation_profile_%j.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=02:00:00

# Runs pbp1b_variation_profile.py on the public genome survey's pbp1B.faa
# (Phase IV of efaecium_molecular_resistance.qmd), producing a per-residue
# mismatch-frequency profile (vs. the 1179C_ST18 "fast"-type reference) for
# code/scripts/efaecium_molecular_resistance/plot_pbp1b_variation_profile.R.
#
# Submit after syncing code/ and document/tables/:
#   source hpc_helpers.sh
#   hpc-sync-submit code/scripts/efaecium_molecular_resistance/pbp1b_variation_profile.sh document/tables

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh
conda activate biopython

PROJECT=/data1/xavierj/carlos/bsi_prediction
cd "${PROJECT}"
mkdir -p logs

SCRIPT=code/scripts/efaecium_molecular_resistance/pbp1b_variation_profile.py

FAA=analyses/efaecium_molecular_resistance/public_survey/pbp1B.faa
GENOTYPES=analyses/efaecium_molecular_resistance/public_survey/public_pbp1b_genotypes.tsv
MANIFEST=document/tables/efaecium_public_genome_manifest.csv
OUT=analyses/efaecium_molecular_resistance/public_survey/pbp1b_variation_profile.tsv

echo "[$(date)] Computing per-residue variation profile for public genome survey..."
python3 "${SCRIPT}" --faa "${FAA}" --genotypes "${GENOTYPES}" --manifest "${MANIFEST}" --out "${OUT}"

echo "[$(date)] Done."
