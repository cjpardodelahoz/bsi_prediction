#!/bin/bash
#SBATCH --job-name=call_pbp1b_genotypes
#SBATCH --output=logs/call_pbp1b_genotypes_%j.out
#SBATCH --error=logs/call_pbp1b_genotypes_%j.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=01:00:00

# Runs call_pbp1b_genotypes.py --faa on both the MAG survey (Phase II, 260
# sequences) and public genome survey (Phase III, 17,495 sequences) pbp1B.faa
# outputs, producing per-genome genotype-call TSVs for
# code/scripts/efaecium_molecular_resistance/plot_pbp1b_survey.R.
#
# Submit after syncing code/:
#   source hpc_helpers.sh
#   hpc-sync-submit code/scripts/efaecium_molecular_resistance/call_pbp1b_genotypes.sh

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh
conda activate biopython

PROJECT=/data1/xavierj/carlos/bsi_prediction
cd "${PROJECT}"
mkdir -p logs

SCRIPT=code/scripts/efaecium_molecular_resistance/call_pbp1b_genotypes.py

MAG_FAA=analyses/efaecium_molecular_resistance/mag_survey/pbp1B.faa
MAG_OUT=analyses/efaecium_molecular_resistance/mag_survey/mag_pbp1b_genotypes.tsv

PUBLIC_FAA=analyses/efaecium_molecular_resistance/public_survey/pbp1B.faa
PUBLIC_OUT=analyses/efaecium_molecular_resistance/public_survey/public_pbp1b_genotypes.tsv

echo "[$(date)] Calling genotypes for MAG survey (${MAG_FAA})..."
python3 "${SCRIPT}" --faa "${MAG_FAA}" --out "${MAG_OUT}"

echo "[$(date)] Calling genotypes for public genome survey (${PUBLIC_FAA})..."
python3 "${SCRIPT}" --faa "${PUBLIC_FAA}" --out "${PUBLIC_OUT}"

echo "[$(date)] Done."
