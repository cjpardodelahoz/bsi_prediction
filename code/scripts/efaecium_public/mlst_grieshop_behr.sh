#!/bin/bash
#SBATCH --job-name=mlst_grieshop_behr
#SBATCH --output=logs/mlst_grieshop_behr_%j.out
#SBATCH --error=logs/mlst_grieshop_behr_%j.err
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=1:00:00
#SBATCH --partition=cpu

# Auto-scheme MLST typing for the Grieshop/Behr et al. (Nature) local genome
# collection. Unlike mlst_efaecium_pub.sh (which forces --scheme efaecium),
# this collection includes multiple Enterococcus species (some isolates are
# not E. faecium), so mlst is run without a fixed scheme: it BLASTs against
# all PubMLST schemes and reports the best-matching scheme per genome, which
# doubles as a lightweight species call alongside the ST assignment.
#
# Submit:
#   source hpc_helpers.sh
#   hpc-sync-submit code/scripts/efaecium_public/mlst_grieshop_behr.sh

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh
conda activate mlst

PROJECT=/data1/xavierj/carlos/bsi_prediction
ANA=${PROJECT}/analyses/efaecium_public/grieshop_behr
FASTA_DIR=${ANA}/fastas
OUT_DIR=${ANA}/mlst

mkdir -p "${PROJECT}/logs" "${OUT_DIR}"

N=$(ls "${FASTA_DIR}"/*.fna 2>/dev/null | wc -l)
echo "[$(date)] ${N} Grieshop/Behr FASTAs"

echo "[$(date)] Running auto-scheme MLST..."
mlst \
    --threads "${SLURM_CPUS_PER_TASK}" \
    "${FASTA_DIR}"/*.fna \
    > "${OUT_DIR}/grieshop_behr_mlst.tsv"

echo "[$(date)] MLST complete → ${OUT_DIR}/grieshop_behr_mlst.tsv"
