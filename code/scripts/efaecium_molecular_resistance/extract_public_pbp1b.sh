#!/bin/bash
#SBATCH --job-name=pbp1b_public_extract
#SBATCH --output=logs/pbp1b_public_extract_%j.out
#SBATCH --error=logs/pbp1b_public_extract_%j.err
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=2:00:00

# Phase III of efaecium_molecular_resistance.qmd — extract pbp1B protein
# sequences from the 1,910 already Prokka-annotated public E. faecium genomes
# (analyses/efaecium_public/prokka/*/*.gbk; same E. faecium DO reference gene
# naming as the patient genomes, confirmed pbp1B / "penicillin-binding
# protein 1b"). No new annotation or BLAST search needed — pbp1B is pulled
# directly from the existing Prokka GBKs with the generic extract_gene_aa.py
# helper.
#
# Submit after syncing code/ and software/custom/:
#   source hpc_helpers.sh
#   hpc-sync-submit code/scripts/efaecium_molecular_resistance/extract_public_pbp1b.sh software/custom

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh
conda activate biopython

PROJECT=/data1/xavierj/carlos/bsi_prediction
PROKKA_DIR=${PROJECT}/analyses/efaecium_public/prokka
OUT=${PROJECT}/analyses/efaecium_molecular_resistance/public_survey
mkdir -p "${PROJECT}/logs" "${OUT}"

N_GBK=$(find "${PROKKA_DIR}" -name '*.gbk' | wc -l)
echo "[$(date)] Found ${N_GBK} public genome GBKs"

python3 "${PROJECT}/software/custom/extract_gene_aa.py" \
    "${PROKKA_DIR}"/*/*.gbk \
    -g pbp1B \
    -o "${OUT}" \
    -p "${SLURM_CPUS_PER_TASK}"

N_HITS=$(grep -c '^>' "${OUT}/pbp1B.faa" || true)
echo "[$(date)] pbp1B extracted from ${N_HITS} / ${N_GBK} public genomes"
echo "Output: ${OUT}/pbp1B.faa"
