#!/bin/bash
#SBATCH --job-name=mlst_efaecium_pub
#SBATCH --output=logs/mlst_efaecium_pub_%j.out
#SBATCH --error=logs/mlst_efaecium_pub_%j.err
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=2:00:00

# MLST typing for the QC-passing E. faecium public genomes
# (≥90% completeness, ≤5% contamination after CheckM2).
#
# Prerequisite: CheckM2 done; filter_efaecium_qc.R run locally to produce
#   analyses/efaecium_public/qc_pass_accessions.txt
#
# Submit:
#   source hpc_helpers.sh
#   hpc-sync-submit code/scripts/efaecium_public/mlst_efaecium_pub.sh

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh
conda activate mlst

PROJECT=/data1/xavierj/carlos/bsi_prediction
ANA=${PROJECT}/analyses/efaecium_public
FASTA_DIR=${ANA}/genomes/fastas_qc_pass
OUT_DIR=${ANA}/mlst
ACCS_FILE=${ANA}/qc_pass_accessions.txt

mkdir -p "${PROJECT}/logs" "${FASTA_DIR}" "${OUT_DIR}"

if [[ ! -f "${ACCS_FILE}" ]]; then
    echo "[ERROR] ${ACCS_FILE} not found — run CheckM2 and filter_efaecium_qc.R first" >&2
    exit 1
fi

# Symlink QC-pass FASTAs
echo "[$(date)] Staging QC-pass FASTAs..."
while read acc; do
    src="${ANA}/genomes/fastas/${acc}.fna"
    if [[ -f "${src}" ]]; then
        ln -sf "${src}" "${FASTA_DIR}/${acc}.fna"
    fi
done < "${ACCS_FILE}"

N=$(ls "${FASTA_DIR}"/*.fna 2>/dev/null | wc -l)
echo "[$(date)] ${N} QC-pass FASTAs"

echo "[$(date)] Running MLST..."
mlst \
    --scheme  efaecium \
    --threads "${SLURM_CPUS_PER_TASK}" \
    "${FASTA_DIR}"/*.fna \
    > "${OUT_DIR}/efaecium_mlst.tsv"

echo "[$(date)] MLST complete → ${OUT_DIR}/efaecium_mlst.tsv"
