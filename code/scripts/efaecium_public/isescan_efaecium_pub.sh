#!/bin/bash
#SBATCH --job-name=isescan_efaecium_pub
#SBATCH --output=logs/isescan_efaecium_pub_%A_%a.out
#SBATCH --error=logs/isescan_efaecium_pub_%A_%a.err
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=2:00:00
#SBATCH --array=1-NGENOMES    # replace NGENOMES after QC pass list is known

# ISEScan on Prokka-annotated public E. faecium genomes.
# Run AFTER prokka_efaecium_pub.sh is complete.
#
# Before submitting, patch the --array line with the QC-pass count.

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh
conda activate isescan

PROJECT=/data1/xavierj/carlos/bsi_prediction
ANA=${PROJECT}/analyses/efaecium_public
PROKKA_DIR=${ANA}/prokka
ISESCAN_DIR=${ANA}/isescan
ACCS_FILE=${ANA}/qc_pass_accessions.txt

mkdir -p "${PROJECT}/logs" "${ISESCAN_DIR}"

ACC=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${ACCS_FILE}")
FNA=${PROKKA_DIR}/${ACC}/${ACC}.fna

if [[ -z "${ACC}" ]] || [[ ! -f "${FNA}" ]]; then
    echo "[SKIP] Task ${SLURM_ARRAY_TASK_ID}: Prokka FNA not found for '${ACC}'" >&2
    exit 0
fi

# ISEScan requires unique output dir per sample to avoid collision
OUT=${ISESCAN_DIR}/${ACC}
if [[ -d "${OUT}" ]] && [[ -n "$(ls -A "${OUT}" 2>/dev/null)" ]]; then
    echo "[SKIP] Already done: ${ACC}"
    exit 0
fi

mkdir -p "${OUT}"
echo "[$(date)] Running ISEScan on ${ACC}..."

isescan.py \
    --seqfile  "${FNA}" \
    --output   "${OUT}" \
    --nthread  "${SLURM_CPUS_PER_TASK}"

echo "[$(date)] Done: ${ACC} → ${OUT}"
