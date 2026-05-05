#!/bin/bash
#SBATCH --job-name=prokka_efaecium_pub
#SBATCH --output=logs/prokka_efaecium_pub_%A_%a.out
#SBATCH --error=logs/prokka_efaecium_pub_%A_%a.err
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=2:00:00
#SBATCH --array=1-NGENOMES    # replace NGENOMES after QC pass list is known

# Prokka annotation for each QC-passing public E. faecium genome.
# Uses E. faecium DO as reference protein set (same as Phase III pipeline).
#
# Before submitting, patch the --array line:
#   N=$(wc -l < analyses/efaecium_public/qc_pass_accessions.txt)
#   sed "s/NGENOMES/${N}/" ... | sbatch --chdir=...
# Or submit via:
#   source hpc_helpers.sh && hpc-sync-submit code/scripts/efaecium_public/prokka_efaecium_pub.sh
# then manually edit --array before sbatch.

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh
conda activate prokka

PROJECT=/data1/xavierj/carlos/bsi_prediction
ANA=${PROJECT}/analyses/efaecium_public
FASTA_DIR=${ANA}/genomes/fastas_qc_pass
PROKKA_DIR=${ANA}/prokka
ACCS_FILE=${ANA}/qc_pass_accessions.txt
REF_GBK=${PROJECT}/misc_files/enterococcus_diversity/efaecium_DO.gbk

mkdir -p "${PROJECT}/logs" "${PROKKA_DIR}"

ACC=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${ACCS_FILE}")
FASTA=${FASTA_DIR}/${ACC}.fna

if [[ -z "${ACC}" ]] || [[ ! -f "${FASTA}" ]]; then
    echo "[SKIP] Task ${SLURM_ARRAY_TASK_ID}: no FASTA for '${ACC}'" >&2
    exit 0
fi

OUT=${PROKKA_DIR}/${ACC}
if [[ -f "${OUT}/${ACC}.gbk" ]]; then
    echo "[SKIP] Already done: ${ACC}"
    exit 0
fi

mkdir -p "${OUT}"
echo "[$(date)] Annotating ${ACC}..."

prokka \
    --outdir  "${OUT}" \
    --prefix  "${ACC}" \
    --genus   Enterococcus \
    --species faecium \
    --proteins "${REF_GBK}" \
    --cpus    "${SLURM_CPUS_PER_TASK}" \
    --force \
    "${FASTA}"

echo "[$(date)] Done: ${ACC} → ${OUT}/${ACC}.gbk"
