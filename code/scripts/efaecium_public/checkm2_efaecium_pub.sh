#!/bin/bash
#SBATCH --job-name=checkm2_efaecium_pub
#SBATCH --output=logs/checkm2_efaecium_pub_%j.out
#SBATCH --error=logs/checkm2_efaecium_pub_%j.err
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=12:00:00

# Run CheckM2 on the human-associated E. faecium genome FASTAs selected in
# filter_efaecium_metadata.R (Step 3). Outputs quality_report.tsv for
# downstream completeness/contamination filtering.
#
# Prerequisite: filter_efaecium_metadata.R has been run locally and
#   analyses/efaecium_public/human_accessions.txt exists.
#
# Submit:
#   source hpc_helpers.sh
#   hpc-sync-submit code/scripts/efaecium_public/checkm2_efaecium_pub.sh
#     (include analyses/efaecium_public/genomes/ in the rsync if FASTAs staged there)

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh
conda activate checkm2

PROJECT=/data1/xavierj/carlos/bsi_prediction
ANA=${PROJECT}/analyses/efaecium_public
FASTA_DIR=${ANA}/genomes/fastas
OUT_DIR=${ANA}/checkm2
ACCS_FILE=${ANA}/human_accessions.txt

mkdir -p "${PROJECT}/logs" "${FASTA_DIR}" "${OUT_DIR}"

# Stage FASTAs from NCBI download by accession list
if [[ ! -f "${ACCS_FILE}" ]]; then
    echo "[ERROR] ${ACCS_FILE} not found — run filter_efaecium_metadata.R first" >&2
    exit 1
fi

echo "[$(date)] Staging FASTAs for $(wc -l < "${ACCS_FILE}") accessions..."
while read acc; do
    fasta=$(find "${ANA}/ncbi/ncbi_dataset/data/${acc}/" -name "*.fna" 2>/dev/null | head -1)
    if [[ -n "${fasta}" ]]; then
        cp "${fasta}" "${FASTA_DIR}/${acc}.fna"
    else
        echo "[WARN] FASTA not found for ${acc}" >&2
    fi
done < "${ACCS_FILE}"

N=$(ls "${FASTA_DIR}"/*.fna 2>/dev/null | wc -l)
echo "[$(date)] Staged ${N} FASTAs"

# Run CheckM2
echo "[$(date)] Running CheckM2..."
checkm2 predict \
    --threads "${SLURM_CPUS_PER_TASK}" \
    --input   "${FASTA_DIR}" \
    --output-directory "${OUT_DIR}" \
    --database_path /data1/xavierj/carlos/dbs/checkm2_db/uniref100.KO.1.dmnd \
    -x fna \
    --remove_intermediates

echo "[$(date)] CheckM2 complete → ${OUT_DIR}/quality_report.tsv"
