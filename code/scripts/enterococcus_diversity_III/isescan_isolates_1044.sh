#!/bin/bash
#SBATCH --job-name=isescan_1044
#SBATCH --array=1-8
#SBATCH --mem=16G
#SBATCH -c 4
#SBATCH --time=02:00:00
#SBATCH --error=log/enterococcus_diversity_III/isescan_1044_%A_%a.err
#SBATCH --output=log/enterococcus_diversity_III/isescan_1044_%A_%a.out
#SBATCH --partition=cpu

set -euo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate isescan

PROJDIR=/data1/xavierj/carlos/bsi_prediction
ISOLATE_DIR="${PROJDIR}/analyses/enterococcus_diversity_III/isolate_genomes_1044"
OUTBASE="${PROJDIR}/analyses/enterococcus_diversity_III/isescan_isolates_1044"

LABELS=( cp4.2 cp8.2 cp10.2 cp12.2 cp14.2s cp16.2s cp14.2b cp16.2b )
IDX=$(( SLURM_ARRAY_TASK_ID - 1 ))
LABEL="${LABELS[$IDX]}"
INPUT_FASTA="${ISOLATE_DIR}/${LABEL}.fasta"
OUTDIR="${OUTBASE}/${LABEL}"

echo "[INFO] Task ${SLURM_ARRAY_TASK_ID}: ${LABEL}"
[[ -s "${INPUT_FASTA}" ]] || { echo "[ERROR] Input not found: ${INPUT_FASTA}" >&2; exit 1; }

TMPDIR_LOCAL=$(mktemp -d); trap "rm -rf ${TMPDIR_LOCAL}" EXIT
SANITIZED_FASTA="${TMPDIR_LOCAL}/${LABEL}.fasta"

# Sanitize FASTA headers (must match prokka header sanitization)
awk '/^>/{
    hdr = substr($1, 2)
    gsub(/[^A-Za-z0-9_]/, "_", hdr)
    if (length(hdr) > 20) hdr = substr(hdr, 1, 20)
    print ">" hdr
    next
} { print }' "${INPUT_FASTA}" > "${SANITIZED_FASTA}"

mkdir -p "${OUTDIR}"
isescan.py --seqfile "${SANITIZED_FASTA}" --output "${OUTDIR}" --nthread 4

echo "[INFO] ISEScan complete for ${LABEL}"
TSV=$(find "${OUTDIR}" -name "${LABEL}.fasta.tsv" 2>/dev/null | head -1)
if [[ -n "${TSV}" && -f "${TSV}" ]]; then
    N_IS=$(tail -n +2 "${TSV}" | wc -l)
    echo "[INFO] IS elements found: ${N_IS}"
    [[ ${N_IS} -gt 0 ]] && tail -n +2 "${TSV}" | cut -f2 | sort | uniq -c | sort -rn
else
    echo "[WARN] TSV not found in ${OUTDIR}"
fi
