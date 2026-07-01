#!/bin/bash
#SBATCH --job-name=prokka_1044
#SBATCH --array=1-8
#SBATCH --mem=16G
#SBATCH -c 8
#SBATCH --time=01:00:00
#SBATCH --error=log/enterococcus_diversity_III/prokka_1044_%A_%a.err
#SBATCH --output=log/enterococcus_diversity_III/prokka_1044_%A_%a.out
#SBATCH --partition=cpu

set -euo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
source activate prokka

PROJDIR=/data1/xavierj/carlos/bsi_prediction
ISOLATE_DIR="${PROJDIR}/analyses/enterococcus_diversity_III/isolate_genomes_1044"
OUTBASE="${PROJDIR}/analyses/enterococcus_diversity_III/prokka_isolates_1044"
REF_GBK="${PROJDIR}/misc_files/enterococcus_diversity/efaecium_DO.gbk"

LABELS=(    cp4.2    cp8.2    cp10.2    cp12.2    cp14.2s  cp16.2s  cp14.2b  cp16.2b  )
LOCUS_TAGS=(EFMCP42  EFMCP82  EFMCP102  EFMCP122  EFMCP142S EFMCP162S EFMCP142B EFMCP162B)

IDX=$(( SLURM_ARRAY_TASK_ID - 1 ))
LABEL="${LABELS[$IDX]}"
LOCUS_TAG="${LOCUS_TAGS[$IDX]}"
INPUT_FASTA="${ISOLATE_DIR}/${LABEL}.fasta"
OUTDIR="${OUTBASE}/${LABEL}"

echo "[INFO] Task ${SLURM_ARRAY_TASK_ID}: ${LABEL}  locus_tag=${LOCUS_TAG}"
[[ -s "${INPUT_FASTA}" ]] || { echo "[ERROR] Input not found: ${INPUT_FASTA}" >&2; exit 1; }

TMPDIR_LOCAL=$(mktemp -d); trap "rm -rf ${TMPDIR_LOCAL}" EXIT
SANITIZED_FASTA="${TMPDIR_LOCAL}/${LABEL}.fasta"

# Sanitize FASTA headers: keep only first word, replace non-alnum/_  with _, truncate to 20 chars
awk '/^>/{
    hdr = substr($1, 2)
    gsub(/[^A-Za-z0-9_]/, "_", hdr)
    if (length(hdr) > 20) hdr = substr(hdr, 1, 20)
    print ">" hdr
    next
} { print }' "${INPUT_FASTA}" > "${SANITIZED_FASTA}"

echo "[INFO] Contig headers after sanitization:"
grep '^>' "${SANITIZED_FASTA}"

mkdir -p "${OUTDIR}"
prokka \
    --outdir "${OUTDIR}" \
    --force \
    --prefix "${LABEL}" \
    --genus Enterococcus \
    --species faecium \
    --usegenus \
    --compliant \
    --addgenes \
    --locustag "${LOCUS_TAG}" \
    --proteins "${REF_GBK}" \
    --cpus 8 \
    "${SANITIZED_FASTA}"

echo "[INFO] Prokka complete for ${LABEL}"
grep -q 'pbp5' "${OUTDIR}/${LABEL}.gbk" && echo "[INFO] pbp5 annotated: YES" || echo "[WARN] pbp5 NOT found"
N_CDS=$(grep -c 'CDS' "${OUTDIR}/${LABEL}.gff" 2>/dev/null || echo 0)
echo "[INFO] CDS count: ${N_CDS}"
