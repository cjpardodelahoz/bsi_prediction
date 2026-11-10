#!/bin/bash
#SBATCH --job-name=prodigal_efaecium_pub
#SBATCH --output=logs/prodigal_efaecium_pub_%A_%a.out
#SBATCH --error=logs/prodigal_efaecium_pub_%A_%a.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:30:00

# Submit with --array=1-CEILING(N/25)%100 after building the input list.
# Every listed genome is recalled, replacing previous standalone outputs.
set -euo pipefail

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate prokka
VERSION=$(prodigal -v 2>&1)
[[ "${VERSION}" == *"V2.6.3"* ]] || {
    echo "[ERROR] Expected Prodigal V2.6.3, got: ${VERSION}" >&2
    exit 1
}

PROJECT=${PROJECT:-/data1/xavierj/carlos/bsi_prediction}
ANA=${PROJECT}/analyses/efaecium_public
LIST=${ANA}/prodigal_genome_list.tsv
OUT_DIR=${ANA}/prodigal
CHUNK_SIZE=25

[[ "${SLURM_ARRAY_TASK_ID:-}" =~ ^[1-9][0-9]*$ ]] || {
    echo "[ERROR] Submit as a SLURM array" >&2; exit 1;
}
[[ -s "${LIST}" ]] || { echo "[ERROR] Missing input list: ${LIST}" >&2; exit 1; }
N=$(wc -l < "${LIST}")
START=$(( (SLURM_ARRAY_TASK_ID - 1) * CHUNK_SIZE + 1 ))
END=$(( SLURM_ARRAY_TASK_ID * CHUNK_SIZE ))
(( START <= N )) || { echo "[ERROR] Array task exceeds input list" >&2; exit 1; }
mkdir -p "${OUT_DIR}"
WORK=$(mktemp -d "${OUT_DIR}/.task_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.XXXXXX")
trap 'rm -f -- "${WORK}"/*; rmdir "${WORK}"' EXIT
FAILURES=0

while IFS=$'\t' read -r ACC FASTA; do
    [[ "${ACC}" =~ ^[A-Za-z0-9_.-]+$ ]] || {
        echo "[ERROR] Invalid accession: ${ACC}" >&2; exit 1;
    }
    # A completion record is published last; old protein-only files never skip a rerun.
    rm -f -- "${OUT_DIR}/${ACC}.complete.tsv"
    if [[ ! -s "${FASTA}" ]]; then
        echo "[ERROR] Missing assembly for ${ACC}: ${FASTA}" >&2
        FAILURES=$((FAILURES + 1))
        continue
    fi
    if ! prodigal -i "${FASTA}" -a "${WORK}/${ACC}.faa" \
        -d "${WORK}/${ACC}.fna" -o "${WORK}/${ACC}.gff" \
        -f gff -p single -g 11 -q; then
        echo "[ERROR] Prodigal failed for ${ACC}" >&2
        FAILURES=$((FAILURES + 1))
        continue
    fi
    AA=$(grep -c '^>' "${WORK}/${ACC}.faa" || true)
    CDS=$(grep -c '^>' "${WORK}/${ACC}.fna" || true)
    GFF=$(awk -F '\t' '$3 == "CDS" {n++} END {print n+0}' "${WORK}/${ACC}.gff")
    if [[ "${AA}" -eq 0 || "${AA}" -ne "${CDS}" || "${AA}" -ne "${GFF}" ]]; then
        echo "[ERROR] Output count mismatch for ${ACC}: FAA=${AA}, CDS=${CDS}, GFF=${GFF}" >&2
        FAILURES=$((FAILURES + 1))
        continue
    fi
    for EXT in faa fna gff; do
        mv -f "${WORK}/${ACC}.${EXT}" "${OUT_DIR}/${ACC}.${EXT}"
    done
    printf 'accession\tassembly\tprodigal_version\tmode\ttranslation_table\tgenes\tarray_job\ttask\tcompleted_utc\n%s\t%s\t2.6.3\tsingle\t11\t%s\t%s\t%s\t%s\n' \
        "${ACC}" "${FASTA}" "${AA}" "${SLURM_ARRAY_JOB_ID}" "${SLURM_ARRAY_TASK_ID}" \
        "$(date -u +%FT%TZ)" > "${WORK}/${ACC}.complete.tsv"
    mv -f "${WORK}/${ACC}.complete.tsv" "${OUT_DIR}/${ACC}.complete.tsv"
    echo "[OK] ${ACC}: ${AA} genes"
done < <(sed -n "${START},${END}p" "${LIST}")

echo "[$(date)] Task ${SLURM_ARRAY_TASK_ID}: lines ${START}-${END}, failures=${FAILURES}"
(( FAILURES == 0 ))
