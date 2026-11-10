#!/bin/bash
#SBATCH --job-name=checkm2_efaecium_pub
#SBATCH --output=logs/checkm2_efaecium_pub_%A_%a.out
#SBATCH --error=logs/checkm2_efaecium_pub_%A_%a.err
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=08:00:00

# 200 assemblies/task; submit with --array=1-CEILING(N/200)%16.
set -euo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate checkm2
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export TF_NUM_INTRAOP_THREADS="${SLURM_CPUS_PER_TASK}"
export TF_NUM_INTEROP_THREADS=1

PROJECT=${PROJECT:-/data1/xavierj/carlos/bsi_prediction}
ROOT=${PROJECT}/analyses/efaecium_public/checkm2
LIST=${ROOT}/genome_list.tsv
DB=/data1/xavierj/carlos/dbs/checkm/CheckM2_database/uniref100.KO.1.dmnd
[[ -s "${DB}" && -s "${LIST}" ]] || {
    echo "[ERROR] Missing database or frozen genome list" >&2; exit 1;
}
[[ "${SLURM_ARRAY_TASK_ID:-}" =~ ^[1-9][0-9]*$ ]] || {
    echo "[ERROR] Submit as a SLURM array" >&2; exit 1;
}
START=$(( (SLURM_ARRAY_TASK_ID - 1) * 200 + 1 ))
END=$(( SLURM_ARRAY_TASK_ID * 200 ))
(( START <= $(wc -l < "${LIST}") )) || {
    echo "[ERROR] Task exceeds input list" >&2; exit 1;
}
TASK_DIR=${ROOT}/batches/${SLURM_ARRAY_TASK_ID}
mkdir -p "${TASK_DIR}/input"
rm -f -- "${TASK_DIR}/complete.tsv"
sed -n "${START},${END}p" "${LIST}" > "${TASK_DIR}/genome_list.tsv"
while IFS=$'\t' read -r ACC FASTA; do
    [[ "${ACC}" =~ ^[A-Za-z0-9_.-]+$ && -s "${FASTA}" ]] || {
        echo "[ERROR] Invalid accession or missing assembly: ${ACC} ${FASTA}" >&2; exit 1;
    }
    ln -sfn "${FASTA}" "${TASK_DIR}/input/${ACC}.fna"
done < "${TASK_DIR}/genome_list.tsv"

# Nucleotide mode retains assembly statistics; --genes would omit those metrics.
checkm2 predict --input "${TASK_DIR}/input" --extension fna \
    --output-directory "${TASK_DIR}/output" --threads "${SLURM_CPUS_PER_TASK}" \
    --database_path "${DB}" --remove_intermediates --force

VERSION=$(python -c 'from importlib.metadata import version; print(version("CheckM2"))')
printf 'version\tdatabase\tarray_job\ttask\tcompleted_utc\n%s\t%s\t%s\t%s\t%s\n' \
    "${VERSION}" "${DB}" "${SLURM_ARRAY_JOB_ID}" "${SLURM_ARRAY_TASK_ID}" \
    "$(date -u +%FT%TZ)" > "${TASK_DIR}/complete.tsv"
echo "[OK] Task ${SLURM_ARRAY_TASK_ID}: lines ${START}-${END}"
