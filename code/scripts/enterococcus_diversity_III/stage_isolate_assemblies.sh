#!/bin/bash
#
# stage_isolate_assemblies.sh
# Stage Plasmidsaurus assembly FASTAs from the data mirror into the working
# analysis directory, renaming them from Plasmidsaurus sample numbers to the
# project cp-label scheme (sample_1 → cp18, ..., sample_16 → cp33).
#
# Samples 5, 10, 11, 12 had no successful assembly (no .fasta produced by
# Plasmidsaurus); the corresponding cp22, cp27, cp28, cp29 labels are skipped.
#
# Input:
#   data/reads/fefe_1179/NM3M2L_results/NM3M2L_{N}_sample_{N}/
#     NM3M2L_{N}_sample_{N}_1_reference.fasta
#
# Output:
#   analyses/enterococcus_diversity_III/isolate_genomes/cp{18..33}.fasta
#   (12 files; cp22/27/28/29 absent due to failed assemblies)

#SBATCH --job-name=stage_isolates
#SBATCH --output=log/enterococcus_diversity_III/stage_isolates_%j.out
#SBATCH --error=log/enterococcus_diversity_III/stage_isolates_%j.err
#SBATCH --time=00:10:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --partition=cpu

set -euo pipefail

PROJ=/data1/xavierj/carlos/bsi_prediction
SRC="${PROJ}/data/reads/fefe_1179/NM3M2L_results"
DEST="${PROJ}/analyses/enterococcus_diversity_III/isolate_genomes"

mkdir -p "${DEST}"

# sample_N -> cp(N+17); samples 5/10/11/12 have no assembly
declare -A SKIP=( [5]=1 [10]=1 [11]=1 [12]=1 )

echo "[$(date)] Staging Plasmidsaurus assemblies -> ${DEST}"
echo "sample_N  cp_label  status"

N_COPIED=0
N_SKIPPED=0

for N in $(seq 1 16); do
    CP=$(( N + 17 ))
    LABEL="cp${CP}"

    if [[ -n "${SKIP[$N]+x}" ]]; then
        echo "sample_${N}  ${LABEL}  SKIPPED (no assembly)"
        (( N_SKIPPED++ )) || true
        continue
    fi

    SRC_FASTA="${SRC}/NM3M2L_${N}_sample_${N}/NM3M2L_${N}_sample_${N}_1_reference.fasta"

    if [[ ! -s "${SRC_FASTA}" ]]; then
        echo "sample_${N}  ${LABEL}  ERROR: fasta not found or empty: ${SRC_FASTA}" >&2
        continue
    fi

    DEST_FASTA="${DEST}/${LABEL}.fasta"
    cp "${SRC_FASTA}" "${DEST_FASTA}"

    N_CONTIGS=$(grep -c '^>' "${DEST_FASTA}")
    CHROM_LEN=$(awk '/^>/{if(seq)print length(seq); seq=""; next}{seq=seq$0}END{if(seq)print length(seq)}' \
                "${DEST_FASTA}" | sort -rn | head -1)
    echo "sample_${N}  ${LABEL}  OK  contigs=${N_CONTIGS}  longest=${CHROM_LEN} bp"
    (( N_COPIED++ )) || true
done

echo ""
echo "[$(date)] Done. Copied: ${N_COPIED}  Skipped: ${N_SKIPPED}"
echo "[$(date)] Output directory: ${DEST}"
ls -lh "${DEST}/"
