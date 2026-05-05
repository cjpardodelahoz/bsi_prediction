#!/bin/bash
#SBATCH --job-name=isescan_pbp5_extra
#SBATCH --output=logs/isescan_pbp5_extra_%A_%a.out
#SBATCH --error=logs/isescan_pbp5_extra_%A_%a.err
#SBATCH --array=1-8
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=2:00:00

# Run ISEScan on the non-circular pbp5-containing contigs annotated by
# prokka_pbp5_extra_contigs.sh to detect IS elements within the pbp5
# neighborhood of these extra contigs.
#
# Input:  analyses/enterococcus_diversity_III/non_circular_pbp5/prokka/{tag}/{tag}.fna
# Output: analyses/enterococcus_diversity_III/non_circular_pbp5/isescan/{tag}/
#
# Submit after prokka_pbp5_extra_contigs.sh completes:
#   source hpc_helpers.sh
#   hpc-sync-submit code/scripts/enterococcus_diversity_III/isescan_pbp5_extra_contigs.sh

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh
conda activate isescan

# ── Paths ─────────────────────────────────────────────────────────────────────
PROJECT=/data1/xavierj/carlos/bsi_prediction
NCP_ROOT=${PROJECT}/analyses/enterococcus_diversity_III/non_circular_pbp5
PROKKA_DIR=${NCP_ROOT}/prokka
ISESCAN_OUT=${NCP_ROOT}/isescan

mkdir -p "${PROJECT}/logs" "${ISESCAN_OUT}"

# ── Array manifest ────────────────────────────────────────────────────────────
SAMPLES=(    ""       "1044E" "1044E"  "1044N" "1044N"  "1179C" "1179C"  "1179I" "1179I" )
ASSEMBLERS=( ""       "hifiasm_meta" "myloasm" "hifiasm_meta" "myloasm" "hifiasm_meta" "myloasm" "hifiasm_meta" "myloasm" )

SAMPLE="${SAMPLES[$SLURM_ARRAY_TASK_ID]}"
ASSEMBLER="${ASSEMBLERS[$SLURM_ARRAY_TASK_ID]}"
TAG="${SAMPLE}_${ASSEMBLER}"

echo "[$(date)] Task ${SLURM_ARRAY_TASK_ID}: ${TAG}"

PROKKA_FNA="${PROKKA_DIR}/${TAG}/${TAG}.fna"

if [[ ! -s "${PROKKA_FNA}" ]]; then
    echo "[$(date)] No Prokka FNA for ${TAG} — skipping"
    exit 0
fi

mkdir -p "${ISESCAN_OUT}/${TAG}"

isescan.py \
    --seqfile "${PROKKA_FNA}" \
    --output  "${ISESCAN_OUT}/${TAG}" \
    --nthread "${SLURM_CPUS_PER_TASK}"

echo "[$(date)] ISEScan done → ${ISESCAN_OUT}/${TAG}"
