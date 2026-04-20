#!/bin/bash
#
# checkm2_bins.sh
# Assess completeness and contamination of VAMB bins with CheckM2.
#
# Array: 12 tasks — 6 samples × 2 assemblers
# Input:
#   analyses/enterococcus_diversity_III/binning/vamb/{assembler}/{sample}/bins/
# Output:
#   analyses/enterococcus_diversity_III/binning/checkm2/{assembler}/{sample}/
#     quality_report.tsv
# Intermediate CheckM2 tmp files are removed after each run.

#SBATCH --job-name=checkm2_bins
#SBATCH --array=1-12
#SBATCH --output=log/enterococcus_diversity_III/checkm2_bins_%A_%a.out
#SBATCH --error=log/enterococcus_diversity_III/checkm2_bins_%A_%a.err
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=12
#SBATCH --mem=64G
#SBATCH --partition=cpu

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh
conda activate checkm2

SAMPLES=( bc2017 1179C 1179I 1044E 1044N bc2057 )
ASSEMBLERS=( hifiasm_meta myloasm )
BINS_BASE="analyses/enterococcus_diversity_III/binning/vamb"
OUT_BASE="analyses/enterococcus_diversity_III/binning/checkm2"

IDX=$(( SLURM_ARRAY_TASK_ID - 1 ))
ASSEMBLER="${ASSEMBLERS[$((IDX / 6))]}"
SAMPLE="${SAMPLES[$((IDX % 6))]}"

BINS_DIR="${BINS_BASE}/${ASSEMBLER}/${SAMPLE}/bins"
OUT_DIR="${OUT_BASE}/${ASSEMBLER}/${SAMPLE}"

echo "Sample: ${SAMPLE}  Assembler: ${ASSEMBLER}"
echo "Bins dir: ${BINS_DIR}"

# Skip if no bins were produced
if [[ ! -d "${BINS_DIR}" ]] || [[ -z "$(ls -A "${BINS_DIR}"/*.fna 2>/dev/null)" ]]; then
    echo "WARNING: no bins found in ${BINS_DIR}, skipping CheckM2."
    exit 0
fi

mkdir -p "${OUT_DIR}"

checkm2 predict \
    --input "${BINS_DIR}" \
    --output-directory "${OUT_DIR}" \
    --extension fna \
    --remove_intermediates \
    --threads 12

echo "Done. Report: ${OUT_DIR}/quality_report.tsv"
