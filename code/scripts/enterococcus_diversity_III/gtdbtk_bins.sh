#!/bin/bash
#
# gtdbtk_bins.sh
# Classify VAMB bins with GTDB-Tk per assembler per sample.
#
# Array: 12 tasks — 6 samples × 2 assemblers
# Input:
#   analyses/enterococcus_diversity_III/binning/vamb/{assembler}/{sample}/bins/
# Output:
#   analyses/enterococcus_diversity_III/binning/gtdb/{assembler}/{sample}/
#     gtdbtk.bac120.summary.tsv (and other GTDB-Tk outputs)

#SBATCH --job-name=gtdbtk_bins
#SBATCH --array=1-12
#SBATCH --output=log/enterococcus_diversity_III/gtdbtk_bins_%A_%a.out
#SBATCH --error=log/enterococcus_diversity_III/gtdbtk_bins_%A_%a.err
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=24
#SBATCH --mem=256G
#SBATCH --partition=cpu

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh
conda activate gtdb

SAMPLES=( bc2017 1179C 1179I 1044E 1044N bc2057 )
ASSEMBLERS=( hifiasm_meta myloasm )
BINS_BASE="analyses/enterococcus_diversity_III/binning/vamb"
OUT_BASE="analyses/enterococcus_diversity_III/binning/gtdb"
MASH_DB="/data1/xavierj/carlos/dbs/gtdbtk-2.4.1/db/gtdb_ref_sketch.msh"

IDX=$(( SLURM_ARRAY_TASK_ID - 1 ))
ASSEMBLER="${ASSEMBLERS[$((IDX / 6))]}"
SAMPLE="${SAMPLES[$((IDX % 6))]}"

BINS_DIR="${BINS_BASE}/${ASSEMBLER}/${SAMPLE}/bins"
OUT_DIR="${OUT_BASE}/${ASSEMBLER}/${SAMPLE}"

echo "Sample: ${SAMPLE}  Assembler: ${ASSEMBLER}"
echo "Bins dir: ${BINS_DIR}"

# Skip if no bins were produced
if [[ ! -d "${BINS_DIR}" ]] || [[ -z "$(ls -A "${BINS_DIR}"/*.fna 2>/dev/null)" ]]; then
    echo "WARNING: no bins found in ${BINS_DIR}, skipping GTDB-Tk."
    exit 0
fi

mkdir -p "${OUT_DIR}"

gtdbtk classify_wf \
    --genome_dir "${BINS_DIR}" \
    --out_dir "${OUT_DIR}" \
    --cpus 24 \
    --mash_db "${MASH_DB}" \
    --extension fna

echo "Done. Output: ${OUT_DIR}"
