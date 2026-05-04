#!/bin/bash
#
# vamb_binning.sh
# Bin contigs using VAMB in single-sample mode per assembler per sample.
#
# Requires sorted BAM from map_reads.sh (step 2).
#
# Array: 12 tasks — 6 samples × 2 assemblers
# Input:
#   analyses/enterococcus_diversity_III/assembly/{assembler}/{sample}/*.fasta / *.fa
#   analyses/enterococcus_diversity_III/qc/mapping/{assembler}/{sample}/{sample}_sorted.bam
# Output:
#   analyses/enterococcus_diversity_III/binning/vamb/{assembler}/{sample}/
#     bins/         — per-bin FASTA files (>= 200 kbp)
#     vamb_out/     — VAMB internals (clusters.tsv, latent.npz, etc.)
# Intermediate BAM dir is removed after binning to save space.

#SBATCH --job-name=vamb_binning
#SBATCH --array=1-12
#SBATCH --output=log/enterococcus_diversity_III/vamb_binning_%A_%a.out
#SBATCH --error=log/enterococcus_diversity_III/vamb_binning_%A_%a.err
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --partition=cpu

set -euo pipefail

SAMPLES=( bc2017 1179C 1179I 1044E 1044N bc2057 )
ASSEMBLERS=( hifiasm_meta myloasm )
ASM_DIR="analyses/enterococcus_diversity_III/assembly"
MAP_DIR="analyses/enterococcus_diversity_III/qc/mapping"
OUT_BASE="analyses/enterococcus_diversity_III/binning/vamb"

# Map task ID to (sample, assembler)
IDX=$(( SLURM_ARRAY_TASK_ID - 1 ))
ASSEMBLER="${ASSEMBLERS[$((IDX / 6))]}"
SAMPLE="${SAMPLES[$((IDX % 6))]}"

if [[ "${ASSEMBLER}" == "hifiasm_meta" ]]; then
    FASTA="${ASM_DIR}/hifiasm_meta/${SAMPLE}/asm.p_ctg.fasta"
else
    FASTA="${ASM_DIR}/myloasm/${SAMPLE}/assembly_primary.fa"
fi

BAM="${MAP_DIR}/${ASSEMBLER}/${SAMPLE}/${SAMPLE}_sorted.bam"
BAM_DIR="${MAP_DIR}/${ASSEMBLER}/${SAMPLE}"
OUT_DIR="${OUT_BASE}/${ASSEMBLER}/${SAMPLE}"
VAMB_OUT="${OUT_DIR}/vamb_out"
BINS_DIR="${OUT_DIR}/bins"

mkdir -p "${OUT_DIR}" "${BINS_DIR}"
# NOTE: do NOT create ${VAMB_OUT} — VAMB will create it and refuse to overwrite

echo "Sample: ${SAMPLE}  Assembler: ${ASSEMBLER}"
echo "FASTA:  ${FASTA}"
echo "BAM:    ${BAM}"

[[ -s "${FASTA}" ]] || { echo "ERROR: assembly not found: ${FASTA}"; exit 1; }
[[ -s "${BAM}" ]]   || { echo "ERROR: BAM not found: ${BAM}"; exit 1; }

# VAMB is installed at /home/pardodc/.local/bin/vamb (no conda env needed)
export PATH="/home/pardodc/.local/bin:${PATH}"

# Run VAMB in single-sample mode
# --minfasta 200000: only write out bins >= 200 kbp (typical MAG size filter)
# -m 1000: minimum contig length for binning
vamb bin default \
    --fasta "${FASTA}" \
    --outdir "${VAMB_OUT}" \
    --bamfiles "${BAM}" \
    --minfasta 200000 \
    -m 1000 \
    -p 16

# Move bin FASTAs to a cleaner bins/ directory
if ls "${VAMB_OUT}/bins/"*.fna 2>/dev/null | head -1 >/dev/null; then
    cp "${VAMB_OUT}/bins/"*.fna "${BINS_DIR}/"
    echo "Bins written to: ${BINS_DIR}/"
    ls "${BINS_DIR}/" | wc -l | xargs echo "Number of bins:"
else
    echo "WARNING: No bins produced for ${SAMPLE}/${ASSEMBLER}"
fi

# Remove sorted BAM to save storage (index kept for reference)
rm -f "${BAM}" "${BAM}.bai"
echo "Removed intermediate BAM: ${BAM}"

echo "Done."
