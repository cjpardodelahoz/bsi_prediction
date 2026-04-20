#!/bin/bash
#
# map_reads.sh
# Map HiFi reads back to each assembly (hifiasm_meta and myloasm) using minimap2.
#
# Array: 8 tasks — 4 patient samples × 2 assemblers (bc2017/bc2057 excluded from
# final analysis but included for QC).
# Actually runs all 6 samples × 2 assemblers = 12 tasks.
#
# Input:
#   analyses/enterococcus_diversity_III/reads/{sample}.fastq.gz
#   analyses/enterococcus_diversity_III/assembly/{assembler}/{sample}/asm.p_ctg.fasta  (hifiasm_meta)
#   analyses/enterococcus_diversity_III/assembly/{assembler}/{sample}/assembly_primary.fa (myloasm)
#
# Output:
#   analyses/enterococcus_diversity_III/qc/mapping/{assembler}/{sample}/{sample}_sorted.bam
#   analyses/enterococcus_diversity_III/qc/mapping/{assembler}/{sample}/{sample}_sorted.bam.bai

#SBATCH --job-name=map_reads
#SBATCH --array=1-12
#SBATCH --output=log/enterococcus_diversity_III/map_reads_%A_%a.out
#SBATCH --error=log/enterococcus_diversity_III/map_reads_%A_%a.err
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --partition=cpu

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh
conda activate minimap2

SAMPLES=( bc2017 1179C 1179I 1044E 1044N bc2057 )
ASSEMBLERS=( hifiasm_meta myloasm )
READS_DIR="analyses/enterococcus_diversity_III/reads"
ASM_DIR="analyses/enterococcus_diversity_III/assembly"
OUT_BASE="analyses/enterococcus_diversity_III/qc/mapping"

# Map 1-based task ID to (sample, assembler)
# Tasks 1-6: hifiasm_meta; Tasks 7-12: myloasm
IDX=$(( SLURM_ARRAY_TASK_ID - 1 ))
ASSEMBLER="${ASSEMBLERS[$((IDX / 6))]}"
SAMPLE="${SAMPLES[$((IDX % 6))]}"

READS="${READS_DIR}/${SAMPLE}.fastq.gz"
if [[ "${ASSEMBLER}" == "hifiasm_meta" ]]; then
    FASTA="${ASM_DIR}/hifiasm_meta/${SAMPLE}/asm.p_ctg.fasta"
else
    FASTA="${ASM_DIR}/myloasm/${SAMPLE}/assembly_primary.fa"
fi

OUT_DIR="${OUT_BASE}/${ASSEMBLER}/${SAMPLE}"
mkdir -p "${OUT_DIR}"

echo "Sample: ${SAMPLE}  Assembler: ${ASSEMBLER}"
echo "Reads:  ${READS}"
echo "FASTA:  ${FASTA}"

# Guard: check inputs exist
[[ -s "${READS}" ]] || { echo "ERROR: reads not found: ${READS}"; exit 1; }
[[ -s "${FASTA}" ]] || { echo "ERROR: assembly not found: ${FASTA}"; exit 1; }

# Map HiFi reads to assembly with minimap2 (-ax map-hifi)
minimap2 -ax map-hifi -t 16 "${FASTA}" "${READS}" \
    | samtools sort -@ 4 -o "${OUT_DIR}/${SAMPLE}_sorted.bam"

samtools index "${OUT_DIR}/${SAMPLE}_sorted.bam"

echo "Done. BAM: ${OUT_DIR}/${SAMPLE}_sorted.bam"
