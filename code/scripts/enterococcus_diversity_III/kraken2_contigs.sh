#!/bin/bash
#
# kraken2_contigs.sh
# Taxonomic classification of assembly contigs with Kraken2.
#
# Array: 12 tasks — 6 samples × 2 assemblers
# Input:
#   analyses/enterococcus_diversity_III/assembly/{assembler}/{sample}/*.fasta / *.fa
# Output:
#   analyses/enterococcus_diversity_III/qc/taxonomy/kraken2/{assembler}/{sample}/
#     {sample}_kraken_report.txt
#     {sample}_kraken_output.txt.gz   (compressed to save space)

#SBATCH --job-name=kraken2_contigs
#SBATCH --array=1-12
#SBATCH --output=log/enterococcus_diversity_III/kraken2_contigs_%A_%a.out
#SBATCH --error=log/enterococcus_diversity_III/kraken2_contigs_%A_%a.err
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --partition=cpu

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh
conda activate kraken2

SAMPLES=( bc2017 1179C 1179I 1044E 1044N bc2057 )
ASSEMBLERS=( hifiasm_meta myloasm )
ASM_DIR="analyses/enterococcus_diversity_III/assembly"
OUT_BASE="analyses/enterococcus_diversity_III/qc/taxonomy/kraken2"
KRAKEN_DB="/data1/xavierj/carlos/dbs/kraken/18042025"

# Map task ID to (sample, assembler)
IDX=$(( SLURM_ARRAY_TASK_ID - 1 ))
ASSEMBLER="${ASSEMBLERS[$((IDX / 6))]}"
SAMPLE="${SAMPLES[$((IDX % 6))]}"

if [[ "${ASSEMBLER}" == "hifiasm_meta" ]]; then
    FASTA="${ASM_DIR}/hifiasm_meta/${SAMPLE}/asm.p_ctg.fasta"
else
    FASTA="${ASM_DIR}/myloasm/${SAMPLE}/assembly_primary.fa"
fi

OUT_DIR="${OUT_BASE}/${ASSEMBLER}/${SAMPLE}"
mkdir -p "${OUT_DIR}"

echo "Sample: ${SAMPLE}  Assembler: ${ASSEMBLER}"
echo "FASTA:  ${FASTA}"

[[ -s "${FASTA}" ]] || { echo "ERROR: assembly not found: ${FASTA}"; exit 1; }

kraken2 --db "${KRAKEN_DB}" \
    --threads 16 \
    --report "${OUT_DIR}/${SAMPLE}_kraken_report.txt" \
    --output "${OUT_DIR}/${SAMPLE}_kraken_output.txt" \
    "${FASTA}"

gzip "${OUT_DIR}/${SAMPLE}_kraken_output.txt"

echo "Done. Report: ${OUT_DIR}/${SAMPLE}_kraken_report.txt"
