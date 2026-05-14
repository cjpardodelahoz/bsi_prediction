#!/bin/bash
#
# map_shortreads_mlst.sh
# Maps Illumina short reads from each patient sample to the 7-sequence
# E. faecium MLST loci reference (one allele_1 per locus) using Bowtie2.
# Single-best alignment per read pair; used downstream for per-position
# base frequency calling via samtools mpileup to detect co-colonising strains.
#
# Array: 4 tasks (1044E, 1044N, 1179C, 1179I)
#
# Input:
#   data/reads/yan_sd_2022/s_{sample}/s_{sample}_R{1,2}_all.fastq.gz
#   analyses/enterococcus_diversity_III/mlst_allele_ref/mlst_loci (bt2 index)
#
# Output per sample:
#   analyses/enterococcus_diversity_III/mlst_allele_mapping/{sample}/{sample}_mlst.bam
#   analyses/enterococcus_diversity_III/mlst_allele_mapping/{sample}/{sample}_mlst.bam.bai
#   analyses/enterococcus_diversity_III/mlst_allele_mapping/{sample}/{sample}_mlst_flagstat.txt

#SBATCH --job-name=map_mlst
#SBATCH --array=1-4
#SBATCH --output=log/enterococcus_diversity_III/map_mlst_%A_%a.out
#SBATCH --error=log/enterococcus_diversity_III/map_mlst_%A_%a.err
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --partition=cpu

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh
conda activate bowtie2

SAMPLES=(1044E 1044N 1179C 1179I)
SAMPLE="${SAMPLES[$((SLURM_ARRAY_TASK_ID - 1))]}"

PROJ="/data1/xavierj/carlos/bsi_prediction"
R1="${PROJ}/data/reads/yan_sd_2022/s_${SAMPLE}/s_${SAMPLE}_R1_all.fastq.gz"
R2="${PROJ}/data/reads/yan_sd_2022/s_${SAMPLE}/s_${SAMPLE}_R2_all.fastq.gz"
IDX="${PROJ}/analyses/enterococcus_diversity_III/mlst_allele_ref/mlst_loci"
OUT_DIR="${PROJ}/analyses/enterococcus_diversity_III/mlst_allele_mapping/${SAMPLE}"
BAM="${OUT_DIR}/${SAMPLE}_mlst.bam"

mkdir -p "${OUT_DIR}"

[[ -f "${R1}" ]] || { echo "ERROR: R1 not found: ${R1}"; exit 1; }
[[ -f "${R2}" ]] || { echo "ERROR: R2 not found: ${R2}"; exit 1; }
[[ -f "${IDX}.1.bt2" ]] || { echo "ERROR: Bowtie2 index not found at ${IDX}. Run build_mlst_ref.sh first."; exit 1; }

echo "[$(date)] Sample: ${SAMPLE}"
echo "[$(date)] R1: ${R1}"
echo "[$(date)] R2: ${R2}"

# ── Map with Bowtie2 ──────────────────────────────────────────────────────────
# --very-sensitive: exhaustive seed extension (important for short loci)
# --no-mixed --no-discordant: concordant pairs only
# Default mode: single best alignment per pair (no -k); ensures mapq reflects
# true uniqueness within the 7-sequence reference
bowtie2 \
    -x "${IDX}" \
    -1 "${R1}" -2 "${R2}" \
    -p "${SLURM_CPUS_PER_TASK}" \
    --very-sensitive \
    --no-mixed \
    --no-discordant \
    2>"${OUT_DIR}/${SAMPLE}_mlst_bowtie2.log" \
    | samtools sort -@ 4 -o "${BAM}"

samtools index "${BAM}"
samtools flagstat "${BAM}" > "${OUT_DIR}/${SAMPLE}_mlst_flagstat.txt"

echo "[$(date)] Bowtie2 alignment summary:"
cat "${OUT_DIR}/${SAMPLE}_mlst_bowtie2.log"
echo "[$(date)] Flagstat:"
cat "${OUT_DIR}/${SAMPLE}_mlst_flagstat.txt"
echo "[$(date)] ${SAMPLE} done."
