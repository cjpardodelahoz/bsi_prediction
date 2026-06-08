#!/bin/bash
#
# host_deplete_reads.sh
# Removes human host reads from HiFi FASTQs by aligning to GRCh38 with
# minimap2 (map-hifi preset) and retaining only unmapped reads.
#
# Array: 6 tasks, one per sample.
#
# Input:
#   analyses/enterococcus_diversity_III/reads/{sample}.fastq.gz
#   /data1/xavierj/carlos/dbs/grch38/grch38_hifi.mmi  (built by grch38_download_index.sh)
#
# Output:
#   analyses/enterococcus_diversity_III/reads_depleted/{sample}_depleted.fastq.gz
#   analyses/enterococcus_diversity_III/reads_depleted/depletion_summary.tsv
#     Columns: sample | total_reads | host_reads | retained_reads
#     One row appended per completed task (file-locked to avoid race conditions).

#SBATCH --job-name=host_deplete
#SBATCH --array=1-6
#SBATCH --output=log/enterococcus_diversity_III/host_deplete_%A_%a.out
#SBATCH --error=log/enterococcus_diversity_III/host_deplete_%A_%a.err
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --partition=cpu

set -euo pipefail

source $(conda info --base)/etc/profile.d/conda.sh
conda activate minimap2

SAMPLES=( bc2017 1179C 1179I 1044E 1044N bc2057 )
SAMPLE="${SAMPLES[$((SLURM_ARRAY_TASK_ID - 1))]}"

PROJ="/data1/xavierj/carlos/bsi_prediction"
READS_IN="${PROJ}/analyses/enterococcus_diversity_III/reads/${SAMPLE}.fastq.gz"
OUT_DIR="${PROJ}/analyses/enterococcus_diversity_III/reads_depleted"
OUT_FASTQ="${OUT_DIR}/${SAMPLE}_depleted.fastq.gz"
MMI="/data1/xavierj/carlos/dbs/grch38/grch38_hifi.mmi"
SUMMARY="${OUT_DIR}/depletion_summary.tsv"

mkdir -p "${OUT_DIR}"

[[ -f "${READS_IN}" ]] || { echo "ERROR: input not found: ${READS_IN}"; exit 1; }
[[ -f "${MMI}" ]]      || { echo "ERROR: GRCh38 index not found: ${MMI}. Run grch38_download_index.sh first."; exit 1; }

echo "[$(date)] Sample: ${SAMPLE}"
echo "[$(date)] Input:  ${READS_IN}"

# ── Count total input reads ───────────────────────────────────────────────────
# FASTQ records are 4 lines each; count @-header lines for speed
TOTAL=$(zcat "${READS_IN}" | awk 'NR%4==1' | wc -l)
echo "[$(date)] Total input reads: ${TOTAL}"

# ── Map to GRCh38; retain only primary unmapped reads ────────────────────────
# -f 4    : keep FLAG bit 4 set (unmapped)
# -F 2304 : exclude secondary (256) and supplementary (2048) alignments
# samtools fastq -0 : write unpaired/single-end reads to output
minimap2 -ax map-hifi -t "${SLURM_CPUS_PER_TASK}" "${MMI}" "${READS_IN}" \
  | samtools view -u -f 4 -F 2304 \
  | samtools fastq -@ 4 -c 6 -0 "${OUT_FASTQ}"

# ── Count retained reads ──────────────────────────────────────────────────────
RETAINED=$(zcat "${OUT_FASTQ}" | awk 'NR%4==1' | wc -l)
HOST=$(( TOTAL - RETAINED ))
HOST_PCT=$(awk "BEGIN {printf \"%.2f\", 100 * ${HOST} / ${TOTAL}}")

echo "[$(date)] Retained reads:    ${RETAINED}"
echo "[$(date)] Host reads removed: ${HOST} (${HOST_PCT}%)"

# ── Append to summary TSV (file-locked) ──────────────────────────────────────
{
  flock -x 200
  if [[ ! -f "${SUMMARY}" ]]; then
    printf 'sample\ttotal_reads\thost_reads\tretained_reads\n' > "${SUMMARY}"
  fi
  printf '%s\t%d\t%d\t%d\n' "${SAMPLE}" "${TOTAL}" "${HOST}" "${RETAINED}" \
    >> "${SUMMARY}"
} 200>"${SUMMARY}.lock"

echo "[$(date)] ${SAMPLE} complete."
