#!/bin/bash
#SBATCH --array=1-4
#SBATCH --mem=32G
#SBATCH -c 8
#SBATCH --time=04:00:00
#SBATCH --error=log/efaecium_epigenomics/phase1_modkit_%A_%a.err
#SBATCH --output=log/efaecium_epigenomics/phase1_modkit_%A_%a.out
#SBATCH --partition=cpu

source $(conda info --base)/etc/profile.d/conda.sh
conda activate /data1/xavierj/carlos/envs/pbmm2

# modkit installed as standalone binary (not conda) — v0.6.4
MODKIT=/data1/xavierj/carlos/modkit/modkit
SAMTOOLS=/data1/xavierj/carlos/envs/pbmm2/bin/samtools

# --- Variables ---
MANIFEST=misc_files/efaecium_epigenomics/phase1_samples.tsv
BAM_DIR=analyses/efaecium_epigenomics/phase1/bams
REF_DIR=analyses/efaecium_epigenomics/phase1/refs
OUT_DIR=analyses/efaecium_epigenomics/phase1/pileup
THREADS=$SLURM_CPUS_PER_TASK

LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ${MANIFEST})
SAMPLE=$(echo "$LINE" | cut -f1)
PATIENT=$(echo "$LINE" | cut -f3)

BAM=${BAM_DIR}/${SAMPLE}/${SAMPLE}_efaecium.bam
REF=${REF_DIR}/patient${PATIENT}_combined.fasta
OUT_SAMPLE_DIR=${OUT_DIR}/${SAMPLE}
TMP_BAM=${OUT_SAMPLE_DIR}/${SAMPLE}_mapq20_tmp.bam
mkdir -p ${OUT_SAMPLE_DIR}

echo "[$(date)] SAMPLE=${SAMPLE}  PATIENT=${PATIENT}"

# --- Step 1: Filter BAM to mapQ >= 20 and run modkit pileup ---
echo "[$(date)] samtools filter mapq20: ${SAMPLE}"
${SAMTOOLS} view -b -q 20 -@ ${THREADS} ${BAM} -o ${TMP_BAM}
${SAMTOOLS} index -@ ${THREADS} ${TMP_BAM}

echo "[$(date)] modkit pileup mapq20: ${SAMPLE}"
${MODKIT} pileup \
    -r ${REF} \
    -t ${THREADS} \
    --no-filtering \
    ${TMP_BAM} \
    ${OUT_SAMPLE_DIR}/${SAMPLE}_m6A_mapq20.bed

rm -f ${TMP_BAM} ${TMP_BAM}.bai

echo "[$(date)] mapq20 lines: $(wc -l < ${OUT_SAMPLE_DIR}/${SAMPLE}_m6A_mapq20.bed)"

# --- Step 2: modkit pileup on all reads (mapQ >= 0, shared core included) ---
echo "[$(date)] modkit pileup mapq0: ${SAMPLE}"
${MODKIT} pileup \
    -r ${REF} \
    -t ${THREADS} \
    --no-filtering \
    ${BAM} \
    ${OUT_SAMPLE_DIR}/${SAMPLE}_m6A_mapq0.bed

echo "[$(date)] mapq0 lines: $(wc -l < ${OUT_SAMPLE_DIR}/${SAMPLE}_m6A_mapq0.bed)"
echo "[$(date)] Done: ${SAMPLE}"

