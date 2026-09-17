#!/bin/bash
#SBATCH --array=4
#SBATCH --mem=128G
#SBATCH -c 16
#SBATCH --time=08:00:00
#SBATCH --error=log/efaecium_epigenomics/phase1_ipd_pbi_%A_%a.err
#SBATCH --output=log/efaecium_epigenomics/phase1_ipd_pbi_%A_%a.out
#SBATCH --partition=cpu

# Finish ipdSummary for 1044E (task 3) and 1044N (task 4):
# bystrand aligned BAMs already exist — just need samtools faidx + pbindex + ipdSummary.
# Root cause of previous crash: missing .fai on reference FASTA.

source $(conda info --base)/etc/profile.d/conda.sh
conda activate /data1/xavierj/carlos/envs/pbmm2

export PATH=/data1/xavierj/carlos/smrttools/smrtcmds/bin:$PATH

# --- Variables ---
MANIFEST=misc_files/efaecium_epigenomics/phase1_samples.tsv
REF_DIR=analyses/efaecium_epigenomics/phase1/refs
OUT_DIR=analyses/efaecium_epigenomics/phase1/ipdsummary
THREADS=$SLURM_CPUS_PER_TASK

LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ${MANIFEST})
SAMPLE=$(echo "$LINE" | cut -f1)
PATIENT=$(echo "$LINE" | cut -f3)

REF=${REF_DIR}/patient${PATIENT}_combined.fasta
BYSTRAND_ALIGNED=${OUT_DIR}/${SAMPLE}/${SAMPLE}_bystrand_efaecium.bam

echo "[$(date)] SAMPLE=${SAMPLE}  PATIENT=${PATIENT}"
echo "[$(date)] Using existing bystrand BAM: ${BYSTRAND_ALIGNED}"

# --- Step 1: Index the reference FASTA (.fai) if not already present ---
if [[ ! -f ${REF}.fai ]]; then
    echo "[$(date)] samtools faidx ${REF}"
    samtools faidx ${REF}
else
    echo "[$(date)] .fai already exists"
fi

# --- Step 2: Build PacBio .pbi index ---
if [[ ! -f ${BYSTRAND_ALIGNED}.pbi ]]; then
    echo "[$(date)] pbindex ${BYSTRAND_ALIGNED}"
    pbindex ${BYSTRAND_ALIGNED}
else
    echo "[$(date)] .pbi already exists"
fi

# --- Step 3: ipdSummary at mapQ >= 20 ---
echo "[$(date)] ipdSummary mapq20: ${SAMPLE}"
ipdSummary \
    ${BYSTRAND_ALIGNED} \
    --reference ${REF} \
    --identify m6A,m4C \
    --mapQvThreshold 20 \
    --methylFraction \
    --numWorkers ${THREADS} \
    --gff ${OUT_DIR}/${SAMPLE}/${SAMPLE}_modifications_mapq20.gff \
    --csv ${OUT_DIR}/${SAMPLE}/${SAMPLE}_modifications_mapq20.csv

gzip -f ${OUT_DIR}/${SAMPLE}/${SAMPLE}_modifications_mapq20.gff
gzip -f ${OUT_DIR}/${SAMPLE}/${SAMPLE}_modifications_mapq20.csv

echo "[$(date)] mapq20 modifications: $(zcat ${OUT_DIR}/${SAMPLE}/${SAMPLE}_modifications_mapq20.gff.gz | grep -v '^#' | wc -l)"

# --- Step 4: ipdSummary at mapQ >= 0 ---
echo "[$(date)] ipdSummary mapq0: ${SAMPLE}"
ipdSummary \
    ${BYSTRAND_ALIGNED} \
    --reference ${REF} \
    --identify m6A,m4C \
    --mapQvThreshold 0 \
    --methylFraction \
    --numWorkers ${THREADS} \
    --gff ${OUT_DIR}/${SAMPLE}/${SAMPLE}_modifications_mapq0.gff \
    --csv ${OUT_DIR}/${SAMPLE}/${SAMPLE}_modifications_mapq0.csv

gzip -f ${OUT_DIR}/${SAMPLE}/${SAMPLE}_modifications_mapq0.gff
gzip -f ${OUT_DIR}/${SAMPLE}/${SAMPLE}_modifications_mapq0.csv

echo "[$(date)] mapq0 modifications: $(zcat ${OUT_DIR}/${SAMPLE}/${SAMPLE}_modifications_mapq0.gff.gz | grep -v '^#' | wc -l)"

echo "[$(date)] Done: ${SAMPLE}"
