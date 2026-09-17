#!/bin/bash
#SBATCH --array=1-4
#SBATCH --mem=48G
#SBATCH -c 16
#SBATCH --time=24:00:00
#SBATCH --error=log/efaecium_epigenomics/phase1_ipd_%A_%a.err
#SBATCH --output=log/efaecium_epigenomics/phase1_ipd_%A_%a.out
#SBATCH --partition=cpu

source $(conda info --base)/etc/profile.d/conda.sh
conda activate /data1/xavierj/carlos/envs/pbmm2

export PATH=/data1/xavierj/carlos/smrttools/smrtcmds/bin:$PATH

# --- Variables ---
MANIFEST=misc_files/efaecium_epigenomics/phase1_samples.tsv
BAM_ROOT=data/reads/pacbio_trial/r84094_20251010_204426/1_B01/hifi_reads
BAM_PREFIX=m84094_251010_225445_s2.hifi_reads
REF_DIR=analyses/efaecium_epigenomics/phase1/refs
OUT_DIR=analyses/efaecium_epigenomics/phase1/ipdsummary
THREADS=$SLURM_CPUS_PER_TASK

LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ${MANIFEST})
SAMPLE=$(echo "$LINE" | cut -f1)
BARCODE=$(echo "$LINE" | cut -f2)
PATIENT=$(echo "$LINE" | cut -f3)

IN_BAM=${BAM_ROOT}/${BAM_PREFIX}.${BARCODE}.bam
REF=${REF_DIR}/patient${PATIENT}_combined.fasta
OUT_SAMPLE_DIR=${OUT_DIR}/${SAMPLE}
mkdir -p ${OUT_SAMPLE_DIR}

TMPD=analyses/efaecium_epigenomics/phase1/tmp/ipd_${SAMPLE}_${SLURM_JOB_ID}
mkdir -p ${TMPD}

echo "[$(date)] SAMPLE=${SAMPLE}  BARCODE=${BARCODE}  PATIENT=${PATIENT}"

# --- Step 1: ccs-kinetics-bystrandify ---
# Converts Revio fi/ri/fp/rp dual-strand kinetics tags -> pw/ip pseudo-byStrand format required by ipdSummary
echo "[$(date)] ccs-kinetics-bystrandify: ${SAMPLE}"
BYSTRAND_BAM=${TMPD}/${SAMPLE}_bystrand.bam
ccs-kinetics-bystrandify ${IN_BAM} ${BYSTRAND_BAM}

# --- Step 2: pbmm2 align bystrandified BAM ---
# Must use the same combined reference as phase1_align.sh
echo "[$(date)] pbmm2 align bystrand BAM: ${SAMPLE}"
BYSTRAND_ALIGNED=${OUT_SAMPLE_DIR}/${SAMPLE}_bystrand_efaecium.bam
pbmm2 align \
    --preset HiFi \
    --sort \
    -j ${THREADS} \
    ${REF} \
    ${BYSTRAND_BAM} \
    ${BYSTRAND_ALIGNED}

samtools index ${BYSTRAND_ALIGNED}

rm -f ${BYSTRAND_BAM}

echo "[$(date)] Flagstat bystrand:"
samtools flagstat ${BYSTRAND_ALIGNED}

# --- Step 3: ipdSummary at mapQ >= 20 (strain-unique) ---
echo "[$(date)] ipdSummary mapq20: ${SAMPLE}"
ipdSummary \
    ${BYSTRAND_ALIGNED} \
    --reference ${REF} \
    --identify m6A,m4C \
    --mapQvThreshold 20 \
    --methylFraction \
    --numWorkers ${THREADS} \
    --gff ${OUT_SAMPLE_DIR}/${SAMPLE}_modifications_mapq20.gff \
    --csv ${OUT_SAMPLE_DIR}/${SAMPLE}_modifications_mapq20.csv

gzip -f ${OUT_SAMPLE_DIR}/${SAMPLE}_modifications_mapq20.gff
gzip -f ${OUT_SAMPLE_DIR}/${SAMPLE}_modifications_mapq20.csv

# --- Step 4: ipdSummary at mapQ >= 0 (shared core included) ---
echo "[$(date)] ipdSummary mapq0: ${SAMPLE}"
ipdSummary \
    ${BYSTRAND_ALIGNED} \
    --reference ${REF} \
    --identify m6A,m4C \
    --mapQvThreshold 0 \
    --methylFraction \
    --numWorkers ${THREADS} \
    --gff ${OUT_SAMPLE_DIR}/${SAMPLE}_modifications_mapq0.gff \
    --csv ${OUT_SAMPLE_DIR}/${SAMPLE}_modifications_mapq0.csv

gzip -f ${OUT_SAMPLE_DIR}/${SAMPLE}_modifications_mapq0.gff
gzip -f ${OUT_SAMPLE_DIR}/${SAMPLE}_modifications_mapq0.csv

rm -rf ${TMPD}

echo "[$(date)] Done: ${SAMPLE}"
