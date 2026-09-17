#!/bin/bash
#SBATCH --array=1-2
#SBATCH --mem=64G
#SBATCH -c 16
#SBATCH --time=12:00:00
#SBATCH --error=log/efaecium_epigenomics/phase1_ipd_rerun_%A_%a.err
#SBATCH --output=log/efaecium_epigenomics/phase1_ipd_rerun_%A_%a.out
#SBATCH --partition=cpu

# Full re-run of ipdSummary pipeline for 1179C (task 1) and 1179I (task 2).
# Previous run failed because pbmm2 sort wrote to /tmp which ran out of space.
# Fix: --sort-tmp pointing to /data1/.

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
SORT_TMP=analyses/efaecium_epigenomics/phase1/tmp/sort_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}
export TMPDIR=${SORT_TMP}

LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ${MANIFEST})
SAMPLE=$(echo "$LINE" | cut -f1)
BARCODE=$(echo "$LINE" | cut -f2)
PATIENT=$(echo "$LINE" | cut -f3)

IN_BAM=${BAM_ROOT}/${BAM_PREFIX}.${BARCODE}.bam
REF=${REF_DIR}/patient${PATIENT}_combined.fasta
OUT_SAMPLE_DIR=${OUT_DIR}/${SAMPLE}
BYSTRAND_ALIGNED=${OUT_SAMPLE_DIR}/${SAMPLE}_bystrand_efaecium.bam

mkdir -p ${OUT_SAMPLE_DIR} ${SORT_TMP}

echo "[$(date)] SAMPLE=${SAMPLE}  BARCODE=${BARCODE}  PATIENT=${PATIENT}"

# --- Step 1: Index reference FASTA ---
if [[ ! -f ${REF}.fai ]]; then
    samtools faidx ${REF}
fi

# --- Step 2: ccs-kinetics-bystrandify ---
echo "[$(date)] ccs-kinetics-bystrandify: ${SAMPLE}"
TMPD=analyses/efaecium_epigenomics/phase1/tmp/bystrand_${SAMPLE}_${SLURM_JOB_ID}
mkdir -p ${TMPD}
BYSTRAND_BAM=${TMPD}/${SAMPLE}_bystrand.bam

ccs-kinetics-bystrandify ${IN_BAM} ${BYSTRAND_BAM}

if [[ ! -f ${BYSTRAND_BAM} ]]; then
    echo "[$(date)] ERROR: bystrandify produced no output for ${SAMPLE}" >&2
    exit 1
fi

# --- Step 3: pbmm2 align with explicit sort-tmp to avoid /tmp filling up ---
echo "[$(date)] pbmm2 align bystrand BAM: ${SAMPLE}"
pbmm2 align \
    --preset HiFi \
    --sort \
    -j ${THREADS} \
    ${REF} \
    ${BYSTRAND_BAM} \
    ${BYSTRAND_ALIGNED}

if [[ ! -f ${BYSTRAND_ALIGNED} ]]; then
    echo "[$(date)] ERROR: pbmm2 produced no output for ${SAMPLE}" >&2
    exit 1
fi

samtools index ${BYSTRAND_ALIGNED}
rm -f ${BYSTRAND_BAM}
rm -rf ${SORT_TMP}

echo "[$(date)] Flagstat bystrand:"
samtools flagstat ${BYSTRAND_ALIGNED}

# --- Step 4: pbindex (.pbi) ---
echo "[$(date)] pbindex: ${SAMPLE}"
pbindex ${BYSTRAND_ALIGNED}

# --- Step 5: ipdSummary at mapQ >= 20 ---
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

echo "[$(date)] mapq20 modifications: $(zcat ${OUT_SAMPLE_DIR}/${SAMPLE}_modifications_mapq20.gff.gz | grep -v '^#' | wc -l)"

# --- Step 6: ipdSummary at mapQ >= 0 ---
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

echo "[$(date)] mapq0 modifications: $(zcat ${OUT_SAMPLE_DIR}/${SAMPLE}_modifications_mapq0.gff.gz | grep -v '^#' | wc -l)"

rm -rf ${TMPD}
echo "[$(date)] Done: ${SAMPLE}"
