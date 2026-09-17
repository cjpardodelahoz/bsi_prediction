#!/bin/bash
#SBATCH --array=1-4
#SBATCH --mem=16G
#SBATCH -c 4
#SBATCH --time=04:00:00
#SBATCH --error=log/efaecium_epigenomics/phase2_pbmotifmaker_%A_%a.err
#SBATCH --output=log/efaecium_epigenomics/phase2_pbmotifmaker_%A_%a.out
#SBATCH --partition=cpu

source $(conda info --base)/etc/profile.d/conda.sh
# No conda env needed — pbmotifmaker is in SMRT Tools; gunzip is system
export PATH=/data1/xavierj/carlos/smrttools/smrtcmds/bin:$PATH

# --- Variables ---
MANIFEST=misc_files/efaecium_epigenomics/phase1_samples.tsv
IPD_DIR=analyses/efaecium_epigenomics/phase1/ipdsummary
REF_DIR=analyses/efaecium_epigenomics/phase1/refs
OUT_DIR=analyses/efaecium_epigenomics/phase2/pbmotifmaker

LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ${MANIFEST})
SAMPLE=$(echo "$LINE" | cut -f1)
PATIENT=$(echo "$LINE" | cut -f3)

REF=${REF_DIR}/patient${PATIENT}_combined.fasta
OUT_SAMPLE_DIR=${OUT_DIR}/${SAMPLE}
mkdir -p ${OUT_SAMPLE_DIR}

TMPD=analyses/efaecium_epigenomics/phase2/tmp/pbmotif_${SAMPLE}_${SLURM_JOB_ID}
mkdir -p ${TMPD}

echo "[$(date)] SAMPLE=${SAMPLE}  PATIENT=${PATIENT}"

# --- Step 1: pbmotifmaker on mapQ >= 20 modifications (strain-unique) ---
echo "[$(date)] pbmotifmaker find mapq20: ${SAMPLE}"
zcat ${IPD_DIR}/${SAMPLE}/${SAMPLE}_modifications_mapq20.gff.gz > ${TMPD}/mods_mapq20.gff

pbmotifmaker find \
    --min-score 100 \
    ${REF} \
    ${TMPD}/mods_mapq20.gff \
    ${OUT_SAMPLE_DIR}/${SAMPLE}_motifs_mapq20.csv

echo "[$(date)] mapq20 motifs: $(tail -n +2 ${OUT_SAMPLE_DIR}/${SAMPLE}_motifs_mapq20.csv 2>/dev/null | wc -l)"

# --- Step 2: pbmotifmaker on mapQ >= 0 modifications (shared core included) ---
echo "[$(date)] pbmotifmaker find mapq0: ${SAMPLE}"
zcat ${IPD_DIR}/${SAMPLE}/${SAMPLE}_modifications_mapq0.gff.gz > ${TMPD}/mods_mapq0.gff

pbmotifmaker find \
    --min-score 100 \
    ${REF} \
    ${TMPD}/mods_mapq0.gff \
    ${OUT_SAMPLE_DIR}/${SAMPLE}_motifs_mapq0.csv

echo "[$(date)] mapq0 motifs: $(tail -n +2 ${OUT_SAMPLE_DIR}/${SAMPLE}_motifs_mapq0.csv 2>/dev/null | wc -l)"

rm -rf ${TMPD}
echo "[$(date)] Done: ${SAMPLE}"
