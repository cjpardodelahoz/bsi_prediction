#!/bin/bash
#SBATCH --array=1-4
#SBATCH --mem=16G
#SBATCH -c 8
#SBATCH --time=02:00:00
#SBATCH --error=log/efaecium_epigenomics/phase2_modkit_findmotifs_%A_%a.err
#SBATCH --output=log/efaecium_epigenomics/phase2_modkit_findmotifs_%A_%a.out
#SBATCH --partition=cpu

# modkit installed as standalone binary (not conda) — v0.6.4
MODKIT=/data1/xavierj/carlos/modkit/modkit

# --- Variables ---
MANIFEST=misc_files/efaecium_epigenomics/phase1_samples.tsv
PILEUP_DIR=analyses/efaecium_epigenomics/phase1/pileup
REF_DIR=analyses/efaecium_epigenomics/phase1/refs
OUT_DIR=analyses/efaecium_epigenomics/phase2/modkit_findmotifs
THREADS=$SLURM_CPUS_PER_TASK

LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ${MANIFEST})
SAMPLE=$(echo "$LINE" | cut -f1)
PATIENT=$(echo "$LINE" | cut -f3)

REF=${REF_DIR}/patient${PATIENT}_combined.fasta
OUT_SAMPLE_DIR=${OUT_DIR}/${SAMPLE}
mkdir -p ${OUT_SAMPLE_DIR}

echo "[$(date)] SAMPLE=${SAMPLE}  PATIENT=${PATIENT}"

# --- Step 1: modkit find-motifs on mapQ >= 20 bedMethyl (strain-unique) ---
echo "[$(date)] modkit find-motifs mapq20: ${SAMPLE}"
${MODKIT} find-motifs \
    -i ${PILEUP_DIR}/${SAMPLE}/${SAMPLE}_m6A_mapq20.bed \
    -r ${REF} \
    -t ${THREADS} \
    --force-override-spec \
    -o ${OUT_SAMPLE_DIR}/${SAMPLE}_motifs_mapq20.tsv \
    --log-filepath ${OUT_SAMPLE_DIR}/${SAMPLE}_motifs_mapq20.log

echo "[$(date)] mapq20 motifs: $(tail -n +2 ${OUT_SAMPLE_DIR}/${SAMPLE}_motifs_mapq20.tsv 2>/dev/null | wc -l)"
echo "[$(date)] Done: ${SAMPLE}"
