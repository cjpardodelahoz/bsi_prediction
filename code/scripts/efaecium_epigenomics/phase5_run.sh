#!/bin/bash
#SBATCH --mem=16G
#SBATCH -c 1
#SBATCH --time=01:00:00
#SBATCH --error=log/efaecium_epigenomics/phase5_motif_annotation_%j.err
#SBATCH --output=log/efaecium_epigenomics/phase5_motif_annotation_%j.out
#SBATCH --partition=cpu

source $(conda info --base)/etc/profile.d/conda.sh
conda activate /data1/xavierj/carlos/envs/biopython

PY=python3
SCRIPT=code/scripts/efaecium_epigenomics/phase5_motif_annotation.py

REF_DIR=analyses/efaecium_epigenomics/phase1/refs
PILEUP_DIR=analyses/efaecium_epigenomics/phase1/pileup
PROKKA_DIR=analyses/efaecium_epigenomics/phase3/prokka
OUT_DIR=analyses/efaecium_epigenomics/phase5

mkdir -p ${OUT_DIR}

# --- 1179I ST736 (mapq0 — all reads, highest site count) ---
echo "[$(date)] Running 1179I ST736 mapq0"
${PY} ${SCRIPT} \
    --ref   ${REF_DIR}/patient1179_combined.fasta \
    --bed   ${PILEUP_DIR}/1179I/1179I_m6A_mapq0.bed \
    --gff   ${PROKKA_DIR}/1179I_hifiasm_ST736/1179I_hifiasm_ST736.gff \
    --contig s1.ctg000002c \
    --out   ${OUT_DIR}/1179I_ST736_mapq0 \
    --upstream-bp 200

# --- 1179I ST736 (mapq20 — strain-unique positions) ---
echo "[$(date)] Running 1179I ST736 mapq20"
${PY} ${SCRIPT} \
    --ref   ${REF_DIR}/patient1179_combined.fasta \
    --bed   ${PILEUP_DIR}/1179I/1179I_m6A_mapq20.bed \
    --gff   ${PROKKA_DIR}/1179I_hifiasm_ST736/1179I_hifiasm_ST736.gff \
    --contig s1.ctg000002c \
    --out   ${OUT_DIR}/1179I_ST736_mapq20 \
    --upstream-bp 200

# --- 1179C ST736 (mapq0 — cross-timepoint comparison) ---
echo "[$(date)] Running 1179C ST736 mapq0"
${PY} ${SCRIPT} \
    --ref   ${REF_DIR}/patient1179_combined.fasta \
    --bed   ${PILEUP_DIR}/1179C/1179C_m6A_mapq0.bed \
    --gff   ${PROKKA_DIR}/1179C_hifiasm_ST736/1179C_hifiasm_ST736.gff \
    --contig s1.ctg000002c \
    --out   ${OUT_DIR}/1179C_ST736_mapq0 \
    --upstream-bp 200

echo "[$(date)] Phase 5 done."
