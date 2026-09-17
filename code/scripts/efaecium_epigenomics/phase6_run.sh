#!/bin/bash
#SBATCH --mem=8G
#SBATCH -c 1
#SBATCH --time=01:00:00
#SBATCH --error=log/efaecium_epigenomics/phase6_is_intersection_%j.err
#SBATCH --output=log/efaecium_epigenomics/phase6_is_intersection_%j.out
#SBATCH --partition=cpu

source $(conda info --base)/etc/profile.d/conda.sh
conda activate /data1/xavierj/carlos/envs/biopython

PY=python3
SCRIPT=code/scripts/efaecium_epigenomics/phase6_is_intersection.py

REF_DIR=analyses/efaecium_epigenomics/phase1/refs
ISESCAN_BASE=analyses/enterococcus_diversity_III/isescan
OUT_DIR=analyses/efaecium_epigenomics/phase6

mkdir -p ${OUT_DIR}

# --- 1179I ST736 ---
ISESCAN_1179I=$(find ${ISESCAN_BASE}/1179I__hifiasm_meta__s1_ctg000002c/ -name 's1_ctg000002c.fasta.csv' | head -1)
echo "[$(date)] 1179I ISEScan: ${ISESCAN_1179I}"
${PY} ${SCRIPT} \
    --ref     ${REF_DIR}/patient1179_combined.fasta \
    --isescan ${ISESCAN_1179I} \
    --contig  s1.ctg000002c \
    --out     ${OUT_DIR}/1179I_ST736

# --- 1179C ST736 (same assembly, different methylome sample) ---
ISESCAN_1179C=$(find ${ISESCAN_BASE}/1179C__hifiasm_meta__s1_ctg000002c/ -name 's1_ctg000002c.fasta.csv' | head -1)
echo "[$(date)] 1179C ISEScan: ${ISESCAN_1179C}"
${PY} ${SCRIPT} \
    --ref     ${REF_DIR}/patient1179_combined.fasta \
    --isescan ${ISESCAN_1179C} \
    --contig  s1.ctg000002c \
    --out     ${OUT_DIR}/1179C_ST736

echo "[$(date)] Phase 6 done."
