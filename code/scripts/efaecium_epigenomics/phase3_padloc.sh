#!/bin/bash
#SBATCH --array=1-9
#SBATCH --mem=16G
#SBATCH -c 8
#SBATCH --time=02:00:00
#SBATCH --error=log/efaecium_epigenomics/phase3_padloc_%A_%a.err
#SBATCH --output=log/efaecium_epigenomics/phase3_padloc_%A_%a.out
#SBATCH --partition=cpu

source $(conda info --base)/etc/profile.d/conda.sh
conda activate /data1/xavierj/carlos/envs/padloc
PADLOC=/data1/xavierj/carlos/envs/padloc/bin/padloc

# --- Variables ---
MANIFEST=misc_files/efaecium_epigenomics/phase3_chromosomes.tsv
PROKKA_DIR=analyses/efaecium_epigenomics/phase3/prokka
OUT_DIR=analyses/efaecium_epigenomics/phase3/padloc
THREADS=$SLURM_CPUS_PER_TASK

LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ${MANIFEST})
GENOME_ID=$(echo "$LINE" | cut -f1)

FAA=${PROKKA_DIR}/${GENOME_ID}/${GENOME_ID}.faa
GFF=${PROKKA_DIR}/${GENOME_ID}/${GENOME_ID}.gff
OUT_SAMPLE_DIR=${OUT_DIR}/${GENOME_ID}
mkdir -p ${OUT_SAMPLE_DIR}

echo "[$(date)] GENOME_ID=${GENOME_ID}"

# --- Step 1: PADLOC ---
${PADLOC} \
    --faa ${FAA} \
    --gff ${GFF} \
    --outdir ${OUT_SAMPLE_DIR} \
    --cpu ${THREADS}

echo "[$(date)] PADLOC hits: $(ls ${OUT_SAMPLE_DIR}/*.csv 2>/dev/null | xargs wc -l 2>/dev/null | tail -1 || echo '?')"
echo "[$(date)] Done: ${GENOME_ID}"
