#!/bin/bash
#SBATCH --array=1-9
#SBATCH --mem=16G
#SBATCH -c 8
#SBATCH --time=02:00:00
#SBATCH --error=log/efaecium_epigenomics/phase3_prokka_%A_%a.err
#SBATCH --output=log/efaecium_epigenomics/phase3_prokka_%A_%a.out
#SBATCH --partition=cpu

source $(conda info --base)/etc/profile.d/conda.sh
conda activate prokka

# --- Variables ---
MANIFEST=misc_files/efaecium_epigenomics/phase3_chromosomes.tsv
EFAECIUM_DIR=analyses/enterococcus_diversity_III/efaecium
OUT_DIR=analyses/efaecium_epigenomics/phase3/prokka
THREADS=$SLURM_CPUS_PER_TASK

LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ${MANIFEST})
GENOME_ID=$(echo "$LINE" | cut -f1)
SAMPLE=$(echo "$LINE" | cut -f2)
FASTA_FILE=$(echo "$LINE" | cut -f3)

FASTA=${EFAECIUM_DIR}/${SAMPLE}/${FASTA_FILE}
OUT_SAMPLE_DIR=${OUT_DIR}/${GENOME_ID}

echo "[$(date)] GENOME_ID=${GENOME_ID}  SAMPLE=${SAMPLE}"
echo "[$(date)] FASTA=${FASTA}"

# --- Step 1: Prokka annotation ---
mkdir -p ${OUT_SAMPLE_DIR}

prokka \
    --outdir ${OUT_SAMPLE_DIR} \
    --prefix ${GENOME_ID} \
    --genus Enterococcus \
    --species faecium \
    --kingdom Bacteria \
    --cpus ${THREADS} \
    --force \
    ${FASTA}

echo "[$(date)] Prokka done: $(grep -c '>' ${OUT_SAMPLE_DIR}/${GENOME_ID}.faa 2>/dev/null || echo '?') proteins"
echo "[$(date)] Done: ${GENOME_ID}"
