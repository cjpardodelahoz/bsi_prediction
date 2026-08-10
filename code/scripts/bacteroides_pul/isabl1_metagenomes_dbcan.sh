#!/bin/bash

#SBATCH --array=1-2053%100
#SBATCH --mem=16G
#SBATCH -c 8
#SBATCH --time=24:00:00
#SBATCH --error=log/bacteroides_pul/isabl1_metagenomes_dbcan_%A_%a.err
#SBATCH --output=log/bacteroides_pul/isabl1_metagenomes_dbcan_%A_%a.out
#SBATCH --partition=cpu

# Activate conda
source $(conda info --base)/etc/profile.d/conda.sh
conda activate dbcan

# Set paths
SAMPLE_FILE="misc_files/bacteroides_pul/isabl1_succesful_assemblies.txt"
ASSEMBLY_DIR="analyses/bacteroides_pul/metagenomes/assembly/metaspades"
OUTPUT_DIR="analyses/bacteroides_pul/metagenome_pul_prediction/isabl1"
DB_DIR="/data1/xavierj/carlos/dbs/dbcan"

# Get sample name for current task
SAMPLE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$SAMPLE_FILE")

# Input contigs file (filtered to >= 1000 bp)
CONTIGS="${ASSEMBLY_DIR}/${SAMPLE}/contigs_1000.fasta"

# Create output directory for this sample
SAMPLE_OUTPUT_DIR="${OUTPUT_DIR}/${SAMPLE}"
mkdir -p "${SAMPLE_OUTPUT_DIR}"

# --- Step 1: Predict CGCs and PULs with dbCAN ---
run_dbcan easy_substrate \
  --input_raw_data "${CONTIGS}" \
  --mode meta \
  --output_dir "${SAMPLE_OUTPUT_DIR}" \
  --db_dir "${DB_DIR}" \
  --input_gff "${SAMPLE_OUTPUT_DIR}/uniInput.gff" \
  --gff_type prodigal \
  --threads 8
