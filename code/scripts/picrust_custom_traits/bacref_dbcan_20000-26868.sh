#!/bin/bash

#SBATCH --array=1-6869%500
#SBATCH --mem=16G         # Memory per task
#SBATCH -c 4              # Number of CPU cores per task
#SBATCH --time=24:00:00   # Maximum runtime
#SBATCH --error=log/picrust_custom_traits/bacref_dbcan_20000-26868_%A_%a.err
#SBATCH --output=log/picrust_custom_traits/bacref_dbcan_20000-26868_%A_%a.out
#SBATCH --partition=cpu

# Activate conda
source $(conda info --base)/etc/profile.d/conda.sh
conda activate dbcan

# Set paths
GENOME_DIR="analyses/picrust_custom_traits/bacteria_genomes"
OUTPUT_DIR="analyses/picrust_custom_traits/bacref_pul_prediction"
DB_DIR="/data1/xavierj/carlos/dbs/dbcan"

# Get the genome accession for the current task (lines 20000-26868 of the list)
LINE=$((SLURM_ARRAY_TASK_ID + 19999))
ACC=$(sed -n "${LINE}p" misc_files/picrust_custom_traits/bacteria_genomes.txt)

# Create output directory for the current genome and decompress into it
GENOME_OUTPUT_DIR="${OUTPUT_DIR}/${ACC}"
mkdir -p ${GENOME_OUTPUT_DIR}
GENOME_FNA="${GENOME_OUTPUT_DIR}/genome.fna"
gunzip -c "${GENOME_DIR}/${ACC}_genomic.fna.gz" > "${GENOME_FNA}"

# Run dbCAN
run_dbcan easy_substrate \
  --input_raw_data ${GENOME_FNA} \
  --mode prok \
  --output_dir ${GENOME_OUTPUT_DIR} \
  --db_dir ${DB_DIR} \
  --input_gff ${GENOME_OUTPUT_DIR}/uniInput.gff \
  --gff_type prodigal

# Drop the decompressed genome copy; keep only dbCAN outputs
rm -f "${GENOME_FNA}"
