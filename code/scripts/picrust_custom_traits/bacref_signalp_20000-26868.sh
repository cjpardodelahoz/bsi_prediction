#!/bin/bash

#SBATCH --array=1-6869%500
#SBATCH --mem=16G         # Memory per task
#SBATCH -c 4              # Number of CPU cores per task
#SBATCH --time=48:00:00   # Maximum runtime
#SBATCH --error=log/picrust_custom_traits/bacref_signalp_20000-26868_%A_%a.err
#SBATCH --output=log/picrust_custom_traits/bacref_signalp_20000-26868_%A_%a.out
#SBATCH --partition=preemptable

# Activate conda
source $(conda info --base)/etc/profile.d/conda.sh
conda activate signalp

# Get the genome accession for the current task (lines 20000-26868 of the list)
LINE=$((SLURM_ARRAY_TASK_ID + 19999))
ACC=$(sed -n "${LINE}p" misc_files/picrust_custom_traits/bacteria_genomes.txt)

# Set paths
PUL_DIR="analyses/picrust_custom_traits/bacref_pul_prediction/${ACC}"
PROTEINS="${PUL_DIR}/CGC.faa"
OUT_DIR="${PUL_DIR}/signalp"

# Remove output directory if it exists
rm -r ${OUT_DIR}

# Run SignalP
signalp6 --fastafile ${PROTEINS} \
    --organism other \
    --output_dir ${OUT_DIR} \
    --format none \
    --mode fast \
    --torch_num_threads 4
