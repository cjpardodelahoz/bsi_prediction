#!/bin/bash

#SBATCH --array=1-2045%500
#SBATCH --mem=16G
#SBATCH -c 4
#SBATCH --time=48:00:00
#SBATCH --error=log/bacteroides_pul/isabl1_metagenomes_signalp_%A_%a.err
#SBATCH --output=log/bacteroides_pul/isabl1_metagenomes_signalp_%A_%a.out
#SBATCH --partition=preemptable

# Activate conda
source $(conda info --base)/etc/profile.d/conda.sh
conda activate signalp

# Get the sample name for the current task
SAMPLE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" misc_files/bacteroides_pul/isabl1_metagenomes_dbcan_successful.txt)

# Set paths
PUL_DIR="analyses/bacteroides_pul/metagenome_pul_prediction/isabl1/${SAMPLE}"
PROTEINS="${PUL_DIR}/CGC.faa"
OUT_DIR="${PUL_DIR}/signalp"

# Remove output directory if it exists
rm -rf ${OUT_DIR}

# --- Step 1: Predict signal peptides with SignalP6 ---
signalp6 --fastafile ${PROTEINS} \
    --organism other \
    --output_dir ${OUT_DIR} \
    --format none \
    --mode fast \
    --torch_num_threads 4
