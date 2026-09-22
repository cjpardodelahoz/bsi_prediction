#!/bin/bash

#SBATCH --mem=64G
#SBATCH -c 16
#SBATCH --time=12:00:00
#SBATCH --error=log/picrust_custom_traits/hsp_custom_traits_%j.err
#SBATCH --output=log/picrust_custom_traits/hsp_custom_traits_%j.out
#SBATCH --partition=cpu

# Activate conda
source $(conda info --base)/etc/profile.d/conda.sh
conda activate picrust2

# Variables
RERUN_DIR="analyses/picrust_custom_traits/liao_rerun"
TREE="${RERUN_DIR}/out.tre"
TRAIT_TABLE="analyses/picrust_custom_traits/custom_trait_table.tsv"
OUT="${RERUN_DIR}/cazy_custom_predicted.tsv.gz"

# Hidden-state prediction on the collaborator's existing placed tree, swapping
# only the trait table so results stay comparable to their Figure 1E run.
# chunk_size is set so all 16 processes get work (default 500 would make only
# 2 chunks for our 540 traits, leaving most cores idle).
hsp.py \
  --tree "${TREE}" \
  --observed_trait_table "${TRAIT_TABLE}" \
  --output "${OUT}" \
  --hsp_method mp \
  --check \
  --processes 16 \
  --chunk_size 34 \
  --seed 100 \
  --verbose
