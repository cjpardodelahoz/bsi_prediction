#!/bin/bash

#SBATCH --mem=64G
#SBATCH -c 16
#SBATCH --time=12:00:00
#SBATCH --error=log/picrust_custom_traits/hsp_custom_traits_all_digestive_%j.err
#SBATCH --output=log/picrust_custom_traits/hsp_custom_traits_all_digestive_%j.out
#SBATCH --partition=cpu

source $(conda info --base)/etc/profile.d/conda.sh
conda activate picrust2

RERUN_DIR="analyses/picrust_custom_traits/liao_rerun_all_digestive"
TREE="analyses/picrust_custom_traits/liao_rerun/out.tre"
TRAIT_TABLE="analyses/picrust_custom_traits/custom_trait_table_all_digestive.tsv"
OUT="${RERUN_DIR}/cazy_custom_predicted_all_digestive.tsv.gz"

mkdir -p "${RERUN_DIR}"
cp "${TREE}" "${RERUN_DIR}/out.tre"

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
