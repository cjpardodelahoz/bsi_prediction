#!/bin/bash
#SBATCH --mem=16G
#SBATCH -c 2
#SBATCH --time=01:00:00
#SBATCH --error=log/picrust_custom_traits/asv_family_validation_all_digestive_%j.err
#SBATCH --output=log/picrust_custom_traits/asv_family_validation_all_digestive_%j.out
#SBATCH --partition=cpu

source $(conda info --base)/etc/profile.d/conda.sh
conda activate r-4.4.2
Rscript code/scripts/picrust_custom_traits/plot_asv_family_tree_validation.R \
  analyses/picrust_custom_traits/liao_rerun_all_digestive/cazy_custom_predicted_all_digestive.tsv.gz \
  picrust_custom_traits_asv_family_tree_all_digestive
