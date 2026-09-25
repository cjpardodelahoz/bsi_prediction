#!/bin/bash
#SBATCH --mem=16G
#SBATCH -c 2
#SBATCH --time=01:00:00
#SBATCH --error=log/picrust_custom_traits/phylum_validation_all_digestive_%j.err
#SBATCH --output=log/picrust_custom_traits/phylum_validation_all_digestive_%j.out
#SBATCH --partition=cpu

source $(conda info --base)/etc/profile.d/conda.sh
conda activate r-4.4.2
Rscript code/scripts/picrust_custom_traits/plot_phylum_tree_validation.R \
  analyses/picrust_custom_traits/custom_trait_table_all_digestive.tsv \
  picrust_custom_traits_phylum_tree_all_digestive
