#!/bin/bash

#SBATCH --mem=4G
#SBATCH -c 1
#SBATCH --time=04:00:00
#SBATCH --error=log/picrust_custom_traits/build_custom_trait_table_all_digestive_%j.err
#SBATCH --output=log/picrust_custom_traits/build_custom_trait_table_all_digestive_%j.out
#SBATCH --partition=cpu

python3 code/scripts/picrust_custom_traits/build_custom_trait_table.py \
  misc_files/picrust_custom_traits/bacteria_genomes.txt \
  analyses/picrust_custom_traits/custom_trait_table_all_digestive.tsv \
  all_digestive
