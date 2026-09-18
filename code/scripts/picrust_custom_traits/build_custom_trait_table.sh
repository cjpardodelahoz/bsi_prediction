#!/bin/bash

#SBATCH --mem=4G
#SBATCH -c 1
#SBATCH --time=04:00:00
#SBATCH --error=log/picrust_custom_traits/build_custom_trait_table_%j.err
#SBATCH --output=log/picrust_custom_traits/build_custom_trait_table_%j.out
#SBATCH --partition=cpu

python3 code/scripts/picrust_custom_traits/build_custom_trait_table.py
