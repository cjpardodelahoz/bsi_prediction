#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
trait_table_path <- if (length(args) >= 1) args[[1]] else "analyses/picrust_custom_traits/custom_trait_table_all_digestive.tsv"
output_stem <- if (length(args) >= 2) args[[2]] else "picrust_custom_traits_phylum_tree_all_digestive"
source("code/scripts/picrust_custom_traits/plot_phylum_tree_validation.R", local = TRUE)
