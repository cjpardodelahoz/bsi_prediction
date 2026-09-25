#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
prediction_path <- if (length(args) >= 1) args[[1]] else "analyses/picrust_custom_traits/liao_rerun_all_digestive/cazy_custom_predicted_all_digestive.tsv.gz"
output_stem <- if (length(args) >= 2) args[[2]] else "picrust_custom_traits_asv_family_tree_all_digestive"
source("code/scripts/picrust_custom_traits/plot_asv_family_tree_validation.R", local = TRUE)
