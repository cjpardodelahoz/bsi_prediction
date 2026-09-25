#!/usr/bin/env Rscript
# Validation plot: distribution of PICRUSt2-predicted digestive-CAZyme
# (+signal peptide) content per Liao ASV, summarised by the GTDB family of
# each ASV's closest reference genome, in the same tree + percentile-plot
# style as bacteroides_pul.qmd / the genome-level phylum figure.

suppressPackageStartupMessages({
  library(tidyverse)
  library(ape)
  library(treeio)
  library(ggtree)
  library(aplot)
})

args <- commandArgs(trailingOnly = TRUE)
prediction_path <- if (length(args) >= 1) args[[1]] else "analyses/picrust_custom_traits/liao_rerun/cazy_custom_predicted.tsv.gz"
output_stem <- if (length(args) >= 2) args[[2]] else "picrust_custom_traits_asv_family_tree"
axis_label <- if (grepl("all_digestive", output_stem)) {
  "Predicted digestive CAZymes (secreted + non-secreted) per ASV"
} else {
  "Predicted digestive CAZymes with signal peptide (per ASV)"
}

REF_WS <- "analyses/picrust_custom_traits/reference"
MIN_ASVS_PER_FAMILY <- 10

# --- Per-ASV predicted digestive CAZyme total (row sums of the prediction table) ---
pred <- read_tsv(prediction_path,
                 show_col_types = FALSE)
asv_totals <- pred %>%
  mutate(predicted_digestive_cazymes = rowSums(across(-sequence))) %>%
  select(ASV = sequence, predicted_digestive_cazymes)

cat(sprintf("ASVs with predictions: %d\n", nrow(asv_totals)))

# --- Each ASV's closest reference genome (from the reference workspace) ---
asv_tax <- read_tsv(file.path(REF_WS, "qc/taxonomy_sanity_check/ASV_taxonomy_comparison.tsv.gz"),
                    show_col_types = FALSE) %>%
  select(ASV, closest_reference_genome, NSTI)

# --- GTDB r226 taxonomy (same source as the genome-level figure) ---
bac120_taxonomy <- read_delim("analyses/bacteroides_pul/mag_pul_summary/bac120_taxonomy_r226.tsv",
                              col_names = FALSE, delim = "\t", show_col_types = FALSE) %>%
  rename(genome_id = X1, taxonomy = X2) %>%
  mutate(accession = str_remove(genome_id, "^(RS_|GB_)")) %>%
  separate(taxonomy,
           into = c("domain", "phylum", "class", "order", "family", "genus", "species"),
           sep = ";", fill = "right", remove = FALSE) %>%
  mutate(across(c(domain, phylum, class, order, family, genus, species), ~ sub("^[a-z]__", "", .)))

asv_data <- asv_totals %>%
  left_join(asv_tax, by = "ASV") %>%
  left_join(bac120_taxonomy %>% select(accession, phylum, family),
            by = c("closest_reference_genome" = "accession")) %>%
  filter(!is.na(family), family != "")

cat(sprintf("ASVs mapped to a GTDB family: %d / %d (%.1f%%)\n",
            nrow(asv_data), nrow(asv_totals), 100 * nrow(asv_data) / nrow(asv_totals)))

family_counts <- asv_data %>% count(family)
target_families <- family_counts %>% filter(n >= MIN_ASVS_PER_FAMILY) %>% pull(family)
asv_data <- asv_data %>% filter(family %in% target_families)

cat(sprintf("Families retained (>=%d ASVs): %d, covering %d ASVs\n",
            MIN_ASVS_PER_FAMILY, length(target_families), nrow(asv_data)))

# --- Representative-tip family tree from the GTDB bac120 tree ---
bac120_tree <- read.tree("analyses/bacteroides_pul/mag_pul_summary/bac120_r226.tree")

family_genomes_key <- bac120_taxonomy %>%
  filter(family %in% target_families & genome_id %in% bac120_tree$tip.label) %>%
  group_by(family) %>%
  slice_sample(n = 1) %>%
  ungroup()

cat(sprintf("Families with a representative tip in the bac120 tree: %d / %d\n",
            n_distinct(family_genomes_key$family), length(target_families)))

family_tree <- keep.tip(bac120_tree, family_genomes_key$genome_id)

family_tree_plot <- ggtree(family_tree) %<+% family_genomes_key +
  geom_tiplab(aes(label = family), size = 2.6, align = TRUE) +
  hexpand(0.45)  # room for the aligned tip labels

plot_data <- asv_data %>%
  left_join(family_genomes_key %>% select(family, genome_id), by = "family") %>%
  filter(!is.na(genome_id))

# --- Percentile plot (same helper as the genome-level figure) ---
make_percentile_plot <- function(summary_data, variable, tip_order, group_col = "phylum",
                                 genome_col = "genome_id", dot_color = "black",
                                 line_color = "gray50", show_group_label = TRUE) {
  var_sym <- rlang::ensym(variable)
  group_sym <- rlang::ensym(group_col)
  genome_sym <- rlang::ensym(genome_col)

  plot_df <- summary_data %>%
    filter(.data[[rlang::as_string(genome_sym)]] %in% tip_order) %>%
    mutate(y_plot = factor(.data[[rlang::as_string(genome_sym)]], levels = tip_order)) %>%
    group_by(y_plot, !!group_sym) %>%
    summarise(
      median = median(!!var_sym, na.rm = TRUE),
      p2.5 = quantile(!!var_sym, 0.025, na.rm = TRUE),
      p97.5 = quantile(!!var_sym, 0.975, na.rm = TRUE),
      .groups = "drop"
    )

  group_bounds <- plot_df %>%
    group_by(!!group_sym) %>%
    summarise(top = min(as.numeric(y_plot)), bottom = max(as.numeric(y_plot)), .groups = "drop")

  p <- ggplot(plot_df, aes(y = y_plot)) +
    geom_linerange(aes(xmin = p2.5, xmax = p97.5), linewidth = 1, color = line_color) +
    geom_point(aes(x = median), size = 1.8, color = dot_color) +
    labs(x = axis_label, y = NULL) +
    theme_minimal(base_size = 10) +
    theme(
      axis.text.y = element_blank(),
      axis.title.y = element_blank(),
      axis.text.x = element_text(color = "black"),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.75)
    )

  if (show_group_label) {
    p <- p + geom_text(
      data = group_bounds,
      aes(x = -Inf, y = top, label = !!group_sym),
      hjust = -0.1, vjust = 0.5, size = 2.6, fontface = "bold", inherit.aes = FALSE
    )
  }
  p
}

tip_order <- family_tree_plot$data %>%
  filter(isTip) %>%
  arrange(y) %>%
  pull(label)

asv_cazyme_iqr <- make_percentile_plot(plot_data, predicted_digestive_cazymes, tip_order,
                                       group_col = "phylum", genome_col = "genome_id",
                                       show_group_label = FALSE)

asv_cazyme_plot <- asv_cazyme_iqr %>% insert_left(family_tree_plot, width = 2.2)

dir.create("document/plots", showWarnings = FALSE, recursive = TRUE)
ggsave(file.path("document/plots", paste0(output_stem, ".pdf")), asv_cazyme_plot,
       width = 13, height = 14)
ggsave(file.path("document/plots", paste0(output_stem, ".png")), asv_cazyme_plot,
       width = 13, height = 14, dpi = 150)

cat(sprintf("Plot saved to document/plots/%s.pdf\n", output_stem))

# Quick numeric summary for the write-up
top_tbl <- plot_data %>%
  group_by(family) %>%
  summarise(n_asvs = n(), median_pred = median(predicted_digestive_cazymes), .groups = "drop") %>%
  arrange(desc(median_pred))
cat("\nTop 12 families by median predicted digestive CAZymes per ASV:\n")
print(as.data.frame(head(top_tbl, 12)))
cat("\nBottom 8:\n")
print(as.data.frame(tail(top_tbl, 8)))
