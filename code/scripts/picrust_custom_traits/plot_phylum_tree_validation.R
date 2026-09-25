#!/usr/bin/env Rscript
# Validation plot: distribution of digestive-CAZyme(+signal peptide) counts
# per genome across bacterial phyla in the PICRUSt2 custom trait table,
# in the same tree + percentile-plot style as bacteroides_pul.qmd.

suppressPackageStartupMessages({
  library(tidyverse)
  library(ape)
  library(treeio)
  library(ggtree)
  library(aplot)
})

args <- commandArgs(trailingOnly = TRUE)
trait_table_path <- if (length(args) >= 1) args[[1]] else "analyses/picrust_custom_traits/custom_trait_table.tsv"
output_stem <- if (length(args) >= 2) args[[2]] else "picrust_custom_traits_phylum_tree"

# --- Load the custom trait table and compute per-genome totals ---
trait_table <- read_tsv(trait_table_path, show_col_types = FALSE)
genome_totals <- trait_table %>%
  mutate(total_digestive_cazymes = rowSums(across(-assembly))) %>%
  select(genome = assembly, total_digestive_cazymes)

cat(sprintf("Genomes in trait table: %d\n", nrow(genome_totals)))

# --- Load GTDB r226 taxonomy (already downloaded for bacteroides_pul.qmd) ---
bac120_taxonomy <- read_delim("analyses/bacteroides_pul/mag_pul_summary/bac120_taxonomy_r226.tsv",
                               col_names = FALSE, delim = "\t", show_col_types = FALSE) %>%
  rename(genome_id = X1, taxonomy = X2) %>%
  mutate(accession = str_remove(genome_id, "^(RS_|GB_)")) %>%
  separate(taxonomy,
           into = c("domain", "phylum", "class", "order", "family", "genus", "species"),
           sep = ";", fill = "right", remove = FALSE) %>%
  mutate(across(c(domain, phylum, class, order, family, genus, species), ~ sub("^[a-z]__", "", .)))

# --- Join taxonomy onto our genome totals ---
genome_data <- genome_totals %>%
  left_join(bac120_taxonomy %>% select(accession, phylum), by = c("genome" = "accession"))

cat(sprintf("Genomes with GTDB r226 phylum match: %d / %d (%.1f%%)\n",
            sum(!is.na(genome_data$phylum)), nrow(genome_data),
            100 * mean(!is.na(genome_data$phylum))))

genome_data <- filter(genome_data, !is.na(phylum))

# --- Restrict to phyla with >=5 genomes (stable percentile estimates) ---
phylum_counts <- genome_data %>% count(phylum)
target_phyla <- phylum_counts %>% filter(n >= 5) %>% pull(phylum)
genome_data <- genome_data %>% filter(phylum %in% target_phyla)

cat(sprintf("Phyla retained (>=5 genomes): %d, covering %d genomes\n",
            length(target_phyla), nrow(genome_data)))

# --- Build a representative-tip phylum tree from the existing bac120 tree ---
bac120_tree <- read.tree("analyses/bacteroides_pul/mag_pul_summary/bac120_r226.tree")

phylum_genomes_key <- bac120_taxonomy %>%
  filter(phylum %in% target_phyla & genome_id %in% bac120_tree$tip.label) %>%
  group_by(phylum) %>%
  slice_sample(n = 1) %>%
  ungroup()

cat(sprintf("Phyla with a representative tip in the bac120 tree: %d / %d\n",
            n_distinct(phylum_genomes_key$phylum), length(target_phyla)))

phylum_genomes <- phylum_genomes_key %>% pull(genome_id)
phylum_tree <- keep.tip(bac120_tree, phylum_genomes)

phylum_tree_plot <- ggtree(phylum_tree) %<+% phylum_genomes_key +
  geom_tiplab(aes(label = phylum), size = 3, align = TRUE)

plot_data <- genome_data %>%
  left_join(phylum_genomes_key %>% select(phylum, genome_id), by = "phylum") %>%
  filter(!is.na(genome_id)) %>%
  mutate(domain = "Bacteria")

# --- Percentile plot function (verbatim from bacteroides_pul.qmd) ---
make_percentile_plot <- function(summary_data, variable, tip_order, phylum_col = "phylum", genome_col = "genome", dot_color = "black", line_color = "gray50", show_group_label = TRUE) {
  var_sym <- rlang::ensym(variable)
  phylum_sym <- rlang::ensym(phylum_col)
  genome_sym <- rlang::ensym(genome_col)

  plot_df <- summary_data %>%
    filter(.data[[rlang::as_string(genome_sym)]] %in% tip_order) %>%
    mutate(y_plot = factor(.data[[rlang::as_string(genome_sym)]], levels = tip_order)) %>%
    group_by(y_plot, !!phylum_sym) %>%
    summarise(
      median = median(!!var_sym, na.rm = TRUE),
      p2.5 = quantile(!!var_sym, 0.025, na.rm = TRUE),
      p97.5 = quantile(!!var_sym, 0.975, na.rm = TRUE),
      .groups = "drop"
    )

  phylum_bounds <- plot_df %>%
    group_by(!!phylum_sym) %>%
    summarise(
      top = min(as.numeric(y_plot)),
      bottom = max(as.numeric(y_plot)),
      label_genome = y_plot[which.min(as.numeric(y_plot))],
      .groups = "drop"
    )

  p <- ggplot(plot_df, aes(y = y_plot)) +
    geom_linerange(aes(xmin = p2.5, xmax = p97.5), size = 1, color = line_color) +
    geom_point(aes(x = median), size = 2, color = dot_color) +
    labs(x = rlang::as_label(var_sym), y = NULL) +
    theme_minimal(base_size = 10) +
    theme(
      axis.text.y = element_blank(),
      axis.title.y = element_blank(),
      axis.text.x = element_text(color = "black"),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.75)
    )

  if (nrow(phylum_bounds) > 1) {
    for (i in seq_len(nrow(phylum_bounds) - 1)) {
      p <- p + geom_hline(yintercept = phylum_bounds$bottom[i] + 0.5, linetype = "dotted", color = "gray40")
    }
  }

  if (show_group_label) {
    p <- p + geom_text(
      data = phylum_bounds,
      aes(x = -Inf, y = top, label = !!phylum_sym),
      hjust = -0.1, vjust = 0.5, size = 3, fontface = "bold", inherit.aes = FALSE
    )
  }

  return(p)
}

tree_data <- phylum_tree_plot$data
tip_order <- tree_data %>%
  filter(isTip) %>%
  arrange(y) %>%
  pull(label)

cazyme_signalp_iqr <- make_percentile_plot(plot_data, total_digestive_cazymes, tip_order,
                                            phylum_col = "domain", genome_col = "genome_id",
                                            show_group_label = FALSE)

cazyme_signalp_iqr_plot <- cazyme_signalp_iqr %>% insert_left(phylum_tree_plot, width = 5)

dir.create("document/plots", showWarnings = FALSE, recursive = TRUE)
ggsave(file.path("document/plots", paste0(output_stem, ".pdf")), cazyme_signalp_iqr_plot,
       width = 20, height = 13)
ggsave(file.path("document/plots", paste0(output_stem, ".png")), cazyme_signalp_iqr_plot,
       width = 20, height = 13, dpi = 150)

cat(sprintf("Plot saved to document/plots/%s.pdf\n", output_stem))
