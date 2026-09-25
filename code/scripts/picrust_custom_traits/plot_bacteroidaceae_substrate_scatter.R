#!/usr/bin/env Rscript
# Scatter plot: raw-Wilcoxon enrichment effect size vs. typical enzyme copy
# number, for substrates significantly Bacteroidaceae-enriched (Step 10).

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggrepel)
})

ENRICH <- "analyses/picrust_custom_traits/level3_metabolic_contrast/fig1e_level3_bacteroidaceae_vs_other_enrichment.csv"
OUT    <- "document/plots/picrust_custom_traits_bacteroidaceae_substrate_scatter"

enrichment <- read_csv(ENRICH, show_col_types = FALSE)

plot_data <- enrichment %>%
  filter(level == "dbcan_substrate", enrichment_direction == "Bacteroidaceae_enriched")

cat(sprintf("Bacteroidaceae-enriched substrates plotted: %d\n", nrow(plot_data)))

p <- ggplot(plot_data, aes(x = log2_mean_ratio, y = median_source)) +
  geom_point(size = 2.5, color = "#3b6fa0") +
  geom_text_repel(aes(label = id), size = 3.2, max.overlaps = Inf, seed = 1) +
  labs(x = "log2 mean-ratio, Bacteroidaceae vs. other (raw Wilcoxon test)",
       y = "Median predicted enzyme copies per Bacteroidaceae ASV",
       title = "Substrates significantly enriched in Bacteroidaceae (raw Wilcoxon, q<0.10)") +
  theme_bw(base_size = 12)

dir.create("document/plots", showWarnings = FALSE, recursive = TRUE)
ggsave(paste0(OUT, ".pdf"), p, width = 8, height = 6)
ggsave(paste0(OUT, ".png"), p, width = 8, height = 6, dpi = 150)

cat(sprintf("Plot saved to %s.pdf / .png\n", OUT))
