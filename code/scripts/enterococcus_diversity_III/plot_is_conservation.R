#!/usr/bin/env Rscript
# plot_is_conservation.R
# Visualise positional IS element conservation across 51 public ST736 genomes.
#
# Input:  analyses/enterococcus_diversity_III/isescan_comparison/is_positional_conservation.tsv
#         (output of is_positional_conservation.sh)
# Output: document/plots/efaecium_is_conservation.{pdf,png}
#
# The analysis BLASTs 1 kb flanks from each of the 7 amplified EFM006_1 IS loci
# against all public ST736 genomes, then checks ISEScan for an IS element within
# 2 kb of each BLAST hit.  This script summarises those results and produces:
#   1. A presence/absence tile heatmap (locus × genome)
#   2. A bar chart of per-locus conservation rate (% of ST736 genomes with IS)

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(here)
})

# ── Read data ─────────────────────────────────────────────────────────────────
dat <- read_tsv(
  here("analyses", "enterococcus_diversity_III", "isescan_comparison",
       "is_positional_conservation.tsv"),
  col_types = cols(
    locus        = col_character(),
    flank        = col_character(),
    genome_acc   = col_character(),
    contig_id    = col_character(),
    blast_mid    = col_double(),
    is_nearby    = col_double(),
    is_family    = col_character(),
    is_dist_bp   = col_character()   # may be "." for missing
  )
)

# ── Summarise: for each (locus, genome), call IS present if EITHER flank hit
# ── AND is_nearby == 1.  Only count genomes where at least one flank BLAST-hit.
summary_df <- dat |>
  group_by(locus, genome_acc) |>
  summarise(
    n_flanks_hit  = n(),
    is_present    = as.integer(any(is_nearby == 1)),
    is_families   = paste(unique(is_family[is_nearby == 1 & is_family != "."]),
                          collapse = "/"),
    .groups = "drop"
  )

# ── Per-locus conservation rate ───────────────────────────────────────────────
N_GENOMES <- length(unique(summary_df$genome_acc))

conservation <- summary_df |>
  group_by(locus) |>
  summarise(
    n_with_is = sum(is_present),
    n_total   = n(),
    pct       = 100 * n_with_is / n_total,
    .groups = "drop"
  )

# Locus order (genomic)
locus_order <- c(
  "transposase_89kb",
  "IS1216_135kb",
  "IS66_1255kb",
  "IS116_1483kb",
  "IS30_1600kb",
  "transposase_1787kb",
  "IS4_1935kb"
)

locus_labels <- c(
  "transposase_89kb"    = "Transposase (89 kb)\nIS256",
  "IS1216_135kb"        = "IS1216 (135 kb)\nISL3",
  "IS66_1255kb"         = "IS66 (1,255 kb)\nIS66",
  "IS116_1483kb"        = "IS116/IS110 (1,483 kb)\nIS110",
  "IS30_1600kb"         = "IS30 island (1,600 kb)\nIS30",
  "transposase_1787kb"  = "Transposase (1,787 kb)\nIS256",
  "IS4_1935kb"          = "IS4 (1,935 kb)\nIS4"
)

conservation <- conservation |>
  mutate(
    locus_fct  = factor(locus, levels = locus_order),
    locus_lab  = locus_labels[locus],
    locus_lab  = factor(locus_lab, levels = locus_labels[locus_order])
  )

summary_df <- summary_df |>
  mutate(
    locus_fct = factor(locus, levels = locus_order),
    locus_lab = locus_labels[locus],
    locus_lab = factor(locus_lab, levels = locus_labels[locus_order])
  )

# ── Plot 1: tile heatmap ──────────────────────────────────────────────────────
# Sort genomes by total IS hits (most conserved genomes first)
genome_order <- summary_df |>
  group_by(genome_acc) |>
  summarise(tot = sum(is_present), .groups = "drop") |>
  arrange(desc(tot)) |>
  pull(genome_acc)

tile_df <- summary_df |>
  mutate(
    genome_fct = factor(genome_acc, levels = genome_order),
    is_label   = ifelse(is_present == 1, is_families, "absent")
  )

p_tile <- ggplot(tile_df, aes(x = genome_fct, y = locus_lab, fill = factor(is_present))) +
  geom_tile(colour = "white", linewidth = 0.4) +
  scale_fill_manual(
    values = c("0" = "#f0f0f0", "1" = "#2171b5"),
    labels = c("0" = "Absent / no BLAST hit", "1" = "IS present"),
    name   = NULL
  ) +
  scale_x_discrete(labels = NULL) +
  theme_minimal(base_size = 9) +
  theme(
    axis.text.x      = element_blank(),
    axis.ticks.x     = element_blank(),
    axis.text.y      = element_text(size = 8),
    panel.grid       = element_blank(),
    legend.position  = "top",
    plot.margin      = margin(4, 4, 2, 4, "mm")
  ) +
  labs(
    x     = paste0("Public ST736 genomes (n = ", N_GENOMES, ")"),
    y     = NULL,
    title = "Positional IS conservation across ST736 genomes"
  )

# ── Plot 2: conservation bar chart ───────────────────────────────────────────
p_bar <- ggplot(conservation, aes(x = locus_lab, y = pct, fill = pct)) +
  geom_col(width = 0.65) +
  geom_text(aes(label = sprintf("%d / %d", n_with_is, n_total)),
            hjust = -0.15, size = 2.8) +
  coord_flip(clip = "off") +
  scale_fill_gradient(low = "#c6dbef", high = "#08519c", guide = "none") +
  scale_y_continuous(limits = c(0, 115), breaks = seq(0, 100, 25),
                     labels = function(x) paste0(x, "%")) +
  theme_minimal(base_size = 9) +
  theme(
    axis.text.y  = element_text(size = 8),
    panel.grid.major.y = element_blank(),
    plot.margin  = margin(4, 12, 2, 4, "mm")
  ) +
  labs(x = NULL, y = "% of ST736 genomes with IS at this locus",
       title = "Conservation rate per locus")

# ── Assemble ──────────────────────────────────────────────────────────────────
fig <- p_tile / p_bar + plot_layout(heights = c(2, 1.3)) +
  plot_annotation(
    subtitle = "IS presence determined by: ≥90% identity BLAST hit of flanking sequence + ISEScan annotation within 2 kb",
    theme    = theme(plot.subtitle = element_text(size = 7.5, colour = "grey40"))
  )

# ── Save ──────────────────────────────────────────────────────────────────────
out_dir <- here("document", "plots")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(out_dir, "efaecium_is_conservation.pdf"),
       fig, width = 10, height = 8, device = cairo_pdf)
ggsave(file.path(out_dir, "efaecium_is_conservation.png"),
       fig, width = 10, height = 8, dpi = 200)
message("Saved: efaecium_is_conservation.pdf / .png")

# ── Print summary table ───────────────────────────────────────────────────────
cat("\n=== Conservation summary ===\n")
conservation |>
  select(locus, n_with_is, n_total, pct) |>
  mutate(pct = round(pct, 1)) |>
  print(n = Inf)
