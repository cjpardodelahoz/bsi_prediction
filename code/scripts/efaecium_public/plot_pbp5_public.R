#!/usr/bin/env Rscript
#
# plot_pbp5_public.R
# Visualize pbp5 ±5 gene neighborhood across the 1,910 public E. faecium
# genomes, restricted to STs shared with our patient circular chromosomes:
#   ST17 (n=101), ST18 (n=73), ST736 (n=52), ST789 (n=4)
#
# Layout: one panel per ST, each showing all genomes as gggenes rows sorted
# by IS element presence (IS-flanked on top).  Panels stacked with patchwork.
# A summary bar chart of IS family frequencies is appended at the bottom.
#
# Color scheme mirrors plot_pbp5_neighborhood.R for cross-plot consistency.
#
# Run:
#   conda activate r-4.4.2
#   Rscript code/scripts/efaecium_public/plot_pbp5_public.R
#
# Outputs:
#   document/plots/pbp5_public_ST_panels.pdf
#   document/plots/pbp5_public_ST_panels.png
#   document/plots/pbp5_public_is_summary.pdf
#   document/plots/pbp5_public_is_summary.png

suppressPackageStartupMessages({
  library(tidyverse)
  library(gggenes)
  library(patchwork)
})

# ── Paths ─────────────────────────────────────────────────────────────────────
root_dir <- '/Users/pardodc/projects/bsi_prediction'
nbhd_tsv <- file.path(root_dir, 'analyses/efaecium_public/pbp5_neighborhood/neighborhood.tsv')
out_dir  <- file.path(root_dir, 'document/plots')
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ── Load ──────────────────────────────────────────────────────────────────────
nbhd <- read_tsv(nbhd_tsv, show_col_types = FALSE)

# ── Focus on patient-matched STs ──────────────────────────────────────────────
TARGET_STS <- c('ST17', 'ST18', 'ST736', 'ST789')

nbhd <- nbhd |>
  filter(st %in% TARGET_STS) |>
  mutate(st = factor(st, levels = TARGET_STS))

message(sprintf('Genomes in target STs: %d', n_distinct(nbhd$genome_id)))

# ── Gene classification ────────────────────────────────────────────────────────
classify_gene <- function(gene, product, is_transposase) {
  case_when(
    gene %in% c('pbp5', 'ponA2')                           ~ 'pbp5',
    gene == 'psr'                                          ~ 'psr',
    gene == 'ftsW3'                                        ~ 'ftsW3',
    is_transposase == 1                                    ~ 'IS / transposase',
    product == 'hypothetical protein' | gene == ''         ~ 'hypothetical protein',
    TRUE                                                   ~ 'other CDS'
  )
}

gene_colors <- c(
  'pbp5'                 = '#E8735A',
  'psr'                  = '#E88A3A',
  'ftsW3'                = '#6488C0',
  'IS / transposase'     = '#4A4A4A',
  'other CDS'            = '#2E8B8B',
  'hypothetical protein' = '#C8C8C8'
)

# Mark genomes that have an IS directly flanking pbp5 (rank ±1)
is_flanked <- nbhd |>
  filter(rank %in% c(-1, 1), is_transposase == 1) |>
  distinct(genome_id) |>
  mutate(is_flanked = TRUE)

nbhd <- nbhd |>
  left_join(is_flanked, by = 'genome_id') |>
  replace_na(list(is_flanked = FALSE)) |>
  mutate(
    gene_class = classify_gene(gene, product, is_transposase),
    gene_label = case_when(
      is_family != '' & is_transposase == 1 ~ is_family,
      TRUE                                  ~ ''
    ),
    forward = plot_dir == 1
  )

# ── Build one gggenes panel per ST ────────────────────────────────────────────
make_st_panel <- function(st_name, data, max_rows = 60) {
  d <- data |> filter(st == st_name)

  # Sort: IS-flanked first, then by genome_id for reproducibility
  genome_order <- d |>
    filter(rank == 0) |>
    arrange(desc(is_flanked), genome_id) |>
    mutate(row_order = row_number()) |>
    select(genome_id, row_order)

  n_total <- nrow(genome_order)

  # Cap rows for readability; if > max_rows, sample to keep IS-flanked + random
  if (n_total > max_rows) {
    kept_ids <- c(
      genome_order |> filter(genome_id %in% is_flanked$genome_id) |> pull(genome_id),
      genome_order |> filter(!genome_id %in% is_flanked$genome_id) |>
        slice_sample(n = max(0, max_rows - n_distinct(is_flanked$genome_id))) |>
        pull(genome_id)
    )
    d <- d |> filter(genome_id %in% kept_ids)
    genome_order <- genome_order |> filter(genome_id %in% kept_ids) |>
      mutate(row_order = row_number())
    subtitle_extra <- sprintf(' (showing %d / %d genomes; IS-flanked prioritized)', nrow(genome_order), n_total)
  } else {
    subtitle_extra <- sprintf(' (n = %d genomes)', n_total)
  }

  d <- d |>
    left_join(genome_order, by = 'genome_id') |>
    mutate(molecule = fct_reorder(genome_id, row_order))

  ggplot(d, aes(xmin = plot_start, xmax = plot_end,
                y = molecule, fill = gene_class,
                forward = forward, label = gene_label)) +
    geom_gene_arrow(
      arrowhead_height  = unit(2.5, 'mm'),
      arrowhead_width   = unit(1.2, 'mm'),
      arrow_body_height = unit(2, 'mm'),
      color = 'white', linewidth = 0.2
    ) +
    geom_gene_label(align = 'centre', size = 1.8, color = 'white') +
    geom_vline(xintercept = 0, linetype = 'dashed',
               color = '#E8735A', linewidth = 0.4, alpha = 0.6) +
    scale_fill_manual(values = gene_colors, name = 'Gene function',
                      drop = FALSE) +
    scale_x_continuous(
      labels = function(x) paste0(ifelse(x >= 0, '+', ''), round(x / 1000), ' kb')
    ) +
    labs(
      title = bquote(italic('pbp5') ~ 'neighborhood —' ~ .(st_name) ~ .(subtitle_extra)),
      x = NULL, y = NULL
    ) +
    theme_genes() +
    theme(
      axis.text.y     = element_blank(),
      axis.ticks.y    = element_blank(),
      legend.position = 'none',
      plot.title      = element_text(size = 9, face = 'bold'),
      panel.grid.major.y = element_line(color = 'grey93', linewidth = 0.2)
    )
}

panels <- map(TARGET_STS, make_st_panel, data = nbhd)
names(panels) <- TARGET_STS

# ── IS summary bar chart ───────────────────────────────────────────────────────
is_summary <- nbhd |>
  filter(is_transposase == 1, is_family != '') |>
  distinct(genome_id, st, rank, is_family) |>
  mutate(position = case_when(
    rank == 0  ~ 'within pbp5',
    abs(rank) == 1 ~ 'rank ±1',
    abs(rank) <= 3 ~ 'rank ±2–3',
    TRUE           ~ 'rank ±4–5'
  )) |>
  count(st, is_family, position, sort = TRUE)

p_summary <- ggplot(is_summary,
    aes(x = fct_reorder(is_family, n, .fun = sum), y = n,
        fill = position)) +
  geom_col() +
  facet_wrap(~ st, scales = 'free_x', nrow = 1) +
  scale_fill_manual(
    values = c('rank ±1' = '#4A4A4A', 'rank ±2–3' = '#888888',
               'rank ±4–5' = '#C0C0C0', 'within pbp5' = '#E8735A'),
    name = 'Distance from pbp5'
  ) +
  labs(
    title = 'IS elements in pbp5 neighborhood by ST',
    x = 'IS family', y = 'Count (genome × IS element)'
  ) +
  theme_bw(base_size = 9) +
  theme(
    axis.text.x    = element_text(angle = 45, hjust = 1),
    strip.text     = element_text(face = 'bold'),
    legend.position = 'bottom'
  )

# ── Combine and save ──────────────────────────────────────────────────────────
# Heights proportional to genome count in each ST
st_counts <- nbhd |> filter(rank == 0) |> count(st) |>
  mutate(st = factor(st, levels = TARGET_STS)) |> arrange(st)
panel_heights <- st_counts$n / max(st_counts$n)

combined <- wrap_plots(panels, ncol = 1, heights = panel_heights) &
  theme(legend.position = 'none')

# Add shared legend from one panel (regenerated with legend)
legend_panel <- panels[[1]] + theme(legend.position = 'right')
legend_obj   <- cowplot::get_legend(legend_panel)

final_plot <- combined + inset_element(legend_obj, 0.85, 0.4, 1, 0.9)

plot_h <- max(20, 0.18 * n_distinct(nbhd$genome_id))

ggsave(file.path(out_dir, 'pbp5_public_ST_panels.pdf'), final_plot,
       width = 24, height = plot_h, units = 'cm', limitsize = FALSE)
ggsave(file.path(out_dir, 'pbp5_public_ST_panels.png'), final_plot,
       width = 24, height = plot_h, units = 'cm', limitsize = FALSE, dpi = 150)
message('Saved: pbp5_public_ST_panels.{pdf,png}')

ggsave(file.path(out_dir, 'pbp5_public_is_summary.pdf'), p_summary,
       width = 18, height = 10, units = 'cm', limitsize = FALSE)
ggsave(file.path(out_dir, 'pbp5_public_is_summary.png'), p_summary,
       width = 18, height = 10, units = 'cm', limitsize = FALSE, dpi = 150)
message('Saved: pbp5_public_is_summary.{pdf,png}')
