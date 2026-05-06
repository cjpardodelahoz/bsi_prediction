#!/usr/bin/env Rscript
#
# plot_pbp5_public.R
# Visualize pbp5 ±5 gene neighborhood across the 1,910 public E. faecium
# genomes, restricted to STs shared with patient circular chromosomes:
#   ST18 (n=73), ST736 (n=52), ST789 (n=4)
# ST17 excluded (DO reference only; no patient circular genome with ST17).
# 1044E (novel ST) has no match in the public library.
#
# Patient circular genomes for each ST are shown as labelled reference rows
# at the top of each panel on a highlighted background.
#
# Layout: one panel per ST, stacked with patchwork.
# A summary bar chart of IS family frequencies follows.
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
  library(cowplot)
})

# ── Paths ─────────────────────────────────────────────────────────────────────
root_dir     <- '/Users/pardodc/projects/bsi_prediction'
pub_tsv      <- file.path(root_dir, 'analyses/efaecium_public/pbp5_neighborhood/neighborhood.tsv')
patient_tsv  <- file.path(root_dir, 'analyses/enterococcus_diversity_III/pbp5_neighborhood/neighborhood.tsv')
out_dir      <- file.path(root_dir, 'document/plots')
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ── ST17 excluded; 1044E is novel (no public match) ──────────────────────────
TARGET_STS <- c('ST18', 'ST736', 'ST789')

# ── Load public ───────────────────────────────────────────────────────────────
pub <- read_tsv(pub_tsv, show_col_types = FALSE) |>
  filter(st %in% TARGET_STS) |>
  mutate(
    source       = 'public',
    short_label  = ''
  )

# ── Load patient circular ─────────────────────────────────────────────────────
# Drop DO_reference (ST17) and 1044E (novel, no public match)
patient_raw <- read_tsv(patient_tsv, show_col_types = FALSE) |>
  filter(st %in% TARGET_STS)

patient <- patient_raw |>
  mutate(
    source      = 'patient',
    short_label = paste0(sample, ' (', sub('_meta$', '', assembler), ')')
  ) |>
  select(genome_id, st, rank, gene, product, is_transposase, is_family,
         is_complete, is_cluster, genomic_start, genomic_end, strand,
         plot_start, plot_end, plot_dir, length_aa, source, short_label)

pub_sel <- pub |>
  select(genome_id, st, rank, gene, product, is_transposase, is_family,
         is_complete, is_cluster, genomic_start, genomic_end, strand,
         plot_start, plot_end, plot_dir, length_aa, source, short_label)

nbhd <- bind_rows(patient, pub_sel) |>
  mutate(st = factor(st, levels = TARGET_STS))

message(sprintf('Public genomes in target STs: %d', n_distinct(pub_sel$genome_id)))
message(sprintf('Patient genomes in target STs: %d', n_distinct(patient$genome_id)))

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
is_flanked_ids <- nbhd |>
  filter(rank %in% c(-1, 1), is_transposase == 1) |>
  distinct(genome_id)

nbhd <- nbhd |>
  mutate(
    is_flanked = genome_id %in% is_flanked_ids$genome_id,
    gene_class = classify_gene(gene, product, is_transposase),
    gene_label = ifelse(is_family != '' & is_transposase == 1, is_family, ''),
    forward    = plot_dir == 1
  )

# Patient genome short labels map (genome_id -> short_label)
patient_labels <- patient |>
  filter(rank == 0) |>
  distinct(genome_id, short_label) |>
  deframe()

# ── Build one gggenes panel per ST ────────────────────────────────────────────
make_st_panel <- function(st_name, data, max_rows = 60) {
  d <- data |> filter(st == st_name)

  pat_ids <- d |> filter(source == 'patient', rank == 0) |> pull(genome_id)
  pub_genome_order <- d |>
    filter(source == 'public', rank == 0) |>
    arrange(desc(is_flanked), genome_id) |>
    mutate(row_order = row_number())

  n_total <- nrow(pub_genome_order)
  n_patient <- length(pat_ids)

  # Cap public rows (patient rows always shown)
  if (n_total > max_rows) {
    kept_pub <- c(
      pub_genome_order |> filter(is_flanked) |> pull(genome_id),
      pub_genome_order |> filter(!is_flanked) |>
        slice_sample(n = max(0, max_rows - sum(pub_genome_order$is_flanked))) |>
        pull(genome_id)
    )
    pub_genome_order <- pub_genome_order |>
      filter(genome_id %in% kept_pub) |>
      mutate(row_order = row_number())
    subtitle_extra <- sprintf(' (showing %d / %d public; IS-flanked prioritized)', nrow(pub_genome_order), n_total)
  } else {
    subtitle_extra <- sprintf(' (%d public genomes)', n_total)
  }

  # Patient rows come first (highest row_order numbers so they appear at top)
  n_pub_shown <- nrow(pub_genome_order)
  pat_order <- tibble(
    genome_id = pat_ids,
    row_order = (n_pub_shown + seq_along(pat_ids))
  )
  genome_order <- bind_rows(pub_genome_order |> select(genome_id, row_order), pat_order)

  d <- d |>
    filter(genome_id %in% genome_order$genome_id) |>
    left_join(genome_order, by = 'genome_id') |>
    mutate(molecule = fct_reorder(genome_id, row_order))

  # Y-axis labels: patient rows labelled, public hidden
  y_labels <- setNames(
    ifelse(levels(d$molecule) %in% names(patient_labels),
           patient_labels[levels(d$molecule)],
           ''),
    levels(d$molecule)
  )

  # Compute y-positions of patient rows for shading (after factor ordering)
  pat_y_levels <- levels(d$molecule)[levels(d$molecule) %in% pat_ids]
  pat_y_pos    <- which(levels(d$molecule) %in% pat_ids)

  p <- ggplot(d, aes(xmin = plot_start, xmax = plot_end,
                     y = molecule, fill = gene_class,
                     forward = forward, label = gene_label))

  # Highlight patient rows
  if (length(pat_y_pos) > 0) {
    p <- p + annotate('rect',
      xmin = -Inf, xmax = Inf,
      ymin = pat_y_pos - 0.5, ymax = pat_y_pos + 0.5,
      fill = '#FFF3E0', alpha = 0.8)
  }

  p +
    geom_gene_arrow(
      arrowhead_height  = unit(2.5, 'mm'),
      arrowhead_width   = unit(1.2, 'mm'),
      arrow_body_height = unit(2, 'mm'),
      color = 'white', linewidth = 0.2
    ) +
    geom_gene_label(align = 'centre', size = 1.8, color = 'white') +
    geom_vline(xintercept = 0, linetype = 'dashed',
               color = '#E8735A', linewidth = 0.4, alpha = 0.6) +
    scale_fill_manual(values = gene_colors, name = 'Gene function', drop = FALSE) +
    scale_y_discrete(labels = y_labels) +
    scale_x_continuous(
      labels = function(x) paste0(ifelse(x >= 0, '+', ''), round(x / 1000), ' kb')
    ) +
    labs(
      title    = bquote(italic('pbp5') ~ 'neighborhood -' ~ .(st_name) ~ .(subtitle_extra)),
      subtitle = if (n_patient > 0) paste0('Patient genomes (highlighted): ',
        paste(unique(patient_labels[pat_ids]), collapse = ', ')) else NULL,
      x = NULL, y = NULL
    ) +
    theme_genes() +
    theme(
      axis.text.y        = element_text(size = 7, hjust = 1),
      axis.ticks.y       = element_blank(),
      legend.position    = 'none',
      plot.title         = element_text(size = 9, face = 'bold'),
      plot.subtitle      = element_text(size = 7, color = '#B04000'),
      panel.grid.major.y = element_line(color = 'grey93', linewidth = 0.2)
    )
}

panels <- map(TARGET_STS, make_st_panel, data = nbhd)
names(panels) <- TARGET_STS

# ── IS summary bar chart (public genomes only) ────────────────────────────────
is_summary <- pub_sel |>
  filter(is_transposase == 1, !is.na(is_family), is_family != '') |>
  distinct(genome_id, st, rank, is_family) |>
  mutate(position = case_when(
    rank == 0      ~ 'within pbp5',
    abs(rank) == 1 ~ 'rank +/-1',
    abs(rank) <= 3 ~ 'rank +/-2-3',
    TRUE           ~ 'rank +/-4-5'
  )) |>
  count(st, is_family, position, sort = TRUE)

p_summary <- ggplot(is_summary,
    aes(x = fct_reorder(is_family, n, .fun = sum), y = n, fill = position)) +
  geom_col() +
  facet_wrap(~ st, scales = 'free_x', nrow = 1) +
  scale_fill_manual(
    values = c('rank +/-1' = '#4A4A4A', 'rank +/-2-3' = '#888888',
               'rank +/-4-5' = '#C0C0C0', 'within pbp5' = '#E8735A'),
    name = 'Distance from pbp5'
  ) +
  labs(
    title = 'IS elements in pbp5 neighborhood by ST (public genomes)',
    x = 'IS family', y = 'Count (genome x IS element)'
  ) +
  theme_bw(base_size = 9) +
  theme(
    axis.text.x     = element_text(angle = 45, hjust = 1),
    strip.text      = element_text(face = 'bold'),
    legend.position = 'bottom'
  )

# ── Combine and save ──────────────────────────────────────────────────────────
# Heights proportional to genome count per ST (patient rows included)
st_counts <- nbhd |>
  filter(rank == 0) |>
  count(st) |>
  mutate(st = factor(st, levels = TARGET_STS)) |>
  arrange(st)
panel_heights <- st_counts$n / max(st_counts$n)

combined <- wrap_plots(panels, ncol = 1, heights = panel_heights) &
  theme(legend.position = 'none')

# Add shared legend from one panel (regenerated with legend)
legend_panel <- panels[[1]] + theme(legend.position = 'right')
legend_obj   <- get_legend(legend_panel)

final_plot <- combined + inset_element(legend_obj, 0.85, 0.4, 1, 0.9)

plot_h <- max(20, 0.20 * n_distinct(nbhd$genome_id))

ggsave(file.path(out_dir, 'pbp5_public_ST_panels.pdf'), final_plot,
       width = 26, height = plot_h, units = 'cm', limitsize = FALSE)
ggsave(file.path(out_dir, 'pbp5_public_ST_panels.png'), final_plot,
       width = 26, height = plot_h, units = 'cm', limitsize = FALSE, dpi = 150)
message('Saved: pbp5_public_ST_panels.{pdf,png}')

ggsave(file.path(out_dir, 'pbp5_public_is_summary.pdf'), p_summary,
       width = 16, height = 10, units = 'cm', limitsize = FALSE)
ggsave(file.path(out_dir, 'pbp5_public_is_summary.png'), p_summary,
       width = 16, height = 10, units = 'cm', limitsize = FALSE, dpi = 150)
message('Saved: pbp5_public_is_summary.{pdf,png}')
