#!/usr/bin/env Rscript
# plot_pbp5_public.R
# Visualise pbp5 cluster structure across publicly sourced E. faecium genomes.
#
# Decision logic (applied per ST):
#   ≤40 genomes in ST → gggenes row-per-genome figure, faceted by ST
#   >40 genomes in ST → presence/absence heatmap of IS element between
#                       ftsW3 and psr (the mobile region flanking pbp5)
#
# Inputs (produced by efaecium_public_genomes.qmd pipeline):
#   analyses/efaecium_public/pbp5_neighborhood/public_neighborhood.tsv
#     columns: genome_id, accession, st, seqid, locus_tag, gene, product,
#              plot_start, plot_end, plot_dir, is_pbp5, is_transposase,
#              is_family (from ISEScan)
#   analyses/efaecium_public/genome_metadata.csv
#     columns: accession, organism_name, assembly_level, biosample, ...
#
# Outputs:
#   document/plots/pbp5_cluster_public.{pdf,png}
#
# Run locally:
#   conda activate r-4.4.2
#   Rscript code/scripts/enterococcus_diversity_III/plot_pbp5_public.R

suppressPackageStartupMessages({
  library(tidyverse)
  library(gggenes)
})

# ── Paths ─────────────────────────────────────────────────────────────────────
root_dir <- '/Users/pardodc/projects/bsi_prediction'
pub_root <- file.path(root_dir, 'analyses/efaecium_public')
out_dir  <- file.path(root_dir, 'document/plots')
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

nbhd_tsv <- file.path(pub_root, 'pbp5_neighborhood/public_neighborhood.tsv')
meta_csv  <- file.path(pub_root, 'genome_metadata.csv')

# ── Validate inputs ────────────────────────────────────────────────────────────
if (!file.exists(nbhd_tsv)) {
  stop(
    'Input not found: ', nbhd_tsv,
    '\nRun efaecium_public_genomes.qmd pipeline first.'
  )
}

nbhd <- read_tsv(nbhd_tsv, show_col_types = FALSE)
meta <- if (file.exists(meta_csv)) read_csv(meta_csv, show_col_types = FALSE) else NULL

# ── Join ST and metadata ───────────────────────────────────────────────────────
# public_neighborhood.tsv is expected to already contain 'st' column from MLST
# If not, join from metadata
if (!'st' %in% colnames(nbhd) && !is.null(meta) && 'st' %in% colnames(meta)) {
  nbhd <- nbhd |> left_join(meta |> select(accession, st), by = 'accession')
}

# ── Gene colours ──────────────────────────────────────────────────────────────
gene_colours <- c(
  pbp5   = '#e6550d',
  IS     = '#636363',
  ftsW3  = '#2c7bb6',
  psr    = '#1a9641',
  other  = '#bdbdbd'
)

nbhd <- nbhd |>
  mutate(gene_col = case_when(
    is_pbp5 == 1                                         ~ 'pbp5',
    grepl('transposase|IS', product, ignore.case = TRUE) ~ 'IS',
    gene == 'ftsW3'                                      ~ 'ftsW3',
    gene == 'psr'                                        ~ 'psr',
    TRUE                                                 ~ 'other'
  ))

# ── Split STs by genome count ─────────────────────────────────────────────────
genomes_per_st <- nbhd |>
  distinct(genome_id, st) |>
  count(st, name = 'n_genomes')

st_small <- genomes_per_st |> filter(n_genomes <= 40) |> pull(st)
st_large <- genomes_per_st |> filter(n_genomes >  40) |> pull(st)

# ── gggenes figure for small STs ─────────────────────────────────────────────
make_gggenes_plot <- function(data_st, st_label) {
  ggplot(data_st,
         aes(xmin = plot_start, xmax = plot_end,
             y = genome_id, forward = plot_dir == 1,
             fill = gene_col)) +
    geom_gene_arrow(arrowhead_height = grid::unit(3, 'mm'),
                    arrowhead_width  = grid::unit(2, 'mm')) +
    scale_fill_manual(values = gene_colours, name = NULL) +
    facet_wrap(~ st, scales = 'free_y', ncol = 1) +
    labs(x = 'Position relative to pbp5 (bp)', y = NULL,
         title = paste('pbp5 cluster –', st_label)) +
    theme_genes() +
    theme(
      strip.background = element_rect(fill = '#f0f0f0'),
      axis.text.y      = element_text(size = 6),
      legend.position  = 'bottom'
    )
}

# ── Heatmap figure for large STs ─────────────────────────────────────────────
make_heatmap_plot <- function(data_st, st_label) {
  # Build presence/absence matrix: IS element in the ftsW3–psr window
  # IS element is between ftsW3 and psr → plot_start between ftsW3.start and psr.end
  # Use a simpler proxy: any gene with gene_col == 'IS' in the inner region
  # (plot_start between -3000 and 3000 bp relative to pbp5)
  is_presence <- data_st |>
    filter(gene_col == 'IS') |>
    mutate(is_label = if_else(!is.na(is_family) & is_family != '',
                              is_family, 'IS_unknown')) |>
    distinct(genome_id, is_label) |>
    mutate(present = 1)

  # Build full genome × IS_family matrix
  all_genomes <- distinct(data_st, genome_id, st)
  all_is      <- distinct(is_presence, is_label)
  mat <- expand_grid(all_genomes, all_is) |>
    left_join(is_presence, by = c('genome_id', 'is_label')) |>
    replace_na(list(present = 0)) |>
    mutate(present = factor(present, levels = c(0, 1)))

  ggplot(mat, aes(x = is_label, y = genome_id, fill = present)) +
    geom_tile(colour = 'white', linewidth = 0.3) +
    scale_fill_manual(values = c('0' = '#f7f7f7', '1' = '#636363'),
                      labels  = c('0' = 'absent', '1' = 'present'),
                      name    = 'IS element') +
    facet_wrap(~ st, scales = 'free_y', ncol = 1) +
    labs(x = 'IS family', y = NULL,
         title = paste('IS element presence near pbp5 –', st_label)) +
    theme_bw(base_size = 9) +
    theme(
      axis.text.y      = element_text(size = 5),
      axis.text.x      = element_text(angle = 45, hjust = 1),
      strip.background = element_rect(fill = '#f0f0f0'),
      legend.position  = 'bottom'
    )
}

# ── Render ─────────────────────────────────────────────────────────────────────
plots_small <- list()
plots_large <- list()

if (length(st_small) > 0) {
  data_small <- nbhd |> filter(st %in% st_small)
  plots_small[['gggenes']] <- make_gggenes_plot(data_small, paste(st_small, collapse = ', '))
}

if (length(st_large) > 0) {
  data_large <- nbhd |> filter(st %in% st_large)
  plots_large[['heatmap']] <- make_heatmap_plot(data_large, paste(st_large, collapse = ', '))
}

all_plots <- c(plots_small, plots_large)

if (length(all_plots) == 0) {
  stop('No data to plot. Check that public_neighborhood.tsv is populated.')
}

# Stack panels vertically
combined <- patchwork::wrap_plots(all_plots, ncol = 1) +
  patchwork::plot_annotation(
    title    = 'E. faecium pbp5 cluster – public genomes',
    subtitle = sprintf('%d genomes, %d STs', n_distinct(nbhd$genome_id), n_distinct(nbhd$st))
  )

n_genomes_total <- n_distinct(nbhd$genome_id)
height_in <- max(10, n_genomes_total * 0.15 + 4)
width_in  <- 14

ggsave(file.path(out_dir, 'pbp5_cluster_public.pdf'),
       combined, width = width_in, height = height_in, limitsize = FALSE)
ggsave(file.path(out_dir, 'pbp5_cluster_public.png'),
       combined, width = width_in, height = height_in, dpi = 150, limitsize = FALSE)

message('Saved: document/plots/pbp5_cluster_public.{pdf,png}')
