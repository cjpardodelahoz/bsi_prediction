#!/usr/bin/env Rscript
# plot_pbp5_coverage.R
# Visualise long-read and short-read depth + SNP allele frequency + gene
# structure across the ±20 CDS pbp5 neighborhood for the 4 E. faecium patients.
#
# For each patient (1044E, 1044N, 1179C, 1179I), produces one multi-panel
# figure with panels stacked per assembler:
#   Panel A: HiFi long-read depth (geom_area)
#   Panel B: Illumina short-read depth (geom_area)
#   Panel C: SNP allele frequency lollipop (vcf-derived)
#   Panel D: gene structure strip (gggenes arrows)
#
# Inputs (HPC outputs rsynced locally):
#   analyses/enterococcus_diversity_III/neighborhood_references/neighborhood_coords.tsv
#   analyses/enterococcus_diversity_III/neighborhood_references/neighborhood_genes.tsv
#   analyses/enterococcus_diversity_III/long_read_mapping/{prefix}/{prefix}.depth.tsv.gz
#   analyses/enterococcus_diversity_III/long_read_mapping/{prefix}/{prefix}.variants.tsv.gz
#   analyses/enterococcus_diversity_III/short_read_mapping/{prefix}/{prefix}.depth.tsv.gz
#   analyses/enterococcus_diversity_III/short_read_mapping/{prefix}/{prefix}.variants.tsv.gz
#
# Outputs:
#   document/plots/{sample}_pbp5_coverage.{pdf,png}
#
# Run locally:
#   conda activate r-4.4.2
#   Rscript code/scripts/enterococcus_diversity_III/plot_pbp5_coverage.R

suppressPackageStartupMessages({
  library(tidyverse)
  library(gggenes)
  library(patchwork)
})

# ── Paths ─────────────────────────────────────────────────────────────────────
root_dir   <- '/Users/pardodc/projects/bsi_prediction'
ana_root   <- file.path(root_dir, 'analyses/enterococcus_diversity_III')
out_dir    <- file.path(root_dir, 'document/plots')
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

coords_tsv <- file.path(ana_root, 'neighborhood_references/neighborhood_coords.tsv')
genes_tsv  <- file.path(ana_root, 'neighborhood_references/neighborhood_genes.tsv')

# ── Load manifests ────────────────────────────────────────────────────────────
coords <- read_tsv(coords_tsv, show_col_types = FALSE)
genes  <- read_tsv(genes_tsv,  show_col_types = FALSE)

# Normalise gene coordinates relative to pbp5 start (for consistent x-axis)
# and flip if pbp5 is on the minus strand so pbp5 always points right
genes <- genes |>
  left_join(
    coords |> select(prefix, pbp5_start, pbp5_end, pbp5_strand),
    by = 'prefix'
  ) |>
  mutate(
    plot_start = if_else(pbp5_strand == 1,
                         start - pbp5_start,
                         pbp5_end - end),
    plot_end   = if_else(pbp5_strand == 1,
                         end   - pbp5_start,
                         pbp5_end - start),
    plot_dir   = if_else(pbp5_strand == 1, strand, -strand),
    gene_col   = case_when(
      is_pbp5 == 1  ~ 'pbp5',
      grepl('transposase|IS', product, ignore.case = TRUE) ~ 'IS',
      TRUE          ~ 'other'
    )
  )

gene_colours <- c(pbp5 = '#e6550d', IS = '#636363', other = '#9ecae1')

# ── Helper: load depth TSV.GZ and normalise to pbp5-relative coordinates ──────
load_depth <- function(prefix, read_type, coords_row) {
  dir_name <- if (read_type == 'long') 'long_read_mapping' else 'short_read_mapping'
  path <- file.path(ana_root, dir_name, prefix, paste0(prefix, '.depth.tsv.gz'))
  if (!file.exists(path)) return(NULL)

  d <- read_tsv(path, col_names = c('chrom', 'pos', 'depth'),
                col_types = 'cii', progress = FALSE)

  # pos is 1-based; convert to 0-based then to pbp5-relative
  d <- d |>
    mutate(pos0 = pos - 1) |>
    mutate(
      rel_pos = if (coords_row$pbp5_strand == 1)
                  pos0 - coords_row$pbp5_start
                else
                  coords_row$pbp5_end - pos0 - 1
    ) |>
    mutate(prefix = prefix, read_type = read_type)

  d
}

# ── Helper: load SNP table ──────────────────────────────────────────────────
load_snps <- function(prefix, read_type, coords_row) {
  dir_name <- if (read_type == 'long') 'long_read_mapping' else 'short_read_mapping'
  path <- file.path(ana_root, dir_name, prefix, paste0(prefix, '.variants.tsv.gz'))
  if (!file.exists(path)) return(NULL)

  snps <- read_tsv(path,
                   col_names = c('chrom', 'pos', 'ref', 'alt', 'qual', 'dp', 'af'),
                   col_types = 'ciccdid', progress = FALSE)

  snps <- snps |>
    mutate(pos0 = pos - 1) |>
    mutate(
      rel_pos = if (coords_row$pbp5_strand == 1)
                  pos0 - coords_row$pbp5_start
                else
                  coords_row$pbp5_end - pos0 - 1
    ) |>
    mutate(prefix = prefix, read_type = read_type)

  snps
}

# ── Build one patient figure ──────────────────────────────────────────────────
plot_patient <- function(sample_id) {
  prefixes_here <- coords |> filter(sample == sample_id) |> pull(prefix)

  panels <- list()

  for (pfx in prefixes_here) {
    cr <- coords |> filter(prefix == pfx)
    gn <- genes  |> filter(prefix == pfx)
    assembler <- sub(paste0(sample_id, '__'), '', pfx) |> sub('__.*', '', x = _)

    depth_lr <- load_depth(pfx, 'long',  cr)
    depth_sr <- load_depth(pfx, 'short', cr)
    snps_lr  <- load_snps(pfx,  'long',  cr)
    snps_sr  <- load_snps(pfx,  'short', cr)

    # Determine x-axis limits from neighborhood window
    x_min <- cr$nbhd_start - cr$pbp5_start
    x_max <- cr$nbhd_end   - cr$pbp5_start
    if (cr$pbp5_strand == -1) {
      x_min <- -(cr$nbhd_end   - cr$pbp5_end)
      x_max <- -(cr$nbhd_start - cr$pbp5_end)
    }

    # ── Panel A: long-read depth ─────────────────────────────────────────────
    if (!is.null(depth_lr)) {
      pa <- ggplot(depth_lr, aes(x = rel_pos, y = depth)) +
        geom_area(fill = '#2166ac', alpha = 0.7) +
        coord_cartesian(xlim = c(x_min, x_max)) +
        labs(x = NULL, y = 'HiFi depth', title = paste(sample_id, assembler, '– HiFi')) +
        theme_bw(base_size = 9) +
        theme(axis.text.x = element_blank())
    } else {
      pa <- ggplot() + labs(title = paste(sample_id, assembler, '– HiFi: missing')) + theme_void()
    }

    # ── Panel B: short-read depth ────────────────────────────────────────────
    if (!is.null(depth_sr)) {
      pb <- ggplot(depth_sr, aes(x = rel_pos, y = depth)) +
        geom_area(fill = '#4dac26', alpha = 0.7) +
        coord_cartesian(xlim = c(x_min, x_max)) +
        labs(x = NULL, y = 'Illumina depth') +
        theme_bw(base_size = 9) +
        theme(axis.text.x = element_blank())
    } else {
      pb <- ggplot() + labs(title = 'Illumina: missing') + theme_void()
    }

    # ── Panel C: SNP allele frequency (long-read) ────────────────────────────
    if (!is.null(snps_lr) && nrow(snps_lr) > 0) {
      pc <- ggplot(snps_lr, aes(x = rel_pos, y = af)) +
        geom_segment(aes(xend = rel_pos, yend = 0), colour = '#d95f02', linewidth = 0.5) +
        geom_point(colour = '#d95f02', size = 1.5) +
        coord_cartesian(xlim = c(x_min, x_max), ylim = c(0, 1)) +
        labs(x = NULL, y = 'HiFi AF') +
        theme_bw(base_size = 9) +
        theme(axis.text.x = element_blank())
    } else {
      pc <- ggplot() + annotate('text', x = 0, y = 0.5, label = 'No HiFi variants') +
        labs(x = NULL, y = 'HiFi AF') + theme_void()
    }

    # ── Panel D: gene structure ───────────────────────────────────────────────
    pd <- ggplot(gn, aes(xmin = plot_start, xmax = plot_end,
                          y = prefix, forward = plot_dir == 1,
                          fill = gene_col)) +
      geom_gene_arrow(arrowhead_height = grid::unit(3, 'mm'),
                      arrowhead_width  = grid::unit(2, 'mm')) +
      scale_fill_manual(values = gene_colours, guide = 'none') +
      coord_cartesian(xlim = c(x_min, x_max)) +
      labs(x = 'Position relative to pbp5 (bp)', y = NULL) +
      theme_genes() +
      theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

    panels[[pfx]] <- pa / pb / pc / pd +
      plot_layout(heights = c(2, 2, 1.5, 0.8))
  }

  if (length(panels) == 0) {
    message('No data for sample: ', sample_id)
    return(invisible(NULL))
  }

  combined <- wrap_plots(panels, ncol = 1) +
    plot_annotation(title = paste('E. faecium', sample_id, '– pbp5 neighborhood coverage'))

  combined
}

# ── Render all 4 patients ──────────────────────────────────────────────────────
SAMPLES <- c('1044E', '1044N', '1179C', '1179I')

for (s in SAMPLES) {
  message('Plotting: ', s)
  fig <- plot_patient(s)
  if (is.null(fig)) next

  n_pfx <- nrow(coords |> filter(sample == s))
  height_in <- n_pfx * 10  # 10 inches per prefix (4 panels each)
  width_in  <- 12

  ggsave(file.path(out_dir, paste0(s, '_pbp5_coverage.pdf')),
         fig, width = width_in, height = height_in, limitsize = FALSE)
  ggsave(file.path(out_dir, paste0(s, '_pbp5_coverage.png')),
         fig, width = width_in, height = height_in, dpi = 150, limitsize = FALSE)

  message('Saved: ', s, '_pbp5_coverage.{pdf,png}')
}

message('Done.')
