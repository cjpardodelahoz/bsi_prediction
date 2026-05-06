#!/usr/bin/env Rscript
#
# plot_pbp5_extra_contigs.R
# Compare pbp5 cluster structure between the circular chromosomes and the
# non-circular (extra) contigs containing pbp5 from the same patient sample.
#
# Produces one figure per patient (1044E, 1044N, 1179C, 1179I) with two
# horizontal groups:
#   Top group:    circular chromosomes for that sample (from
#                 analyses/enterococcus_diversity_III/pbp5_neighborhood/neighborhood.tsv)
#   Bottom group: non-circular extra contigs for that sample (from
#                 analyses/enterococcus_diversity_III/non_circular_pbp5/pbp5_neighborhood_extra.tsv)
# A horizontal divider separates the two groups.
#
# Run locally after rsyncing HPC outputs and running:
#   extract_pbp5_neighborhood.py      (circular chromosomes)
#   extract_pbp5_neighborhood_extra.py  (non-circular extra contigs)
#
# conda activate r-4.4.2
# Rscript code/scripts/enterococcus_diversity_III/plot_pbp5_extra_contigs.R
#
# Outputs:
#   document/plots/{sample}_pbp5_extra_comparison.{pdf,png}

suppressPackageStartupMessages({
    library(tidyverse)
    library(gggenes)
    library(patchwork)
})

# ── Paths ─────────────────────────────────────────────────────────────────────
root_dir  <- '/Users/pardodc/projects/bsi_prediction'
circ_tsv  <- file.path(root_dir,
                'analyses/enterococcus_diversity_III/pbp5_neighborhood/neighborhood.tsv')
extra_tsv <- file.path(root_dir,
                'analyses/enterococcus_diversity_III/non_circular_pbp5/pbp5_neighborhood_extra.tsv')
out_dir   <- file.path(root_dir, 'document/plots')
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ── Load data ─────────────────────────────────────────────────────────────────
circ  <- read_tsv(circ_tsv,  show_col_types = FALSE)
extra <- read_tsv(extra_tsv, show_col_types = FALSE)

# Harmonise columns: extra_tsv has contig_id and source columns not in circ_tsv
circ  <- circ  |> mutate(contig_id = genome_id,
                          source    = 'circular')
extra <- extra |> mutate(is_pbp5   = (rank == 0))   # convenience flag

# ── Gene classification and colours ──────────────────────────────────────────
classify_gene <- function(gene, product, is_transposase) {
    case_when(
        gene %in% c('pbp5', 'ponA2')                          ~ 'pbp5',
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

add_class <- function(df) {
    df |>
        mutate(
            gene_class = classify_gene(gene, product, is_transposase),
            gene_label = case_when(
                !is.na(is_family) & is_family != '' & is_transposase == 1
                    ~ paste0(gene, '\n(', is_family, ')'),
                TRUE ~ gene
            ),
            forward = plot_dir == 1
        )
}

circ  <- add_class(circ)
extra <- add_class(extra)

# ── Per-patient plots ─────────────────────────────────────────────────────────
patients <- c('1044E', '1044N', '1179C', '1179I')

for (pat in patients) {

    circ_pat  <- circ  |> filter(sample == pat)
    extra_pat <- extra |> filter(sample == pat)

    if (nrow(circ_pat) == 0) {
        message("No circular data for ", pat, " — skipping")
        next
    }
    if (nrow(extra_pat) == 0) {
        message("No extra contig data for ", pat,
                " — no non-circular pbp5 contigs found (or not yet processed)")
        next
    }

    # Build row labels for circular panel
    circ_meta <- circ_pat |>
        select(genome_id, assembler, st) |>
        distinct() |>
        mutate(
            label     = paste0('circular | ', assembler, ' | ', st),
            row_order = row_number()
        )

    # Build row labels for extra contig panel
    extra_meta <- extra_pat |>
        select(genome_id, assembler, contig_id, st) |>
        distinct() |>
        mutate(
            label     = paste0('extra | ', assembler, ' | ', contig_id),
            row_order = row_number()
        )

    circ_pat  <- circ_pat  |>
        left_join(circ_meta  |> select(genome_id, label, row_order), by = 'genome_id') |>
        mutate(molecule = fct_reorder(label, row_order))

    extra_pat <- extra_pat |>
        left_join(extra_meta |> select(genome_id, label, row_order), by = 'genome_id') |>
        mutate(molecule = fct_reorder(label, row_order))

    # Shared x limits (span the wider of the two panels)
    all_x <- c(circ_pat$plot_start, circ_pat$plot_end,
                extra_pat$plot_start, extra_pat$plot_end)
    x_lim <- range(all_x, na.rm = TRUE)

    make_panel <- function(df, title_str, show_legend = FALSE) {
        p <- ggplot(df,
                aes(xmin = plot_start, xmax = plot_end,
                    y = molecule,
                    fill = gene_class,
                    forward = forward)) +
            geom_gene_arrow(arrowhead_height = unit(3, 'mm'),
                            arrowhead_width  = unit(1.5, 'mm'),
                            arrow_body_height = unit(3, 'mm')) +
            geom_vline(xintercept = 0, linetype = 'dashed',
                       colour = '#E8735A', linewidth = 0.4, alpha = 0.5) +
            scale_fill_manual(values = gene_colors, name = NULL,
                               drop = FALSE) +
            coord_cartesian(xlim = x_lim) +
            scale_x_continuous(labels = function(x)
                paste0(ifelse(x >= 0, '+', ''), round(x/1000), ' kb')) +
            labs(x = 'Position relative to pbp5 start (kb)',
                 y = NULL, title = title_str) +
            theme_bw(base_size = 9) +
            theme(
                legend.position = if (show_legend) 'right' else 'none',
                panel.grid.major.y = element_blank(),
                plot.title = element_text(size = 9, face = 'bold')
            )
        p
    }

    p_circ  <- make_panel(circ_pat,  paste0(pat, ' — circular chromosomes'))
    p_extra <- make_panel(extra_pat, paste0(pat, ' — non-circular pbp5 contigs'),
                          show_legend = TRUE)

    # Stack with patchwork; proportional height by row count
    n_circ  <- n_distinct(circ_pat$molecule)
    n_extra <- n_distinct(extra_pat$molecule)
    combined <- p_circ / p_extra +
        plot_layout(heights = c(n_circ, n_extra))

    # ── Save ─────────────────────────────────────────────────────────────────
    out_base <- file.path(out_dir, paste0(pat, '_pbp5_extra_comparison'))
    plot_h <- max(8, 2.5 * (n_circ + n_extra))
    ggsave(paste0(out_base, '.pdf'), combined,
           width = 22, height = plot_h,
           units = 'cm', limitsize = FALSE)
    ggsave(paste0(out_base, '.png'), combined,
           width = 22, height = plot_h,
           units = 'cm', limitsize = FALSE, dpi = 150)
    message('Saved: ', pat, '_pbp5_extra_comparison.{pdf,png}')
}

message('Done.')
