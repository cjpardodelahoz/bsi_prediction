#!/usr/bin/env Rscript
#
# plot_pbp5_isolates.R
# Visualize the ±5 gene neighborhood of pbp5 across the 12 cp18–cp33
# Plasmidsaurus isolate genomes, using the same gggenes style as
# plot_pbp5_neighborhood.R (patient MAG neighborhoods).
#
# Input:   analyses/enterococcus_diversity_III/pbp5_neighborhood/neighborhood_isolates.tsv
# Outputs: document/plots/pbp5_isolates_plot.pdf
#          document/plots/pbp5_isolates_plot.png
#
# Row order: ST18 isolates first (cp18→cp23), then ST736 (cp30→cp33),
#            then unresolved (cp24, cp25, cp26).
#
# Run (locally, after rsyncing HPC outputs and running extract_pbp5_isolates.py):
#   conda activate r-4.4.2
#   Rscript code/scripts/enterococcus_diversity_III/plot_pbp5_isolates.R

library(tidyverse)
library(gggenes)
library(cowplot)

# -----------------------------------------------------------------------
# Paths
# -----------------------------------------------------------------------
root_dir  <- '/Users/pardodc/projects/bsi_prediction'
nbhd_tsv  <- file.path(root_dir,
    'analyses/enterococcus_diversity_III/pbp5_neighborhood/neighborhood_isolates.tsv')
out_dir   <- file.path(root_dir, 'document/plots')
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# -----------------------------------------------------------------------
# Load
# -----------------------------------------------------------------------
nbhd <- read_tsv(nbhd_tsv, show_col_types = FALSE)

# Derive is_transposase from is_family (non-empty = IS element detected)
nbhd <- nbhd %>%
    mutate(is_transposase = !is.na(is_family) & is_family != '')

# -----------------------------------------------------------------------
# Row order
# -----------------------------------------------------------------------
st_order <- c('ST18', 'ST736', 'unknown')

label_order <- c(
    'cp18', 'cp19', 'cp20', 'cp21', 'cp23',   # ST18
    'cp30', 'cp31', 'cp32', 'cp33',            # ST736
    'cp25', 'cp26', 'cp24'                     # partial / unresolved
)

genome_meta <- nbhd %>%
    select(genome_id, label, st) %>%
    distinct() %>%
    mutate(
        cp_label  = sub('__.*$', '', genome_id),    # e.g. "cp18"
        row_order = match(cp_label, label_order),
        row_order = if_else(is.na(row_order), 100L, as.integer(row_order)),
        display_label = paste0(cp_label, ' | plasmidsaurus | ', st)
    ) %>%
    arrange(row_order)

nbhd <- nbhd %>%
    left_join(genome_meta %>% select(genome_id, display_label, row_order),
              by = 'genome_id') %>%
    mutate(
        molecule = fct_reorder(display_label, row_order),
        forward  = plot_dir == 1
    )

# -----------------------------------------------------------------------
# Classify genes (same scheme as plot_pbp5_neighborhood.R)
# -----------------------------------------------------------------------
classify_gene <- function(gene, product, is_transposase) {
    case_when(
        gene %in% c('pbp5', 'ponA2')                                    ~ 'pbp5',
        gene == 'psr'                                                    ~ 'psr',
        gene == 'ftsW3'                                                  ~ 'ftsW3',
        is_transposase                                                   ~ 'IS / transposase',
        product == 'hypothetical protein' | gene == ''                  ~ 'hypothetical protein',
        TRUE                                                             ~ 'other CDS'
    )
}

nbhd <- nbhd %>%
    mutate(
        gene_class = classify_gene(gene, product, is_transposase)
    )

# -----------------------------------------------------------------------
# Color palette (identical to plot_pbp5_neighborhood.R)
# -----------------------------------------------------------------------
gene_colors <- c(
    'pbp5'                 = '#E8735A',
    'psr'                  = '#E88A3A',
    'ftsW3'                = '#6488C0',
    'IS / transposase'     = '#4A4A4A',
    'other CDS'            = '#2E8B8B',
    'hypothetical protein' = '#C8C8C8'
)

# -----------------------------------------------------------------------
# Add ST group facet labels (separator between ST18 and ST736 rows)
# -----------------------------------------------------------------------
nbhd <- nbhd %>%
    left_join(genome_meta %>% select(genome_id, cp_label), by = 'genome_id') %>%
    mutate(
        st_group = case_when(
            cp_label %in% c('cp18', 'cp19', 'cp20', 'cp21', 'cp23') ~ 'ST18',
            cp_label %in% c('cp30', 'cp31', 'cp32', 'cp33')          ~ 'ST736',
            TRUE                                                       ~ 'partial / unresolved'
        )
    )

# -----------------------------------------------------------------------
# Build gggenes arrow plot
# -----------------------------------------------------------------------
p <- ggplot(
        nbhd,
        aes(xmin = plot_start, xmax = plot_end,
            y       = molecule,
            fill    = gene_class,
            forward = forward,
            label   = gene)
    ) +
    geom_gene_arrow(
        arrowhead_height  = unit(4, 'mm'),
        arrowhead_width   = unit(2, 'mm'),
        arrow_body_height = unit(3, 'mm'),
        color             = 'white',
        linewidth         = 0.3
    ) +
    geom_gene_label(
        align = 'centre',
        size  = 2.2,
        color = 'black'
    ) +
    geom_vline(xintercept = 0, linetype = 'dashed',
               color = 'grey50', linewidth = 0.4) +
    scale_fill_manual(
        name   = 'Gene function',
        values = gene_colors,
        guide  = guide_legend(override.aes = list(size = 4))
    ) +
    scale_x_continuous(
        name   = 'Position relative to pbp5 start (bp)',
        labels = scales::comma
    ) +
    scale_y_discrete(name = NULL) +
    facet_grid(
        rows = vars(st_group),
        scales = 'free_y',
        space  = 'free_y'
    ) +
    theme_genes() +
    theme(
        legend.position    = 'bottom',
        legend.title       = element_text(size = 9, face = 'bold'),
        legend.text        = element_text(size = 8),
        axis.text.y        = element_text(size = 8),
        axis.title.x       = element_text(size = 9),
        strip.text         = element_text(size = 9, face = 'bold', color = 'white'),
        strip.background   = element_rect(fill = '#3A5173'),
        panel.grid.major.y = element_line(color = 'grey92', linewidth = 0.3),
        plot.title         = element_text(size = 11, face = 'bold'),
        plot.subtitle      = element_text(size = 9, color = 'grey40')
    ) +
    labs(
        title    = expression(italic('pbp5') ~ 'locus neighbourhood — Plasmidsaurus isolate genomes'),
        subtitle = 'Patient 1179 isolates (cp18–cp33); arrows normalized to pbp5 start; facets by MLST ST'
    )

# IS family labels above transposase arrows
is_label_data <- nbhd %>%
    filter(is_transposase, !is.na(is_family), is_family != '') %>%
    mutate(label_mid = (plot_start + plot_end) / 2)

if (nrow(is_label_data) > 0) {
    p <- p + geom_text(
        data        = is_label_data,
        mapping     = aes(x = label_mid, y = molecule, label = is_family),
        inherit.aes = FALSE,
        size        = 2.2,
        vjust       = -1.2,
        color       = '#2A2A2A',
        fontface    = 'bold'
    )
}

# -----------------------------------------------------------------------
# Save
# -----------------------------------------------------------------------
n_genomes <- n_distinct(nbhd$genome_id)
plot_h <- 1.8 + n_genomes * 0.58

ggsave(
    filename = file.path(out_dir, 'pbp5_isolates_plot.pdf'),
    plot     = p,
    width    = 12,
    height   = plot_h,
    device   = 'pdf'
)

ggsave(
    filename = file.path(out_dir, 'pbp5_isolates_plot.png'),
    plot     = p,
    width    = 12,
    height   = plot_h,
    dpi      = 200
)

cat(sprintf('\n[INFO] Saved pbp5_isolates_plot.{pdf,png} to %s\n', out_dir))
cat(sprintf('[INFO] Genomes plotted: %d  |  Rows: %d\n', n_genomes, nrow(nbhd)))
cat(sprintf('[INFO] IS / transposase arrows: %d\n',
    sum(nbhd$gene_class == 'IS / transposase', na.rm = TRUE)))
