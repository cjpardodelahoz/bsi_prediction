#!/usr/bin/env Rscript
#
# plot_pbp5_neighborhood.R
# Visualize the ±5 gene neighborhood of pbp5 across the 9 E. faecium circular
# chromosomes + E. faecium DO reference using gggenes (strand-aware gene arrows).
#
# Coordinates are normalized so pbp5 always points right and starts at 0;
# upstream cluster genes (psr, ftsW3) appear at negative x values.
#
# Row order (top to bottom):
#   reference (DO ST17) > ST18 > ST736 > ST789 > novel
#   Within each ST, concordant assembler pairs are adjacent.
#   Label format: {sample} | {assembler} | {ST}
#
# Color scheme:
#   pbp5        → coral / salmon
#   psr         → darkorange
#   ftsW3       → cornflowerblue
#   transposase/IS element → grey30
#   other named CDS → teal / #2e8b8b
#   hypothetical protein → grey80
#
# Run (locally, after rsyncing HPC outputs and running extract_pbp5_neighborhood.py):
#   conda activate r-4.4.2
#   Rscript code/scripts/enterococcus_diversity_III/plot_pbp5_neighborhood.R
#
# Outputs:
#   analyses/enterococcus_diversity_III/pbp5_neighborhood/pbp5_cluster_plot.pdf
#   analyses/enterococcus_diversity_III/pbp5_neighborhood/pbp5_cluster_plot.png

library(tidyverse)
library(gggenes)
library(cowplot)

# -----------------------------------------------------------------------
# Paths
# -----------------------------------------------------------------------
root_dir  <- '/Users/pardodc/projects/bsi_prediction'
nbhd_tsv  <- file.path(root_dir,
                'analyses/enterococcus_diversity_III/pbp5_neighborhood/neighborhood.tsv')
out_dir   <- file.path(root_dir,
                'analyses/enterococcus_diversity_III/pbp5_neighborhood')
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# -----------------------------------------------------------------------
# Load neighborhood table
# -----------------------------------------------------------------------
nbhd <- read_tsv(nbhd_tsv, show_col_types = FALSE)

# -----------------------------------------------------------------------
# Define row order (genome_id → display label + sort key)
# -----------------------------------------------------------------------
# Row order: reference first, then alphabetically by sample, then assembler
genome_meta <- nbhd %>%
    select(genome_id, sample, assembler, st) %>%
    distinct() %>%
    mutate(
        is_ref    = genome_id == 'DO_reference',
        label     = case_when(
            genome_id == 'DO_reference' ~ 'DO reference | ref | ST17',
            TRUE ~ paste0(sample, ' | ', assembler, ' | ', st)
        )
    ) %>%
    arrange(desc(is_ref), sample, assembler) %>%
    mutate(row_order = row_number())

nbhd <- nbhd %>%
    left_join(genome_meta %>% select(genome_id, label, row_order), by = 'genome_id') %>%
    mutate(
        molecule = fct_reorder(label, row_order),
        # gggenes forward = TRUE means plot_dir == +1
        forward  = plot_dir == 1
    )

# -----------------------------------------------------------------------
# Assign fill categories
# -----------------------------------------------------------------------
# Priority: pbp5 > psr > ftsW3 > transposase/IS > other named > hypothetical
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
        gene_class = classify_gene(gene, product, is_transposase),
        # Append IS family to label when known
        gene_label = case_when(
            is_family != '' & is_transposase ~ paste0(gene, '\n(', is_family, ')'),
            TRUE                             ~ gene
        )
    )

# -----------------------------------------------------------------------
# Color palette
# -----------------------------------------------------------------------
gene_colors <- c(
    'pbp5'              = '#E8735A',   # coral
    'psr'               = '#E88A3A',   # dark orange
    'ftsW3'             = '#6488C0',   # cornflower blue
    'IS / transposase'  = '#4A4A4A',   # dark grey
    'other CDS'         = '#2E8B8B',   # teal
    'hypothetical protein' = '#C8C8C8' # light grey
)

# -----------------------------------------------------------------------
# Build gggenes arrow plot
# -----------------------------------------------------------------------
p <- ggplot(
        nbhd,
        aes(xmin = plot_start, xmax = plot_end,
            y = molecule,
            fill = gene_class,
            forward = forward,
            label = gene_label)
    ) +
    geom_gene_arrow(
        arrowhead_height = unit(4, 'mm'),
        arrowhead_width  = unit(2, 'mm'),
        arrow_body_height = unit(3, 'mm'),
        color = 'white',
        linewidth = 0.3
    ) +
    geom_gene_label(
        align = 'centre',
        size  = 2.2,
        color = 'black'
    ) +
    # Vertical reference line at pbp5 TSS (x = 0)
    geom_vline(xintercept = 0, linetype = 'dashed', color = 'grey50', linewidth = 0.4) +
    scale_fill_manual(
        name   = 'Gene function',
        values = gene_colors,
        guide  = guide_legend(override.aes = list(size = 4))
    ) +
    scale_x_continuous(
        name   = 'Position relative to pbp5 TSS (bp)',
        labels = scales::comma
    ) +
    scale_y_discrete(name = NULL) +
    theme_genes() +
    theme(
        legend.position    = 'bottom',
        legend.title       = element_text(size = 9, face = 'bold'),
        legend.text        = element_text(size = 8),
        axis.text.y        = element_text(size = 8),
        axis.title.x       = element_text(size = 9),
        panel.grid.major.y = element_line(color = 'grey92', linewidth = 0.3),
        plot.title         = element_text(size = 11, face = 'bold'),
        plot.subtitle      = element_text(size = 9, color = 'grey40')
    ) +
    labs(
        title    = expression(italic('pbp5') ~ 'gene cluster - +/-5 gene neighborhood'),
        subtitle = 'E. faecium circular chromosomes (9 patient isolates + reference DO); arrows normalized to pbp5 TSS'
    )

# -----------------------------------------------------------------------
# Add IS family labels above arrows (arrows too small for internal gene labels)
# -----------------------------------------------------------------------
is_label_data <- nbhd %>%
    filter(is_transposase, !is.na(is_family)) %>%
    mutate(label_mid = (plot_start + plot_end) / 2)

p <- p + geom_text(
    data        = is_label_data,
    mapping     = aes(x = label_mid, y = molecule, label = is_family),
    inherit.aes = FALSE,
    size        = 2.4,
    vjust       = -1.2,
    color       = '#2A2A2A',
    fontface    = 'bold'
)

# -----------------------------------------------------------------------
# Save outputs
# -----------------------------------------------------------------------
n_genomes <- n_distinct(nbhd$genome_id)
plot_h <- 1.5 + n_genomes * 0.55  # height scales with number of genomes

ggsave(
    filename = file.path(out_dir, 'pbp5_cluster_plot.pdf'),
    plot     = p,
    width    = 12,
    height   = plot_h,
    device   = 'pdf'
)

ggsave(
    filename = file.path(out_dir, 'pbp5_cluster_plot.png'),
    plot     = p,
    width    = 12,
    height   = plot_h,
    dpi      = 200
)

cat(sprintf('\n[INFO] Saved pbp5_cluster_plot.{pdf,png} to %s\n', out_dir))
cat(sprintf('[INFO] Genomes plotted: %d\n', n_genomes))
cat(sprintf('[INFO] IS / transposase features in plot: %d\n',
    sum(nbhd$gene_class == 'IS / transposase')))
