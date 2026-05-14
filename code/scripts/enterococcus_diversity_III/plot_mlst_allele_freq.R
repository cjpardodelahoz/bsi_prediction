#!/usr/bin/env Rscript
# plot_mlst_allele_freq.R -- pileup-based MLST strain detection
#
# Uses per-position base counts (samtools mpileup) to compute minor allele
# frequency (MAF) at each position in the 7 E. faecium MLST loci.
# Positions where two co-colonising strains differ appear as informative
# sites with MAF ~ minor strain abundance.
#
# Inputs:
#   analyses/enterococcus_diversity_III/mlst_allele_mapping/{s}/{s}_mlst_pileup.tsv
# Outputs:
#   document/plots/mlst_pileup_maf.{pdf,png}
#   document/plots/mlst_pileup_density.{pdf,png}

suppressPackageStartupMessages({
  library(tidyverse)
  library(scales)
})

root_dir <- '/Users/pardodc/projects/bsi_prediction'
map_dir  <- file.path(root_dir, 'analyses/enterococcus_diversity_III/mlst_allele_mapping')
out_dir  <- file.path(root_dir, 'document/plots')

SAMPLES   <- c('1044E', '1044N', '1179C', '1179I')
EFM_LOCI  <- c('adk', 'atpA', 'ddl', 'gdh', 'gyd', 'pstS', 'purK')
MIN_DEPTH <- 20
MAF_LO    <- 0.03
MAF_HI    <- 0.97

sample_colors <- c('1044E'='#9B59B6','1044N'='#2980B9','1179C'='#27AE60','1179I'='#E67E22')

# Phase V minor strain fractions (mapq>=40 + proportional redistribution)
phase5 <- tribble(
  ~sample, ~minor_st, ~minor_frac_phase5,
  '1044E', 'ST789',  0.014,
  '1044N', 'novel',  0.161,
  '1179C', 'ST736',  0.078,
  '1179I', 'ST18',   0.029
)

# -- Load pileup TSVs ---------------------------------------------------------
load_pileup <- function(s) {
  f <- file.path(map_dir, s, paste0(s, '_mlst_pileup.tsv'))
  if (!file.exists(f)) { message('Missing: ', f); return(NULL) }
  read_tsv(f, col_types = 'ciciiiii', show_col_types = FALSE) |> mutate(sample = s)
}

pileup <- bind_rows(lapply(SAMPLES, load_pileup))
if (nrow(pileup) == 0) stop('No pileup files found. Run pileup_mlst_loci.sh first.')

# -- MAF per position ---------------------------------------------------------
maf_dat <- pileup |>
  filter(depth >= MIN_DEPTH) |>
  rowwise() |>
  mutate(
    major = max(A, C, G, T),
    minor = sort(c(A, C, G, T), decreasing = TRUE)[2],
    maf   = minor / depth
  ) |>
  ungroup() |>
  mutate(
    locus       = factor(locus, levels = EFM_LOCI),
    informative = maf >= MAF_LO & maf <= MAF_HI
  )

cat('\n=== Informative positions per sample x locus ===\n')
maf_dat |>
  filter(informative) |>
  count(sample, locus) |>
  arrange(sample, locus) |>
  print(n = Inf)

cat('\n=== Median MAF at informative positions ===\n')
maf_dat |>
  filter(informative) |>
  group_by(sample, locus) |>
  summarise(n = n(), median_maf = median(maf), iqr = IQR(maf), .groups = 'drop') |>
  print(n = Inf)

cat('\n=== Overall median MAF vs Phase V minor fraction ===\n')
maf_dat |>
  filter(informative) |>
  group_by(sample) |>
  summarise(n = n(), overall_median = median(maf), .groups = 'drop') |>
  left_join(phase5, by = 'sample') |>
  print()

# -- Plot 1: MAF scatter (position x MAF, faceted sample x locus) -------------
p_scatter <- ggplot(maf_dat, aes(x = pos, y = maf, color = informative)) +
  geom_point(size = 0.6, alpha = 0.7) +
  scale_color_manual(
    values = c('FALSE' = '#CCCCCC', 'TRUE' = '#E74C3C'),
    labels = c('FALSE' = 'noise / fixed',
               'TRUE'  = sprintf('informative (%.0f-%.0f%%)', MAF_LO*100, MAF_HI*100)),
    name = NULL
  ) +
  geom_hline(data = phase5, aes(yintercept = minor_frac_phase5),
             color = '#2980B9', linetype = 'dashed', linewidth = 0.4) +
  facet_grid(sample ~ locus, scales = 'free_x') +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 0.5)) +
  labs(
    title    = 'Minor allele frequency at MLST loci (blind pileup)',
    subtitle = sprintf('Red: informative (MAF %.0f-%.0f%%, depth>=%d) | Blue dashed: Phase V minor strain fraction',
                       MAF_LO*100, MAF_HI*100, MIN_DEPTH),
    x = 'Position (bp)', y = 'Minor allele frequency'
  ) +
  theme_bw(base_size = 9) +
  theme(strip.text       = element_text(face = 'bold', size = 8),
        panel.grid.minor = element_blank(),
        legend.position  = 'bottom',
        axis.text.x      = element_text(size = 7))

ggsave(file.path(out_dir, 'mlst_pileup_maf.pdf'), p_scatter,
       width = 24, height = 16, units = 'cm', limitsize = FALSE)
ggsave(file.path(out_dir, 'mlst_pileup_maf.png'), p_scatter,
       width = 24, height = 16, units = 'cm', limitsize = FALSE, dpi = 150)
message('Saved: mlst_pileup_maf.{pdf,png}')

# -- Plot 2: MAF density per sample -------------------------------------------
maf_inform <- maf_dat |> filter(informative)

if (nrow(maf_inform) > 0) {
  p_dens <- ggplot(maf_inform, aes(x = maf, fill = sample, color = sample)) +
    geom_histogram(aes(y = after_stat(density)), binwidth = 0.01, alpha = 0.4,
                   position = 'identity') +
    geom_density(alpha = 0, linewidth = 0.7) +
    geom_vline(data = phase5, aes(xintercept = minor_frac_phase5, color = sample),
               linetype = 'dashed', linewidth = 0.6) +
    scale_fill_manual(values  = sample_colors) +
    scale_color_manual(values = sample_colors) +
    scale_x_continuous(labels = percent_format(accuracy = 1), limits = c(0, 0.5)) +
    facet_wrap(~ sample, nrow = 1) +
    labs(title    = 'MAF distribution across MLST loci (all informative positions)',
         subtitle = 'Dashed: Phase V minor strain fraction',
         x = 'Minor allele frequency', y = 'Density') +
    theme_bw(base_size = 10) +
    theme(strip.text       = element_text(face = 'bold'),
          legend.position  = 'none',
          panel.grid.minor = element_blank())

  ggsave(file.path(out_dir, 'mlst_pileup_density.pdf'), p_dens,
         width = 20, height = 8, units = 'cm', limitsize = FALSE)
  ggsave(file.path(out_dir, 'mlst_pileup_density.png'), p_dens,
         width = 20, height = 8, units = 'cm', limitsize = FALSE, dpi = 150)
  message('Saved: mlst_pileup_density.{pdf,png}')
} else {
  message('No informative positions -- density plot skipped.')
}
