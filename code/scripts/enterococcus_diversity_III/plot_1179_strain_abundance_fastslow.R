#!/usr/bin/env Rscript
# plot_1179_strain_abundance_fastslow.R
#
# Standalone script: reproduces just the mapq-adjusted (bottom-right) panel
# of the efaecium_microbiome_fraction figure for patient 1179 only (ST18 vs
# ST736 abundance as a fraction of the WHOLE non-host microbiome, across
# timepoints C and I), recolored to match the fast/slow strain palette used
# in strain_dynamics.qmd (ST18 = "fast" = #D55E00, ST736 = "slow" = #0072B2).
#
# Source figure/script: code/scripts/enterococcus_diversity_III/plot_strain_abundance.R
# (see enterococcus_diversity_III.qmd, Step 5e, efaecium_microbiome_fraction.png)

suppressPackageStartupMessages({
  library(tidyverse)
  library(scales)
})

root_dir      <- '/Users/pardodc/projects/bsi_prediction'
abund_dir     <- file.path(root_dir, 'analyses/enterococcus_diversity_III/strain_abundance')
out_dir       <- file.path(root_dir, 'document/plots')
depletion_file <- file.path(
  root_dir,
  'analyses/enterococcus_diversity_III/reads_depleted/depletion_summary.tsv'
)

# ── Contig -> ST map (patient 1179's combined reference; same two contigs
#    are used for both timepoints C and I) ────────────────────────────────────
contig_map <- tribble(
  ~rname,               ~st,
  'gnl|Prokka|EFM005_1','ST18',
  'gnl|Prokka|EFM006_1','ST736'
)

# ── mapq TSVs (mapq >= 40 + proportional redistribution of mapq = 0 ties) ────
load_mapq <- function(sample) {
  f <- file.path(abund_dir, '1179', paste0(sample, '_mapq.tsv'))
  read_tsv(f, col_names = c('sample', 'rname', 'mapq'),
           col_types = 'cci', show_col_types = FALSE)
}

mapq_data <- bind_rows(load_mapq('1179C'), load_mapq('1179I')) |>
  inner_join(contig_map, by = 'rname')

# adjusted(ST) = H(ST) + M(ST) + p_ST * A_total, redistributing mapq = 0 ties
# proportionally to the mapq >= 40 fraction (H), same formula as the source script
mapq_abund <- mapq_data |>
  group_by(sample, st) |>
  summarise(
    H = sum(mapq >= 40),
    M = sum(mapq >= 1 & mapq < 40),
    A = sum(mapq == 0),
    .groups = 'drop'
  ) |>
  group_by(sample) |>
  mutate(
    p_ST     = H / sum(H),
    A_total  = sum(A),
    adjusted = H + M + p_ST * A_total
  ) |>
  ungroup()

# ── Microbiome-relative abundance (Step 5e): denominator = exact retained
#    non-host read counts from GRCh38 host depletion, NOT the within-E.
#    faecium two-strain total ──────────────────────────────────────────────
depletion <- read_tsv(depletion_file, show_col_types = FALSE) |>
  filter(sample %in% c('1179C', '1179I')) |>
  select(sample, retained_reads)

mapq_abund <- mapq_abund |>
  left_join(depletion, by = 'sample') |>
  mutate(
    rel_abund = adjusted / retained_reads,
    timepoint = case_when(
      sample == '1179C' ~ 'before pip/tazo',
      sample == '1179I' ~ 'after pip/tazo'
    ),
    timepoint = factor(timepoint, levels = c('before pip/tazo', 'after pip/tazo'))
  )

cat('Patient 1179 mapq>=40 + ties redistributed, as fraction of whole microbiome:\n')
mapq_abund |>
  select(sample, st, retained_reads, rel_abund) |>
  print()

# ── Fast/slow color palette (matches strain_dynamics.qmd Fig. 1: CP18 "fast" vs CP30 "slow") ──
st_colors <- c('ST18' = '#D55E00', 'ST736' = '#0072B2')

p <- ggplot(mapq_abund, aes(x = timepoint, y = rel_abund, fill = st)) +
  geom_col(width = 0.65, color = 'white', linewidth = 0.3) +
  geom_text(
    aes(label = sprintf('%.0f%%', rel_abund * 100)),
    position = position_stack(vjust = 0.5),
    size = 3, color = 'white', fontface = 'bold'
  ) +
  scale_fill_manual(values = st_colors, name = 'ST') +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0),
                     limits = c(0, 1.02)) +
  labs(x = NULL, y = '% relative abundance') +
  theme_bw(base_size = 11) +
  theme(
    text                = element_text(colour = 'black'),
    legend.position     = 'right',
    panel.grid          = element_blank(),
    axis.text           = element_text(colour = 'black'),
    axis.text.x         = element_text(angle = 20, hjust = 1),
    axis.title          = element_text(colour = 'black')
  )

ggsave(file.path(out_dir, 'patient1179_strain_abundance_fastslow.pdf'), p,
       width = 8, height = 8, units = 'cm', limitsize = FALSE)
message('Saved: document/plots/patient1179_strain_abundance_fastslow.pdf')
