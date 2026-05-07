#!/usr/bin/env Rscript
# plot_strain_abundance.R
# Compute per-ST relative abundance from cross-timepoint minimap2 coverage.
# Uses meandepth × contig_length as the abundance proxy.

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(scales)
})

root_dir <- '/Users/pardodc/projects/bsi_prediction'
abund_dir <- file.path(root_dir, 'analyses/enterococcus_diversity_III/strain_abundance')
out_dir   <- file.path(root_dir, 'document/plots')

# ── Contig → genome identity map ──────────────────────────────────────────────
contig_map <- tribble(
  ~rname,               ~genome_id,                                    ~patient, ~sample_source, ~st,
  'gnl|Prokka|EFM001_1','1044E__hifiasm_meta__s10_ctg000011c',         '1044',   '1044E',        'novel',
  'gnl|Prokka|EFM003_1','1044N__hifiasm_meta__s3_ctg000004c',          '1044',   '1044N',        'ST789',
  'gnl|Prokka|EFM005_1','1179C__hifiasm_meta__s0_ctg000001c',          '1179',   '1179C (ST18)', 'ST18',
  'gnl|Prokka|EFM006_1','1179C__hifiasm_meta__s1_ctg000002c',          '1179',   '1179C (ST736)','ST736'
)

# ── Load all coverage TSVs ────────────────────────────────────────────────────
load_coverage <- function(sample, patient) {
  f <- file.path(abund_dir, patient, paste0(sample, '_coverage.tsv'))
  read_tsv(f, show_col_types = FALSE, comment = '') |>
    rename(rname = `#rname`) |>
    mutate(sample = sample, patient = patient)
}

cov <- bind_rows(
  load_coverage('1044E', '1044'),
  load_coverage('1044N', '1044'),
  load_coverage('1179C', '1179'),
  load_coverage('1179I', '1179')
)

# ── Relative abundance ─────────────────────────────────────────────────────────
# depth_x_len = meandepth * contig_length  (proxy for total mapped bases)
abund <- cov |>
  left_join(contig_map |> select(-patient), by = 'rname') |>
  mutate(
    contig_len   = endpos - startpos + 1,
    depth_x_len  = meandepth * contig_len
  ) |>
  group_by(sample, patient) |>
  mutate(
    rel_abund = depth_x_len / sum(depth_x_len),
    total_mapped_bases = sum(depth_x_len)
  ) |>
  ungroup()

cat('Relative abundances:\n')
abund |>
  select(sample, st, meandepth, coverage, rel_abund) |>
  arrange(sample, st) |>
  print()

# ── Sample time-ordering ──────────────────────────────────────────────────────
# 1044: E (timepoint 1) -> N (timepoint 2)
# 1179: C (timepoint 1) -> I (timepoint 2)
abund <- abund |>
  mutate(
    timepoint = case_when(
      sample == '1044E' ~ 'Timepoint E',
      sample == '1044N' ~ 'Timepoint N',
      sample == '1179C' ~ 'Timepoint C',
      sample == '1179I' ~ 'Timepoint I'
    ),
    patient_label = paste0('Patient ', patient)
  )

# ST color palette (consistent with other plots)
st_colors <- c(
  'novel' = '#9B59B6',
  'ST789' = '#2980B9',
  'ST18'  = '#27AE60',
  'ST736' = '#E67E22'
)

# ── Plot ──────────────────────────────────────────────────────────────────────
p <- ggplot(abund, aes(x = timepoint, y = rel_abund, fill = st)) +
  geom_col(width = 0.65, color = 'white', linewidth = 0.3) +
  geom_text(
    aes(label = sprintf('%.0f%%', rel_abund * 100)),
    position = position_stack(vjust = 0.5),
    size = 3, color = 'white', fontface = 'bold'
  ) +
  facet_wrap(~ patient_label, scales = 'free_x', nrow = 1) +
  scale_fill_manual(values = st_colors, name = 'ST') +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0),
                     limits = c(0, 1.02)) +
  labs(
    title    = expression(italic('E. faecium') ~ 'strain relative abundance by timepoint'),
    subtitle = 'Estimated from HiFi read depth against per-patient combined reference (hifiasm_meta)',
    x = NULL, y = 'Relative abundance'
  ) +
  theme_bw(base_size = 11) +
  theme(
    strip.text      = element_text(face = 'bold'),
    legend.position = 'right',
    panel.grid.major.x = element_blank(),
    axis.text.x     = element_text(angle = 20, hjust = 1)
  )

ggsave(file.path(out_dir, 'efaecium_strain_abundance.pdf'), p,
       width = 14, height = 10, units = 'cm', limitsize = FALSE)
ggsave(file.path(out_dir, 'efaecium_strain_abundance.png'), p,
       width = 14, height = 10, units = 'cm', limitsize = FALSE, dpi = 150)
message('Saved: efaecium_strain_abundance.{pdf,png}')

# ── mapq distribution ─────────────────────────────────────────────────────────
load_mapq <- function(sample, patient) {
  f <- file.path(abund_dir, patient, paste0(sample, '_mapq.tsv'))
  if (!file.exists(f)) return(NULL)
  read_tsv(f, col_names = c('sample', 'rname', 'mapq'),
           col_types = 'cci', show_col_types = FALSE)
}

mapq_data <- bind_rows(
  load_mapq('1044E', '1044'),
  load_mapq('1044N', '1044'),
  load_mapq('1179C', '1179'),
  load_mapq('1179I', '1179')
)

if (nrow(mapq_data) == 0) {
  message('No mapq TSVs found; skipping mapq analysis. Run extract_mapq.sh first.')
} else {
  mapq_data <- mapq_data |>
    left_join(contig_map |> select(rname, st, patient), by = 'rname') |>
    mutate(
      timepoint = case_when(
        sample == '1044E' ~ 'Timepoint E',
        sample == '1044N' ~ 'Timepoint N',
        sample == '1179C' ~ 'Timepoint C',
        sample == '1179I' ~ 'Timepoint I'
      ),
      patient_label = paste0('Patient ', patient)
    )

  # Summary table: read counts and % at key mapq thresholds
  mapq_summary <- mapq_data |>
    group_by(sample, timepoint, patient_label, patient, st) |>
    summarise(
      n_reads     = n(),
      pct_mapq0   = round(mean(mapq == 0) * 100, 1),
      pct_ge1     = round(mean(mapq >= 1)  * 100, 1),
      pct_ge20    = round(mean(mapq >= 20) * 100, 1),
      pct_ge40    = round(mean(mapq >= 40) * 100, 1),
      median_mapq = median(mapq),
      .groups = 'drop'
    )

  cat('\nmapq distribution summary (% of reads per ST per sample):\n')
  print(mapq_summary, n = Inf)

  # ── mapq >= 40 read-count-based relative abundance ─────────────────────────
  # H(ST)  = mapq >= 40 reads (uniquely assigned)
  # M(ST)  = mapq 1-39 reads (primary assignment trusted)
  # A      = mapq = 0 reads (ambiguous; redistributed proportionally to p_ST)
  # p_ST   = H(ST) / sum(H)
  # adjusted(ST) = H(ST) + M(ST) + p_ST * A_total
  # rel_abund_adj(ST) = adjusted(ST) / sum(adjusted)
  mapq_abund <- mapq_data |>
    group_by(sample, patient_label, patient, st) |>
    summarise(
      H = sum(mapq >= 40),
      M = sum(mapq >= 1 & mapq < 40),
      A = sum(mapq == 0),
      .groups = 'drop'
    ) |>
    group_by(sample) |>
    mutate(
      p_ST        = H / sum(H),
      A_total     = sum(A),
      adjusted    = H + M + p_ST * A_total,
      rel_abund_adj = adjusted / sum(adjusted)
    ) |>
    ungroup()

  cat('\nmapq>=40 + proportional redistribution of ties:\n')
  mapq_abund |>
    select(sample, st, H, M, A_total, p_ST, rel_abund_adj) |>
    arrange(sample, st) |>
    print()

  # ── Relative abundance comparison plot (depth-based vs mapq-adjusted) ──────
  abund_compare <- abund |>
    select(sample, patient_label, timepoint, st, rel_abund_depth = rel_abund) |>
    left_join(
      mapq_abund |> select(sample, st, rel_abund_adj),
      by = c('sample', 'st')
    ) |>
    pivot_longer(c(rel_abund_depth, rel_abund_adj),
                 names_to = 'method', values_to = 'rel_abund') |>
    mutate(method = recode(method,
      rel_abund_depth = 'Unfiltered depth',
      rel_abund_adj   = 'mapq \u226540 + ties redistributed'
    ))

  p_compare <- ggplot(abund_compare, aes(x = timepoint, y = rel_abund, fill = st)) +
    geom_col(width = 0.65, color = 'white', linewidth = 0.3) +
    geom_text(
      aes(label = sprintf('%.0f%%', rel_abund * 100)),
      position = position_stack(vjust = 0.5),
      size = 2.8, color = 'white', fontface = 'bold'
    ) +
    facet_grid(method ~ patient_label, scales = 'free_x') +
    scale_fill_manual(values = st_colors, name = 'ST') +
    scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0),
                       limits = c(0, 1.02)) +
    labs(
      title    = expression(italic('E. faecium') ~ 'strain relative abundance — method comparison'),
      subtitle = 'Top: unfiltered depth  |  Bottom: mapq ≥40 reads + proportional redistribution of ties',
      x = NULL, y = 'Relative abundance'
    ) +
    theme_bw(base_size = 10) +
    theme(
      strip.text         = element_text(face = 'bold', size = 8),
      legend.position    = 'right',
      panel.grid.major.x = element_blank(),
      axis.text.x        = element_text(angle = 20, hjust = 1)
    )

  ggsave(file.path(out_dir, 'efaecium_strain_abundance_comparison.pdf'), p_compare,
         width = 18, height = 12, units = 'cm', limitsize = FALSE)
  ggsave(file.path(out_dir, 'efaecium_strain_abundance_comparison.png'), p_compare,
         width = 18, height = 12, units = 'cm', limitsize = FALSE, dpi = 150)
  message('Saved: efaecium_strain_abundance_comparison.{pdf,png}')

  # ── mapq histogram: per patient, only relevant STs ─────────────────────────
  make_mapq_plot <- function(pt) {
    d <- mapq_data |> filter(patient == pt)
    ggplot(d, aes(x = mapq, fill = st)) +
      geom_histogram(binwidth = 2, color = NA, alpha = 0.85) +
      facet_grid(st ~ timepoint, scales = 'free_y') +
      scale_fill_manual(values = st_colors, guide = 'none') +
      scale_x_continuous(breaks = c(0, 20, 40, 60)) +
      labs(
        title    = paste0('Patient ', pt, ' — mapping quality distribution'),
        subtitle = 'mapq = 0: read aligns equally well to both STs; assigned by index order',
        x = 'Mapping quality (mapq)', y = 'Read count'
      ) +
      theme_bw(base_size = 10) +
      theme(
        strip.text       = element_text(size = 8, face = 'bold'),
        panel.grid.minor = element_blank()
      )
  }

  p_mapq_1044 <- make_mapq_plot('1044')
  p_mapq_1179 <- make_mapq_plot('1179')

  p_mapq <- p_mapq_1044 / p_mapq_1179 + patchwork::plot_layout(heights = c(1, 1))

  ggsave(file.path(out_dir, 'efaecium_mapq_distribution.pdf'), p_mapq,
         width = 20, height = 14, units = 'cm', limitsize = FALSE)
  ggsave(file.path(out_dir, 'efaecium_mapq_distribution.png'), p_mapq,
         width = 20, height = 14, units = 'cm', limitsize = FALSE, dpi = 150)
  message('Saved: efaecium_mapq_distribution.{pdf,png}')
}
