#!/usr/bin/env Rscript
# plot_1179_coverage.R
# Depth-normalized coverage plots for patient 1179 (samples C and I).
# Purpose: assess whether the secondary MAF cluster in 1179I (12-25%) co-localises
# with regions of elevated read depth — which would indicate local copy number
# variation (amplification) rather than a third strain.
#
# Three panels per sample row:
#   A. Depth track: 1 kb windowed mean depth, normalized to chromosome median.
#      Red band: >2x median (potential amplification).
#   B. MAF scatter: genomic position vs MAF for variant positions (DP>=500, AD>=5).
#      Points coloured by MAF bin (error floor <2%, primary cluster 2-10%, secondary >10%).
#   C. MAF vs depth scatter: is high-MAF co-incident with high depth?
#      If CNV: high-MAF points cluster at elevated depth.
#      If 3rd strain: high-MAF points scatter at normal depth.
#
# Outputs: document/plots/efaecium_1179_coverage.{pdf,png}

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(scales)
})

PROJ  <- here::here()
MS    <- file.path(PROJ, "analyses/enterococcus_diversity_III/minority_strains")
PLOTS <- file.path(PROJ, "document/plots")
dir.create(PLOTS, showWarnings = FALSE, recursive = TRUE)

SAMPLES <- c("1179C", "1179I")

# ── Load data ─────────────────────────────────────────────────────────────────

# Windowed depth (1 kb windows)
depth_raw <- map_dfr(SAMPLES, function(s) {
  f <- file.path(MS, s, paste0(s, "_windowed_depth.tsv"))
  read_tsv(f, col_names = c("sample", "chrom", "start", "end", "mean_depth", "n_bases"),
           col_types = "cciind", show_col_types = FALSE)
})

# MAF tables (variant positions, MAF 0.5-50%)
maf_raw <- map_dfr(SAMPLES, function(s) {
  f <- file.path(MS, s, paste0(s, "_maf_table.tsv"))
  read_tsv(f, col_types = "ciiiid", show_col_types = FALSE) |>
    filter(MAF >= 0.005, MAF <= 0.5) |>
    mutate(sample = s)
})

# ── Compute normalized depth ──────────────────────────────────────────────────

depth <- depth_raw |>
  group_by(sample) |>
  mutate(
    median_depth = median(mean_depth),
    norm_depth   = mean_depth / median_depth,
    win_mid      = (start + end) / 2
  ) |>
  ungroup()

# ── MAF bin labels ────────────────────────────────────────────────────────────
# Classify each variant position:
#   "error floor" : MAF < 2%
#   "primary"     : 2% <= MAF < 10%  (minority strain signal)
#   "secondary"   : MAF >= 10%       (secondary cluster of interest in 1179I)

maf_classified <- maf_raw |>
  mutate(
    maf_class = case_when(
      MAF < 0.02  ~ "Error floor (<2%)",
      MAF < 0.10  ~ "Primary cluster (2-10%)",
      TRUE        ~ "Secondary cluster (>=10%)"
    ),
    maf_class = factor(maf_class, levels = c(
      "Error floor (<2%)", "Primary cluster (2-10%)", "Secondary cluster (>=10%)"))
  )

class_colors <- c(
  "Error floor (<2%)"         = "grey70",
  "Primary cluster (2-10%)"   = "#1F77B4",
  "Secondary cluster (>=10%)" = "#D62728"
)
class_alpha <- c(
  "Error floor (<2%)"         = 0.15,
  "Primary cluster (2-10%)"   = 0.5,
  "Secondary cluster (>=10%)" = 0.8
)

# ── Build panels ─────────────────────────────────────────────────────────────

make_panels <- function(s) {
  dep   <- depth |> filter(sample == s)
  maf   <- maf_classified |> filter(sample == s)
  med_d <- unique(dep$median_depth)
  chrom_len <- max(dep$end)
  mb_breaks <- seq(0, chrom_len, by = 5e5)

  # ── Panel A: normalized depth track ────────────────────────────────────────
  pA <- ggplot(dep, aes(x = win_mid, y = norm_depth)) +
    # Amplification zone (>2x median)
    annotate("rect",
             xmin = -Inf, xmax = Inf, ymin = 2, ymax = Inf,
             fill = "#FFCCCC", alpha = 0.6) +
    annotate("text", x = chrom_len * 0.97, y = 2.1,
             label = ">2x median", hjust = 1, size = 2.8, color = "#D62728") +
    geom_line(color = "grey30", linewidth = 0.4) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "grey50", linewidth = 0.5) +
    scale_x_continuous(
      labels = function(x) paste0(x / 1e6, " Mb"),
      breaks = mb_breaks, limits = c(0, chrom_len)
    ) +
    scale_y_continuous(limits = c(0, NA)) +
    labs(
      title    = s,
      subtitle = sprintf("Median depth: %.0f× | Chromosome length: %.2f Mb",
                         med_d, chrom_len / 1e6),
      x        = NULL,
      y        = "Depth / median"
    ) +
    theme_bw(base_size = 10) +
    theme(plot.title    = element_text(face = "bold", size = 11),
          plot.subtitle = element_text(size = 8.5, color = "grey40"),
          axis.text.x   = element_blank(),
          axis.ticks.x  = element_blank(),
          panel.grid.minor = element_blank())

  # ── Panel B: genomic MAF scatter ────────────────────────────────────────────
  # Down-sample error floor points (too dense to plot all)
  maf_plot <- bind_rows(
    maf |> filter(maf_class != "Error floor (<2%)"),
    maf |> filter(maf_class == "Error floor (<2%)") |> slice_sample(n = min(2000, sum(maf$maf_class == "Error floor (<2%)")))
  ) |> arrange(maf_class)  # plot error floor first (behind)

  pB <- ggplot(maf_plot, aes(x = POS, y = MAF, color = maf_class, alpha = maf_class)) +
    geom_point(size = 0.5, stroke = 0) +
    scale_color_manual(values = class_colors, name = "MAF class") +
    scale_alpha_manual(values = class_alpha, guide = "none") +
    scale_x_continuous(
      labels = function(x) paste0(x / 1e6, " Mb"),
      breaks = mb_breaks, limits = c(0, chrom_len)
    ) +
    scale_y_continuous(labels = percent_format(accuracy = 1),
                       breaks = seq(0, 0.5, 0.05)) +
    labs(x = NULL, y = "MAF") +
    guides(color = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
    theme_bw(base_size = 10) +
    theme(legend.position  = "right",
          legend.key.size  = unit(0.35, "cm"),
          legend.text      = element_text(size = 8),
          panel.grid.minor = element_blank(),
          axis.text.x      = element_blank(),
          axis.ticks.x     = element_blank())

  # ── Panel C: MAF vs depth scatter ────────────────────────────────────────────
  # Key diagnostic: if secondary cluster (red) has the same depth distribution
  # as primary cluster (blue), it's NOT due to local amplification.
  # If red points are shifted to higher DP, CNV is the likely explanation.

  pC <- ggplot(
    maf |> filter(maf_class != "Error floor (<2%)"),
    aes(x = DP, y = MAF, color = maf_class, alpha = maf_class)
  ) +
    geom_vline(xintercept = med_d, linetype = "dashed", color = "grey50", linewidth = 0.5) +
    annotate("text", x = med_d * 1.02, y = 0.49,
             label = "Median", size = 2.8, color = "grey50", hjust = 0) +
    geom_point(size = 0.7, stroke = 0) +
    scale_color_manual(values = class_colors, name = "MAF class") +
    scale_alpha_manual(values = c("Primary cluster (2-10%)"   = 0.4,
                                  "Secondary cluster (>=10%)" = 0.8),
                       guide = "none") +
    scale_x_continuous(labels = comma, name = "Read depth (DP)") +
    scale_y_continuous(labels = percent_format(accuracy = 1),
                       breaks = seq(0, 0.5, 0.05)) +
    labs(y = "MAF") +
    guides(color = "none") +
    theme_bw(base_size = 10) +
    theme(panel.grid.minor = element_blank())

  # Also add marginal depth distributions per class as a ribbon overlay on pC
  depth_summary <- maf |>
    filter(maf_class != "Error floor (<2%)") |>
    group_by(maf_class) |>
    summarise(
      med = median(DP),
      q25 = quantile(DP, 0.25),
      q75 = quantile(DP, 0.75),
      .groups = "drop"
    )

  # Annotate with median depth per class
  pC <- pC +
    geom_text(data = depth_summary,
              aes(x = med, y = if_else(maf_class == "Primary cluster (2-10%)", 0.08, 0.45),
                  label = sprintf("med=%.0f", med), color = maf_class),
              size = 2.8, hjust = 0.5, fontface = "bold",
              inherit.aes = FALSE)

  # ── Panel D: depth distributions per class (violin) ─────────────────────────
  pD <- ggplot(
    maf |> filter(maf_class != "Error floor (<2%)"),
    aes(x = maf_class, y = DP, fill = maf_class, color = maf_class)
  ) +
    geom_violin(alpha = 0.4, linewidth = 0.5, scale = "width") +
    geom_boxplot(width = 0.15, outlier.size = 0.3, alpha = 0.8) +
    geom_hline(yintercept = med_d, linetype = "dashed", color = "grey40") +
    scale_fill_manual(values  = class_colors, guide = "none") +
    scale_color_manual(values = class_colors, guide = "none") +
    scale_y_continuous(labels = comma) +
    scale_x_discrete(labels = c("Primary\n(2-10%)", "Secondary\n(>=10%)")) +
    labs(x = NULL, y = "Read depth (DP)",
         title = "Depth distribution\nper MAF class") +
    theme_bw(base_size = 10) +
    theme(plot.title       = element_text(size = 9),
          panel.grid.minor = element_blank())

  list(pA = pA, pB = pB, pC = pC, pD = pD)
}

panels_C <- make_panels("1179C")
panels_I <- make_panels("1179I")

# ── Compose figure ────────────────────────────────────────────────────────────
# Layout: two rows (C and I), each row: [A+B stacked left | C | D] right

row_C <- (panels_C$pA / panels_C$pB) | panels_C$pC | panels_C$pD +
  plot_layout(widths = c(3, 2, 1.2))

row_I <- (panels_I$pA / panels_I$pB) | panels_I$pC | panels_I$pD +
  plot_layout(widths = c(3, 2, 1.2))

fig <- row_C / row_I +
  plot_annotation(
    title    = "Patient 1179: depth-normalized coverage and minor allele frequency",
    subtitle = paste0(
      "Panel A: 1 kb windowed depth normalized to chromosome median. ",
      "Panel B: MAF at variant positions along the chromosome.\n",
      "Panel C: MAF vs depth per position. ",
      "Panel D: depth distribution by MAF class. ",
      "If the secondary cluster (red, MAF >= 10%) is due to CNV, ",
      "red points in C and D would show elevated depth relative to primary (blue)."
    ),
    theme = theme(
      plot.title    = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(size = 9, color = "grey40")
    )
  )

ggsave(file.path(PLOTS, "efaecium_1179_coverage.pdf"),
       fig, width = 17, height = 12)
ggsave(file.path(PLOTS, "efaecium_1179_coverage.png"),
       fig, width = 17, height = 12, dpi = 150)
message("Saved: efaecium_1179_coverage.{pdf,png}")
