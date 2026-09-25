#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
})

step9_secreted <- "analyses/picrust_custom_traits/level3_metabolic_contrast/fig1e_level3_raw_cwm_bacteroidaceae_partition_results.csv"
step9_all <- "analyses/picrust_custom_traits/level3_metabolic_contrast/fig1e_level3_raw_cwm_bacteroidaceae_partition_all_digestive_results.csv"
substrate_results <- "analyses/picrust_custom_traits/level3_metabolic_contrast/fig1e_level3_pectin_hostglycan_bacteroides_adjusted_results.csv"
out_dir <- "document/plots"
out_stem <- "picrust_custom_traits_fig1e_model_summary"

stopifnot(file.exists(step9_secreted), file.exists(step9_all), file.exists(substrate_results))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

step9 <- bind_rows(
  read_csv(step9_all, show_col_types = FALSE) %>%
    filter(model %in% c("CWM, all taxa", "joint: Bacteroidaceae + other")) %>%
    mutate(iteration = "All digestive CAZymes"),
  read_csv(step9_secreted, show_col_types = FALSE) %>%
    filter(model %in% c("CWM, all taxa", "joint: Bacteroidaceae + other")) %>%
    mutate(iteration = "Secreted digestive CAZymes")
) %>%
  mutate(
    label = case_when(
      feature == "cwm_all_log10" ~ "All taxa",
      feature == "cwm_bact_log10" ~ "Bact",
      feature == "cwm_other_log10" ~ "non-Bact"
    ),
    iteration = factor(iteration, levels = c("All digestive CAZymes", "Secreted digestive CAZymes")),
    order = case_when(
      iteration == "All digestive CAZymes" & feature == "cwm_all_log10" ~ 2,
      iteration == "All digestive CAZymes" & feature == "cwm_bact_log10" ~ 3,
      iteration == "All digestive CAZymes" & feature == "cwm_other_log10" ~ 4,
      iteration == "Secreted digestive CAZymes" & feature == "cwm_all_log10" ~ 5,
      iteration == "Secreted digestive CAZymes" & feature == "cwm_bact_log10" ~ 6,
      TRUE ~ 7
    )
  ) %>%
  transmute(
    x = order,
    label,
    beta = OR_SD,
    lo = lo_SD,
    hi = hi_SD,
    p = P
  ) %>%
  mutate(across(c(beta, lo, hi), log))

bacteroides <- read_csv(substrate_results, show_col_types = FALSE) %>%
  filter(feature == "bacteroides_log10") %>%
  transmute(x = 1, label = "Bact rel. abund.", beta = log(OR_SD), lo = log(lo), hi = log(hi), p = P)

panel1 <- bind_rows(bacteroides, step9) %>%
  mutate(
    label = factor(label, levels = c("Bact rel. abund.", "All taxa", "Bact", "non-Bact")),
    significance = if_else(p < 0.05, "significant", "non-significant")
  )

substrates <- read_csv(substrate_results, show_col_types = FALSE) %>%
  filter(model %in% c(
    "host glycan - alone",
    "pectin - alone",
    "host glycan - adj. Bacteroides",
    "pectin - adj. Bacteroides"
  )) %>%
  mutate(
    label = case_when(
      model == "host glycan - alone" ~ "Host\nglycan",
      model == "pectin - alone" ~ "Pectin",
      model == "host glycan - adj. Bacteroides" ~ "Host\nglycan",
      model == "pectin - adj. Bacteroides" ~ "Pectin"
    ),
    x = case_when(
      model == "host glycan - alone" ~ 1,
      model == "pectin - alone" ~ 2,
      model == "host glycan - adj. Bacteroides" ~ 3,
      TRUE ~ 4
    )
  ) %>%
  transmute(x, label, beta = log(OR_SD), lo = log(lo), hi = log(hi), p = P) %>%
  mutate(significance = if_else(p < 0.05, "significant", "non-significant"))

base_theme <- theme_minimal(base_size = 8.5) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.4),
    axis.title.x = element_blank(),
    axis.title.y = element_text(color = "black", size = 8.5),
    axis.text = element_text(color = "black", size = 8),
    axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0.5),
    plot.margin = margin(6, 6, 4, 16)
  )

p1_core <- ggplot(panel1, aes(x = x, y = beta, ymin = lo, ymax = hi, color = significance)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_pointrange(size = 0.25, linewidth = 0.3) +
  scale_color_manual(values = c(significant = "black", `non-significant` = "gray70"), guide = "none") +
  scale_x_continuous(
    breaks = 1:7,
    labels = c("Bact rel.\nabund.", "All taxa", "Bact", "non-Bact", "All taxa", "Bact", "non-Bact"),
    limits = c(0.5, 7.5)
  ) +
  scale_y_continuous(breaks = seq(-0.4, 0.6, 0.2)) +
  coord_cartesian(ylim = c(-0.5, 0.65), clip = "off") +
  labs(y = "Effect on Pseudomonadota expansion\n(standardized log-odds per SD)") +
  base_theme

p1_group <- ggplot() +
  annotate("segment", x = 1.85, xend = 4.15, y = 0.95, yend = 0.95, linewidth = 0.3) +
  annotate("text", x = 3, y = 0.45, label = "all\ndigestive\nCAZymes", size = 2.3, lineheight = 0.85) +
  annotate("segment", x = 4.85, xend = 7.15, y = 0.95, yend = 0.95, linewidth = 0.3) +
  annotate("text", x = 6, y = 0.45, label = "secreted\ndigestive\nCAZymes", size = 2.3, lineheight = 0.85) +
  scale_x_continuous(limits = c(0.5, 7.5)) +
  scale_y_continuous(limits = c(0, 1)) +
  theme_void() +
  theme(plot.margin = margin(0, 8, 0, 8))

p2_core <- ggplot(substrates, aes(x = x, y = beta, ymin = lo, ymax = hi, color = significance)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_pointrange(size = 0.25, linewidth = 0.3) +
  scale_color_manual(values = c(significant = "black", `non-significant` = "gray70"), guide = "none") +
  scale_x_continuous(
    breaks = 1:4,
    labels = substrates %>% arrange(x) %>% pull(label),
    limits = c(0.5, 4.5)
  ) +
  scale_y_continuous(breaks = seq(-0.4, 0.6, 0.2)) +
  coord_cartesian(ylim = c(-0.5, 0.65), clip = "off") +
  labs(y = NULL) +
  base_theme

p2_group <- ggplot() +
  annotate("segment", x = 2.7, xend = 4.3, y = 0.95, yend = 0.95, linewidth = 0.3) +
  annotate("text", x = 3.5, y = 0.35, label = "Bact-\nadjusted", size = 2.3, lineheight = 0.9) +
  scale_x_continuous(limits = c(0.5, 4.5)) +
  scale_y_continuous(limits = c(0, 1)) +
  theme_void() +
  theme(plot.margin = margin(0, 8, 0, 8))

plot <- (p1_core + p2_core + p1_group + p2_group) +
  plot_layout(ncol = 2, widths = c(1.9, 1), heights = c(1, 0.28), guides = "collect")
ggsave(file.path(out_dir, paste0(out_stem, ".pdf")), plot, width = 7.2, height = 3.2)
ggsave(file.path(out_dir, paste0(out_stem, ".png")), plot, width = 7.2, height = 3.2, dpi = 300)

cat(sprintf("Wrote %s and %s\n", file.path(out_dir, paste0(out_stem, ".pdf")), file.path(out_dir, paste0(out_stem, ".png"))))
