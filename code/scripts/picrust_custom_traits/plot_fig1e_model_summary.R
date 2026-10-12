#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
})

step9_secreted <- "analyses/picrust_custom_traits/level3_metabolic_contrast/fig1e_level3_raw_cwm_bacteroidaceae_partition_results.csv"
step9_all <- "analyses/picrust_custom_traits/level3_metabolic_contrast/fig1e_level3_raw_cwm_bacteroidaceae_partition_all_digestive_results.csv"
substrate_results <- "analyses/picrust_custom_traits/level3_metabolic_contrast/fig1e_level3_pectin_hostglycan_bacteroides_adjusted_results.csv"
out_dir <- "document/plots"
out_stem <- "picrust_custom_traits_fig1e_model_summary"

stopifnot(file.exists(step9_secreted), file.exists(step9_all), file.exists(substrate_results))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 1. Bacteroides relative abundance benchmark
bacteroides <- read_csv(substrate_results, show_col_types = FALSE) %>%
  filter(feature == "bacteroides_log10") %>%
  transmute(
    x = 1,
    label = "Bact rel.\nabund.",
    beta = log(OR_SD),
    lo = log(lo),
    hi = log(hi),
    p = P
  )

# 2. All taxa (all digestive CAZymes)
cwm_all_digestive <- read_csv(step9_all, show_col_types = FALSE) %>%
  filter(model == "CWM, all taxa" & feature == "cwm_all_log10") %>%
  transmute(
    x = 2,
    label = "All taxa\n(all digestive\nCAZymes)",
    beta = log(OR_SD),
    lo = log(lo_SD),
    hi = log(hi_SD),
    p = P
  )

# 3. All taxa (secreted digestive CAZymes)
cwm_secreted <- read_csv(step9_secreted, show_col_types = FALSE) %>%
  filter(model == "CWM, all taxa" & feature == "cwm_all_log10") %>%
  transmute(
    x = 3,
    label = "All taxa\n(secreted digestive\nCAZymes)",
    beta = log(OR_SD),
    lo = log(lo_SD),
    hi = log(hi_SD),
    p = P
  )

# 4. Host glycan (alone) & 5. Pectin (alone)
substrates <- read_csv(substrate_results, show_col_types = FALSE) %>%
  filter(model %in% c("host glycan - alone", "pectin - alone")) %>%
  transmute(
    x = if_else(model == "host glycan - alone", 4, 5),
    label = if_else(model == "host glycan - alone", "Host\nglycan", "Pectin"),
    beta = log(OR_SD),
    lo = log(lo),
    hi = log(hi),
    p = P
  )

model_summary <- bind_rows(bacteroides, cwm_all_digestive, cwm_secreted, substrates) %>%
  arrange(x) %>%
  mutate(significance = if_else(p < 0.05, "significant", "non-significant"))

base_theme <- theme_minimal(base_size = 9) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.4),
    axis.title.x = element_blank(),
    axis.title.y = element_text(color = "black", size = 9),
    axis.text = element_text(color = "black", size = 8.5),
    axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0.5, lineheight = 0.9),
    plot.margin = margin(8, 12, 8, 12)
  )

p <- ggplot(model_summary, aes(x = x, y = beta, ymin = lo, ymax = hi, color = significance)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_pointrange(size = 0.3, linewidth = 0.4) +
  scale_color_manual(values = c(significant = "black", `non-significant` = "gray70"), guide = "none") +
  scale_x_continuous(
    breaks = model_summary$x,
    labels = model_summary$label,
    limits = c(0.4, 5.6)
  ) +
  scale_y_continuous(breaks = seq(-0.4, 0.6, 0.2)) +
  coord_cartesian(ylim = c(-0.5, 0.65), clip = "off") +
  labs(y = "Effect on Pseudomonadota expansion\n(standardized log-odds per SD)") +
  base_theme

ggsave(file.path(out_dir, paste0(out_stem, ".pdf")), p, width = 5.2, height = 3.4)
ggsave(file.path(out_dir, paste0(out_stem, ".png")), p, width = 5.2, height = 3.4, dpi = 300)

cat(sprintf("Wrote %s and %s\n", file.path(out_dir, paste0(out_stem, ".pdf")), file.path(out_dir, paste0(out_stem, ".png"))))
