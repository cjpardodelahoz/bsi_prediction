#!/usr/bin/env Rscript
# plot_frac_a_histogram.R
#
# Histogram of frac_match_ST18_novelST_allele (the fraction of covered shared
# positions matching the ST18/novel-ST allele) for the MAG and public pbp1B
# genotype-calling outputs, faceted by source. Used to visually check whether
# the classification-driving statistic is cleanly bimodal near 0/1 or has a
# substantial intermediate population.
#
# Usage:
#   Rscript plot_frac_a_histogram.R <mag_genotype_tsv> <public_genotype_tsv> <out_png>

suppressMessages(library(tidyverse))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) {
    stop("Usage: plot_frac_a_histogram.R <mag_genotype_tsv> <public_genotype_tsv> <out_png>")
}
mag_tsv <- args[1]
public_tsv <- args[2]
out_png <- args[3]

read_frac <- function(path, label) {
    read_tsv(path, show_col_types = FALSE) %>%
        filter(!is.na(frac_match_ST18_novelST_allele)) %>%
        transmute(source = label, frac_a = frac_match_ST18_novelST_allele)
}

combined <- bind_rows(
    read_frac(mag_tsv, "MAG survey (n=1,110)"),
    read_frac(public_tsv, "Public genome survey (n=1,907)")
)

cat("N with a defined frac_a (excludes insufficient_coverage):\n")
print(count(combined, source))

custom_theme <- theme_minimal(base_size = 12) +
    theme(panel.grid.minor = element_blank())

p <- ggplot(combined, aes(x = frac_a)) +
    geom_histogram(binwidth = 0.05, boundary = 0, fill = "#2E4053", color = "white") +
    geom_vline(xintercept = c(0.2, 0.8), linetype = "dashed", color = "#CB4335") +
    facet_wrap(~source, ncol = 1, scales = "free_y") +
    scale_x_continuous(limits = c(-0.025, 1.025), breaks = seq(0, 1, 0.2)) +
    labs(
        x = "Fraction of covered shared positions matching ST18/novel-ST allele",
        y = "Count",
        title = "Distribution of pbp1B ST18/novel-ST allele match fraction",
        subtitle = "Dashed lines: classification thresholds (\u22640.2 = ST736/ST789-type, \u22650.8 = ST18/novelST-type)"
    ) +
    custom_theme

ggsave(out_png, p, width = 8, height = 7, dpi = 300)
cat("Saved plot to", out_png, "\n")
