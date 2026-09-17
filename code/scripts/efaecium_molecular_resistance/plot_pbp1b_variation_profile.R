#!/usr/bin/env Rscript
# plot_pbp1b_variation_profile.R
#
# Single-sided "needle" plot of per-residue pbp1B mismatch frequency across
# the public E. faecium genome collection (Phase IV of
# efaecium_molecular_resistance.qmd), relative to the 1179C_ST18 ("fast"-
# type) reference. Each of the 781 reference positions gets one needle,
# height = frac_mismatch (fraction of aligned, quality-filtered genomes
# whose residue differs from the reference at that position).
#
# The 21 shared diagnostic positions (Phase I) are highlighted as "Slow-type"
# (dark blue, larger points); every other position -- including the two
# patient-private diagnostic positions (189, 218) -- is grouped as "Other"
# (grey, smaller points). If pbp1B variation across the collection is truly
# biallelic (fast vs. slow lineage allele) and confined to the known
# diagnostic positions, the blue needles should cluster near the empirical
# slow-type frequency (dashed reference line) while every grey needle sits
# near zero. Any grey needle rising well above zero flags an additional,
# previously undocumented variable site.
#
# Reuses the same aesthetic conventions as plot_pbp1b_lollipop.R: full-length
# backbone rect, HMM-validated domain shading, theme_minimal with the same
# panel-grid/legend settings.
#
# Usage:
#   Rscript plot_pbp1b_variation_profile.R <profile_tsv> <genotype_tsv> <out_png>
#
# Example:
#   Rscript plot_pbp1b_variation_profile.R \
#     analyses/efaecium_molecular_resistance/public_survey/pbp1b_variation_profile.tsv \
#     analyses/efaecium_molecular_resistance/public_survey/public_pbp1b_genotypes.tsv \
#     document/plots/pbp1b_variation_profile.png

suppressMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(ggrepel)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) {
  stop("Usage: plot_pbp1b_variation_profile.R <profile_tsv> <genotype_tsv> <out_png>")
}
profile_tsv  <- args[1]
genotype_tsv <- args[2]
out_png      <- args[3]

PROTEIN_LEN <- 781

# Domain boundaries (HMM-validated; see hmmscan_pbp1b_domains.sh), same as
# plot_pbp1b_lollipop.R.
domains <- tribble(
  ~domain,            ~start, ~end,
  "Transglycosylase", 88,     273,
  "Transpeptidase",   394,    637
)

profile <- read_tsv(profile_tsv, show_col_types = FALSE)

# Empirical slow-type frequency among the same quality-filtered, confirmed
# E. faecium genome set used to build the profile -- the expected height of
# the 23 diagnostic needles under a clean two-allele model. Recomputed
# directly from the genotype TSV's own fast_type/slow_type counts (restricted
# to genomes actually classifiable, i.e. not insufficient_coverage) rather
# than hard-coded, so this line always matches whatever data went into the
# profile.
genotypes <- read_tsv(genotype_tsv, show_col_types = FALSE)
classified <- genotypes %>% filter(classification %in% c("fast_type", "slow_type"))
slow_freq <- mean(classified$classification == "slow_type")

profile <- profile %>%
  mutate(
    category = case_when(
      is_diagnostic & diagnostic_shared == TRUE ~ "Slow-type",
      TRUE ~ "Other"
    )
  )

category_colours <- c(
  "Slow-type" = "#1A5276",
  "Other"     = "#B0B0B0"
)

# Label any position outside the 21 shared "slow-type" positions with a
# notably elevated mismatch frequency (candidate additional variable site,
# including the two patient-private positions folded into "Other" above) --
# top 5, above a 2% floor so nothing is force-labelled if all "other"
# positions are near-invariant.
label_df <- profile %>%
  filter(category == "Other", frac_mismatch > 0.02) %>%
  arrange(desc(frac_mismatch)) %>%
  slice_head(n = 5) %>%
  mutate(label = paste0(ref_aa, pos))

custom_theme <- theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    legend.position = "top",
    text = element_text(colour = "black"),
    axis.text = element_text(colour = "black")
  )

top_y <- max(profile$frac_mismatch, na.rm = TRUE)
backbone_y <- -0.06 * top_y

p <- ggplot() +
  # Full-length backbone
  annotate("rect", xmin = 1, xmax = PROTEIN_LEN,
           ymin = backbone_y * 1.6, ymax = backbone_y * 0.4,
           fill = "grey85", colour = "grey40", linewidth = 0.3) +
  # Domain shading
  geom_rect(data = domains,
            aes(xmin = start, xmax = end,
                ymin = backbone_y * 1.6, ymax = backbone_y * 0.4, fill = domain),
            colour = "grey30", linewidth = 0.3) +
  scale_fill_manual(
    name = NULL,
    values = c("Transglycosylase" = "#AED6F1", "Transpeptidase" = "#F5CBA7")
  ) +
  # Reference line: empirical slow-type frequency in the classified subset
  geom_hline(yintercept = slow_freq, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
  annotate("text", x = PROTEIN_LEN, y = slow_freq, label = "slow-type freq.",
           hjust = 1, vjust = -0.5, size = 3, colour = "grey40") +
  # Needles (drawn "Other" first so slow-type needles sit on top)
  geom_segment(data = filter(profile, category == "Other"),
               aes(x = pos, xend = pos, y = 0, yend = frac_mismatch, colour = category),
               linewidth = 0.3, show.legend = FALSE) +
  geom_segment(data = filter(profile, category != "Other"),
               aes(x = pos, xend = pos, y = 0, yend = frac_mismatch, colour = category),
               linewidth = 0.5, show.legend = FALSE) +
  geom_point(data = filter(profile, category == "Other"),
             aes(x = pos, y = frac_mismatch, colour = category),
             size = 0.8, alpha = 0.6) +
  geom_point(data = filter(profile, category != "Other"),
             aes(x = pos, y = frac_mismatch, colour = category),
             size = 2.6) +
  scale_colour_manual(
    name = NULL,
    values = category_colours,
    breaks = c("Slow-type", "Other")
  ) +
  geom_text_repel(
    data = label_df, aes(x = pos, y = frac_mismatch, label = label),
    size = 3, colour = "black", segment.color = "grey40", segment.size = 0.3,
    min.segment.length = 0, max.overlaps = Inf, box.padding = 0.4,
    seed = 1
  ) +
  coord_cartesian(xlim = c(1, PROTEIN_LEN), ylim = c(backbone_y * 1.6, top_y * 1.08), clip = "off") +
  scale_x_continuous(name = expression(italic("Pbp1B") ~ "reference residue"),
                      breaks = seq(0, 800, 100), expand = expansion(mult = c(0.01, 0.03))) +
  scale_y_continuous(name = "Fraction of genomes differing from reference") +
  custom_theme +
  guides(fill = guide_legend(order = 1), colour = guide_legend(order = 2))

dir.create("document/plots", showWarnings = FALSE, recursive = TRUE)
ggsave(sub("\\.png$", ".pdf", out_png), p, width = 12, height = 6.5)
ggsave(out_png, p, width = 12, height = 6.5, dpi = 300)
message("[OK] pbp1b_variation_profile")

cat("Slow-type position mismatch frequency summary:\n")
print(profile %>% filter(category != "Other") %>%
        summarise(min = min(frac_mismatch), median = median(frac_mismatch), max = max(frac_mismatch)))
cat("Other-position mismatch frequency summary:\n")
print(profile %>% filter(category == "Other") %>%
        summarise(min = min(frac_mismatch), median = median(frac_mismatch), max = max(frac_mismatch),
                  n_above_2pct = sum(frac_mismatch > 0.02)))
