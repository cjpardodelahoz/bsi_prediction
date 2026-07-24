#!/usr/bin/env Rscript
# plot_pbp1b_temporal_trend.R
#
# Sliding-window frequency of the pbp1B slow-type lineage allele over time,
# among public E. faecium genomes -- overall (all human sources) and
# separately for blood and stool (feces_stool) sources. Modeled on the
# sliding-window IS-copy-number-over-time figure style (line + points +
# binomial CI error bars, genome counts printed below the x-axis).
#
# Filtering:
#   1. species == "Enterococcus faecium"
#   2. host_origin == "human" (per user request: "human associated years"
#      only -- excludes environmental/food/animal/lab-reference genomes,
#      which are not relevant to a clinical temporal trend and would dilute
#      the year distribution with non-clinical collection contexts)
#   3. classification %in% c("fast_type", "slow_type") -- genomes without a
#      fast/slow call are excluded from the frequency calculation itself.
#
# Collection year parsing (manifest `collection_year` column):
#   - Plain 4-digit years (e.g. "2014") are used as-is.
#   - Range values (e.g. "2020-2023", n=282) have no single known year --
#     these are assigned the midpoint of the range (e.g. 2021.5) as their
#     representative year for windowing purposes. The range (2020-2023) is
#     narrow relative to the 5-year window width used below, so midpoint
#     imputation introduces only modest smearing rather than a strong bias.
#   - Missing/NA years (n=262) are excluded -- there is no way to place them
#     in time.
#   - "1900" (n=1) is excluded as a near-certain database placeholder value
#     (a classic default/sentinel date), not a genuine collection year: it
#     is an isolated single point 54 years before the next-earliest genuine
#     value in the collection (1954) and has no biological plausibility as
#     an actual whole-genome-sequenced isolate's collection date.
#
# Sliding window: centered at each integer year, width = 5 years
# (center +/- 2), stepping by 1 year. A window's frequency estimate (and its
# Wilson score 95% CI) is only shown once the window accumulates at least
# `min_n` genomes for a given group (all/blood/stool), to avoid unstable
# point estimates in the sparse early years.
#
# Usage:
#   Rscript plot_pbp1b_temporal_trend.R <genotype_tsv> <manifest_csv> <out_png> [out_tsv] [min_n]

suppressMessages(library(tidyverse))
suppressMessages(library(patchwork))

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(3, 4, 5)) {
  stop("Usage: plot_pbp1b_temporal_trend.R <genotype_tsv> <manifest_csv> <out_png> [out_tsv] [min_n]")
}
genotype_tsv <- args[1]
manifest_csv <- args[2]
out_png      <- args[3]
out_tsv      <- if (length(args) >= 4) args[4] else NA
min_n        <- if (length(args) == 5) as.numeric(args[5]) else 15

genotypes <- read_tsv(genotype_tsv, show_col_types = FALSE) %>%
  select(genome_id, classification)

manifest <- read_csv(manifest_csv, show_col_types = FALSE) %>%
  select(accession, species, host_origin, sample_source_std, collection_year) %>%
  rename(genome_id = accession)

merged <- genotypes %>%
  inner_join(manifest, by = "genome_id")

# --- parse collection_year -------------------------------------------------
parse_one_year <- function(x) {
  if (is.na(x)) return(NA_real_)
  if (str_detect(x, "^[0-9]{4}$")) return(as.numeric(x))
  if (str_detect(x, "^[0-9]{4}-[0-9]{4}$")) {
    parts <- as.numeric(str_split(x, "-")[[1]])
    return(mean(parts))
  }
  NA_real_
}

efm_human <- merged %>%
  filter(species == "Enterococcus faecium",
         host_origin == "human",
         classification %in% c("fast_type", "slow_type")) %>%
  mutate(year_num = map_dbl(collection_year, parse_one_year))

n_range_imputed <- sum(str_detect(efm_human$collection_year, "^[0-9]{4}-[0-9]{4}$"), na.rm = TRUE)
n_missing_year <- sum(is.na(efm_human$collection_year))
n_sentinel_1900 <- sum(efm_human$year_num == 1900, na.rm = TRUE)

cat("Human-associated, fast/slow-classified E. faecium genomes:", nrow(efm_human), "\n")
cat("  range-only collection_year (midpoint imputed):", n_range_imputed, "\n")
cat("  missing collection_year (excluded):", n_missing_year, "\n")
cat("  '1900' sentinel value (excluded):", n_sentinel_1900, "\n")

efm_dated <- efm_human %>%
  filter(!is.na(year_num), year_num != 1900)

cat("Genomes with a usable collection year:", nrow(efm_dated), "\n")
cat("Year range:", min(efm_dated$year_num), "-", max(efm_dated$year_num), "\n")

# --- Wilson score CI ---------------------------------------------------------
wilson_ci <- function(x, n, z = 1.96) {
  phat <- x / n
  denom <- 1 + z^2 / n
  center <- (phat + z^2 / (2 * n)) / denom
  halfwidth <- z * sqrt(phat * (1 - phat) / n + z^2 / (4 * n^2)) / denom
  tibble(freq = phat, lower = pmax(0, center - halfwidth), upper = pmin(1, center + halfwidth))
}

# --- sliding window ----------------------------------------------------------
window_half <- 2  # 5-year window: center +/- 2
centers <- seq(floor(min(efm_dated$year_num)), ceiling(max(efm_dated$year_num)), by = 1)

compute_windows <- function(df, group_label) {
  map_dfr(centers, function(c) {
    in_window <- df %>% filter(year_num >= c - window_half, year_num <= c + window_half)
    n <- nrow(in_window)
    n_slow <- sum(in_window$classification == "slow_type")
    ci <- wilson_ci(n_slow, n)
    tibble(center = c, group = group_label, n = n, n_slow = n_slow,
           freq = ci$freq, lower = ci$lower, upper = ci$upper)
  })
}

# NOTE on denominators: `compute_windows()` is called separately for each
# group below, so each group's frequency is n_slow / n *within that group's
# own window*, not shared with (or normalized against) either of the other
# groups' totals. A window's blood frequency of ~59% (e.g. 2014: 292/496
# blood genomes) is a proportion of the blood genomes collected in that
# window alone -- it says nothing about blood's share of all genomes that
# year, which is much smaller (see the sample-size panel below).
windows <- bind_rows(
  compute_windows(efm_dated, "All human"),
  compute_windows(efm_dated %>% filter(sample_source_std == "blood"), "Blood"),
  compute_windows(efm_dated %>% filter(sample_source_std == "feces_stool"), "Stool")
) %>%
  filter(n >= min_n)

cat("\nWindow summary (n windows retained per group):\n")
print(count(windows, group))

if (!is.na(out_tsv)) {
  dir.create(dirname(out_tsv), showWarnings = FALSE, recursive = TRUE)
  write_tsv(windows, out_tsv)
  cat("\nWrote sliding-window table to", out_tsv, "\n")
}

# --- plot ---------------------------------------------------------------------
custom_theme <- theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.line.x = element_line(colour = "black"),
    axis.line.y = element_line(colour = "black"),
    axis.text = element_text(colour = "black"),
    axis.title = element_text(colour = "black"),
    legend.text = element_text(colour = "black"),
    legend.title = element_text(colour = "black"),
    legend.position = "right"
  )

group_colors <- c("All human" = "black", "Blood" = "#CC79A7", "Stool" = "#009E73")

p_freq <- ggplot(windows, aes(x = center, y = freq, colour = group)) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0, alpha = 0.5) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 1.8) +
  scale_colour_manual(name = NULL, values = group_colors) +
  scale_x_continuous(name = "Year at centre of 5-year sliding window",
                      breaks = seq(2000, 2025, by = 5)) +
  scale_y_continuous(name = "Frequency of slow-type genomes", labels = scales::percent,
                      limits = c(0, NA), breaks = seq(0, 1, 0.1),
                      expand = expansion(mult = c(0, 0.05))) +
  custom_theme

# Companion panel: raw genome counts per window for blood and stool (same
# windows/x-axis as above), so the frequency panel's denominators are
# directly visible alongside it.
n_tbl <- windows %>% filter(group %in% c("Blood", "Stool"))

p_n <- ggplot(n_tbl, aes(x = center, y = n, colour = group)) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 1.8) +
  scale_colour_manual(name = NULL, values = group_colors) +
  scale_x_continuous(name = "Year at centre of 5-year sliding window",
                      breaks = seq(2000, 2025, by = 5)) +
  scale_y_continuous(name = "Genomes per window",
                      expand = expansion(mult = c(0, 0.05))) +
  custom_theme +
  theme(legend.position = "none")

combined <- p_freq / p_n + plot_layout(heights = c(1.3, 1))

ggsave(sub("\\.png$", ".pdf", out_png), combined, width = 8, height = 9)
ggsave(out_png, combined, width = 8, height = 9, dpi = 300)
message("[OK] pbp1b_temporal_trend")
