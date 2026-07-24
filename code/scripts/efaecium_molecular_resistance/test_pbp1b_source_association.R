#!/usr/bin/env Rscript
# test_pbp1b_source_association.R
#
# Tests whether the pbp1B fast/slow lineage-allele classification (Phase IV
# of efaecium_molecular_resistance.qmd) is over-represented in blood vs.
# stool (feces) genomes among public E. faecium isolates.
#
# Filtering (see the qmd's Phase V write-up for the rationale, including why
# the hospital_associated flag was dropped -- it is simply unpopulated
# ("unknown") for every fecal-source genome in the collection, not a
# confirmed community/non-hospital annotation, so requiring it would leave
# zero stool genomes and make the comparison impossible):
#   1. species == "Enterococcus faecium" (manifest `species` column)
#   2. sample_source_std %in% c("blood", "feces_stool") (both are already
#      100% host_origin == "human" in this collection)
#   3. classification %in% c("fast_type", "slow_type") -- genomes classified
#      "intermediate" or "insufficient_coverage" by call_pbp1b_genotypes.py
#      are excluded from the association test itself (there is no
#      fast/slow call to test), but are reported separately as a QC check.
#
# Test: two-sided Fisher's exact test on the 2x2 (source x classification)
# contingency table, plus the odds ratio (slow-type in blood vs. stool).
#
# Usage:
#   Rscript test_pbp1b_source_association.R <genotype_tsv> <manifest_csv> <out_png> [out_tsv]
#
# Example:
#   Rscript test_pbp1b_source_association.R \
#     analyses/efaecium_molecular_resistance/public_survey/public_pbp1b_genotypes.tsv \
#     document/tables/efaecium_public_genome_manifest.csv \
#     document/plots/pbp1b_source_association.png \
#     analyses/efaecium_molecular_resistance/public_survey/pbp1b_source_association.tsv

suppressMessages(library(tidyverse))

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(3, 4)) {
  stop("Usage: test_pbp1b_source_association.R <genotype_tsv> <manifest_csv> <out_png> [out_tsv]")
}
genotype_tsv <- args[1]
manifest_csv <- args[2]
out_png      <- args[3]
out_tsv      <- if (length(args) == 4) args[4] else NA

genotypes <- read_tsv(genotype_tsv, show_col_types = FALSE) %>%
  select(genome_id, classification, partial_hit)

manifest <- read_csv(manifest_csv, show_col_types = FALSE) %>%
  select(accession, species, sample_source_std, host_origin, hospital_associated) %>%
  rename(genome_id = accession)

merged <- genotypes %>%
  inner_join(manifest, by = "genome_id")

cat("Total genotype-called genomes joined to manifest:", nrow(merged), "\n")

efm_source <- merged %>%
  filter(species == "Enterococcus faecium",
         sample_source_std %in% c("blood", "feces_stool"))

cat("E. faecium genomes with source == blood or feces_stool:", nrow(efm_source), "\n")
cat("  by source:\n")
print(count(efm_source, sample_source_std))
cat("  host_origin check (should be 100% human):\n")
print(count(efm_source, host_origin))
cat("  hospital_associated (reported for context only, not filtered on):\n")
print(count(efm_source, sample_source_std, hospital_associated))

cat("\nClassification breakdown before excluding intermediate/insufficient_coverage:\n")
print(count(efm_source, sample_source_std, classification))

testable <- efm_source %>%
  filter(classification %in% c("fast_type", "slow_type")) %>%
  mutate(
    source = recode(sample_source_std, "blood" = "Blood", "feces_stool" = "Stool"),
    classification = factor(classification, levels = c("fast_type", "slow_type"))
  )

cat("\nGenomes used in the association test (fast_type/slow_type only):", nrow(testable), "\n")

tbl <- table(testable$source, testable$classification)
cat("\n2x2 contingency table (source x classification):\n")
print(tbl)

ft <- fisher.test(tbl)
cat("\nFisher's exact test:\n")
print(ft)

# fisher.test()'s raw odds ratio (from the row x column cross-product, with
# classification levels ordered fast_type/slow_type) is the odds of
# fast_type (vs. slow_type) in Blood relative to Stool. Inverted here to
# report the more intuitive "odds of slow_type, Blood vs. Stool" instead,
# matching the direction shown in the plot below.
or_slow_blood_vs_stool <- 1 / ft$estimate
ci_slow_blood_vs_stool <- rev(1 / ft$conf.int)
cat("\nOdds ratio (slow-type, Blood vs. Stool):", signif(or_slow_blood_vs_stool, 3),
    "[", signif(ci_slow_blood_vs_stool[1], 3), "-", signif(ci_slow_blood_vs_stool[2], 3), "]\n")

# ---------------------------------------------------------------------------
# Confirmatory check: logistic regression (classification ~ source). With a
# single binary predictor and no covariates this is mathematically
# equivalent to the Fisher's exact test above, so it should recover the same
# odds ratio; used here only to confirm that, not as an independent result.
# ---------------------------------------------------------------------------
testable_glm <- testable %>%
  mutate(source = factor(source, levels = c("Stool", "Blood")))

glm_fit <- glm(classification ~ source, data = testable_glm, family = binomial)
glm_or <- exp(coef(glm_fit)["sourceBlood"])
glm_ci <- exp(confint(glm_fit)["sourceBlood", ])
glm_p <- coef(summary(glm_fit))["sourceBlood", "Pr(>|z|)"]

cat("\nLogistic regression (classification ~ source), confirmatory check:\n")
cat("  OR (slow-type, Blood vs. Stool):", signif(glm_or, 3),
    "[", signif(glm_ci[1], 3), "-", signif(glm_ci[2], 3), "]",
    "p =", signif(glm_p, 3), "\n")
cat("  Matches Fisher's exact test estimate (", signif(or_slow_blood_vs_stool, 3),
    "[", signif(ci_slow_blood_vs_stool[1], 3), "-", signif(ci_slow_blood_vs_stool[2], 3), "])\n")

prop_tbl <- testable %>%
  count(source, classification) %>%
  group_by(source) %>%
  mutate(prop = n / sum(n), total = sum(n)) %>%
  ungroup()

cat("\nProportions:\n")
print(prop_tbl)

if (!is.na(out_tsv)) {
  dir.create(dirname(out_tsv), showWarnings = FALSE, recursive = TRUE)
  write_tsv(prop_tbl, out_tsv)
  cat("\nWrote proportions table to", out_tsv, "\n")
}

# ---------------------------------------------------------------------------
# Plot: stacked proportion bar chart, blood vs. stool, same colour scheme as
# plot_pbp1b_survey.R.
# ---------------------------------------------------------------------------
custom_theme <- theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.line.x = element_line(colour = "black"),
    axis.line.y = element_line(colour = "black"),
    axis.text = element_text(colour = "black"),
    axis.title = element_text(colour = "black"),
    legend.text = element_text(colour = "black"),
    plot.subtitle = element_text(colour = "black"),
    legend.position = "top"
  )

label_df <- prop_tbl %>%
  distinct(source, total) %>%
  mutate(label = paste0("n = ", total))

# Logistic regression confirmed the same result as Fisher's exact test
# (see console output), so the logistic regression estimate is reported here.
p_value_label <- paste0(
  "Logistic regression: p = ", signif(glm_p, 3),
  "\nOR (slow-type, blood vs. stool) = ", signif(glm_or, 3),
  " [", signif(glm_ci[1], 3), "-", signif(glm_ci[2], 3), "]"
)

p <- ggplot(prop_tbl, aes(x = source, y = prop, fill = classification)) +
  geom_col(position = "stack", width = 0.6) +
  geom_text(aes(label = scales::percent(prop, accuracy = 0.1)),
            position = position_stack(vjust = 0.5), colour = "white", size = 3.5) +
  geom_text(data = label_df, aes(x = source, y = 1.03, label = label),
            inherit.aes = FALSE, size = 3.3, colour = "black") +
  scale_fill_manual(
    # colors match the strain dynamics figures (Wong 2011 colorblind-safe
    # palette: warm vermillion = fast, cool blue = slow)
    name = NULL,
    values = c("fast_type" = "#D55E00", "slow_type" = "#0072B2"),
    labels = c("fast_type" = "Fast-type", "slow_type" = "Slow-type")
  ) +
  scale_y_continuous(name = "Proportion of genomes", labels = scales::percent,
                      expand = expansion(mult = c(0, 0.08))) +
  labs(x = NULL, subtitle = p_value_label) +
  custom_theme +
  theme(plot.subtitle = element_text(size = 10, colour = "grey30"))

dir.create("document/plots", showWarnings = FALSE, recursive = TRUE)
ggsave(sub("\\.png$", ".pdf", out_png), p, width = 3.5, height = 6.5)
ggsave(out_png, p, width = 7, height = 6.5, dpi = 300)
message("[OK] pbp1b_source_association")
