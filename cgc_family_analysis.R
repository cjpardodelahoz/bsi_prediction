#!/usr/bin/env Rscript

# Two analyses:
# 1. Residual test: do expanders have more/fewer families than expected given their CGC count?
# 2. Per-family prevalence: which catabolic families are depleted in expanders?

suppressPackageStartupMessages({
  library(tidyverse)
  library(survival)
  library(ggplot2)
})

cat("=== LOADING DATA ===\n")
load("analyses/bacteroides_pul/metagenome_pul_summary/metrics_corrected_analysis.RData")

if (!"is_case" %in% names(matched_data)) {
  stop("Stale RData — re-run verify_qmd_seed42.R first.")
}

# ─────────────────────────────────────────────────────────────────────────────
# ANALYSIS 1: Residual test
# Fit distinct_families ~ total_cgcs on all samples in matched_data,
# extract residuals, compare cases vs controls
# ─────────────────────────────────────────────────────────────────────────────

cat("\n=== ANALYSIS 1: RESIDUAL TEST ===\n\n")

# Fit on all matched samples (cases + controls)
lm_fit <- lm(distinct_cazyme_families ~ total_cgcs, data = matched_data)
cat("Regression: distinct_cazyme_families ~ total_cgcs\n")
cat(sprintf("  Slope: %.4f families per CGC\n", coef(lm_fit)["total_cgcs"]))
cat(sprintf("  Intercept: %.2f\n", coef(lm_fit)["(Intercept)"]))
cat(sprintf("  R²: %.3f\n\n", summary(lm_fit)$r.squared))

matched_data$residual_families <- residuals(lm_fit)

cat("Residuals by group (positive = more families than expected):\n")
cat(sprintf("  Cases (expanders):   mean=%.3f, median=%.3f\n",
    mean(matched_data$residual_families[matched_data$is_case]),
    median(matched_data$residual_families[matched_data$is_case])))
cat(sprintf("  Controls:            mean=%.3f, median=%.3f\n",
    mean(matched_data$residual_families[!matched_data$is_case]),
    median(matched_data$residual_families[!matched_data$is_case])))

# Test: are expander residuals significantly different from controls?
resid_model <- clogit(is_case ~ residual_families + strata(match_id), data = matched_data)
resid_coef  <- coef(resid_model)[1]
resid_se    <- sqrt(vcov(resid_model)[1,1])
resid_p     <- summary(resid_model)$coefficients[1, "Pr(>|z|)"]
resid_iqr   <- IQR(matched_data$residual_families)
resid_or    <- exp(resid_coef * resid_iqr)
resid_ci_lo <- exp((resid_coef - 1.96 * resid_se) * resid_iqr)
resid_ci_hi <- exp((resid_coef + 1.96 * resid_se) * resid_iqr)

cat(sprintf("\nConditional logistic regression on residuals:\n"))
cat(sprintf("  OR per IQR=%.2f: %.3f (%.3f-%.3f), p=%.4f\n",
    resid_iqr, resid_or, resid_ci_lo, resid_ci_hi, resid_p))

if (resid_or < 1) {
  cat("  -> Expanders have FEWER families than expected for their CGC count\n")
  cat("     (family loss exceeds what proportional loss predicts)\n")
} else {
  cat("  -> Expanders have MORE families than expected for their CGC count\n")
  cat("     (family diversity is preserved better than proportional loss predicts)\n")
}

# Scatter plot: distinct families vs total CGCs, coloured by case status
p1 <- ggplot(matched_data, aes(x = total_cgcs, y = distinct_cazyme_families,
                                color = is_case, shape = is_case)) +
  geom_point(alpha = 0.6, size = 1.8) +
  geom_smooth(method = "lm", se = TRUE, aes(group = 1),
              color = "gray40", linewidth = 0.8) +
  scale_color_manual(values = c("FALSE" = "steelblue", "TRUE" = "#e15454"),
                     labels = c("FALSE" = "Control", "TRUE" = "Expander")) +
  scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 17),
                     labels = c("FALSE" = "Control", "TRUE" = "Expander")) +
  labs(x = "Total CGCs per metagenome", y = "Distinct catabolic CAZyme families",
       color = NULL, shape = NULL,
       title = "Family richness vs CGC count",
       subtitle = sprintf("Slope = %.3f families/CGC, R²=%.2f",
                          coef(lm_fit)["total_cgcs"], summary(lm_fit)$r.squared)) +
  theme_classic(base_size = 12) +
  theme(legend.position = c(0.85, 0.15))

ggsave("document/plots/families_vs_cgcs_scatter.pdf", p1, width = 6, height = 5)
cat("\nScatter plot saved to: document/plots/families_vs_cgcs_scatter.pdf\n")

# Residual distribution plot
p2 <- ggplot(matched_data, aes(x = residual_families, fill = is_case)) +
  geom_density(alpha = 0.5, color = NA) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray40") +
  scale_fill_manual(values = c("FALSE" = "steelblue", "TRUE" = "#e15454"),
                    labels = c("FALSE" = "Control", "TRUE" = "Expander")) +
  labs(x = "Residual distinct families (observed − expected given CGC count)",
       y = "Density", fill = NULL,
       title = "Deviation from expected family richness",
       subtitle = sprintf("OR per IQR=%.3f, p=%.4f", resid_or, resid_p)) +
  theme_classic(base_size = 12) +
  theme(legend.position = c(0.85, 0.85))

ggsave("document/plots/family_residuals.pdf", p2, width = 6, height = 4)
cat("Residual plot saved to: document/plots/family_residuals.pdf\n")

# ─────────────────────────────────────────────────────────────────────────────
# ANALYSIS 2: Per-family prevalence comparison
# For each catabolic family, test prevalence (≥1 CGC present) in cases vs controls
# using conditional logistic regression within matched strata
# ─────────────────────────────────────────────────────────────────────────────

cat("\n=== ANALYSIS 2: PER-FAMILY PREVALENCE ===\n\n")

# Need family-level presence/absence per sample — load from catabolic_fams
# (saved in metrics_corrected_analysis.RData by verify_qmd_seed42.R)
cat("Building per-sample family presence/absence matrix...\n")

family_presence <- catabolic_fams %>%
  select(sample, cazyme_fam) %>%
  distinct() %>%
  rename(SampleID = sample)

# Restrict to families present in at least 10% of matched samples (for power)
n_matched <- n_distinct(matched_data$SampleID)
prevalent_families <- family_presence %>%
  filter(SampleID %in% matched_data$SampleID) %>%
  group_by(cazyme_fam) %>%
  summarise(n_samples = n(), prevalence = n() / n_matched, .groups = "drop") %>%
  filter(prevalence >= 0.10) %>%
  arrange(desc(prevalence))

cat(sprintf("Families present in >=10%% of matched samples: %d\n", nrow(prevalent_families)))

# Join presence/absence into matched_data for each family
matched_with_families <- matched_data %>%
  select(SampleID, match_id, is_case, total_cgcs) %>%
  left_join(family_presence, by = "SampleID", relationship = "many-to-many")

# Test each family
family_results <- data.frame()

for (fam in prevalent_families$cazyme_fam) {
  fam_data <- matched_data %>%
    select(SampleID, match_id, is_case) %>%
    mutate(present = SampleID %in% family_presence$SampleID[family_presence$cazyme_fam == fam])

  # Skip strata where all samples have the same value (no informative pairs)
  informative <- fam_data %>%
    group_by(match_id) %>%
    summarise(var = var(as.integer(present)), .groups = "drop") %>%
    filter(var > 0)

  if (nrow(informative) < 5) next

  fam_data_inf <- fam_data %>% filter(match_id %in% informative$match_id)

  tryCatch({
    model <- clogit(is_case ~ present + strata(match_id), data = fam_data_inf)
    p_val <- summary(model)$coefficients[1, "Pr(>|z|)"]
    or    <- exp(coef(model)[1])
    ci_lo <- exp(confint(model)[1, 1])
    ci_hi <- exp(confint(model)[1, 2])

    prev_cases    <- mean(fam_data$present[fam_data$is_case])
    prev_controls <- mean(fam_data$present[!fam_data$is_case])

    family_results <- rbind(family_results, data.frame(
      family = fam,
      prev_cases = prev_cases,
      prev_controls = prev_controls,
      or = or, ci_lo = ci_lo, ci_hi = ci_hi, p_value = p_val
    ))
  }, error = function(e) NULL)
}

# Adjust p-values
family_results <- family_results %>%
  mutate(p_adj = p.adjust(p_value, method = "fdr")) %>%
  arrange(p_value)

cat(sprintf("\nFamilies tested: %d\n", nrow(family_results)))
cat(sprintf("Significant (FDR < 0.20): %d\n", sum(family_results$p_adj < 0.20, na.rm = TRUE)))
cat(sprintf("Nominally significant (p < 0.05): %d\n", sum(family_results$p_value < 0.05, na.rm = TRUE)))

cat("\nTop 20 families by p-value:\n")
print(family_results %>%
  select(family, prev_cases, prev_controls, or, ci_lo, ci_hi, p_value, p_adj) %>%
  mutate(across(c(prev_cases, prev_controls), ~round(.x, 3)),
         across(c(or, ci_lo, ci_hi), ~round(.x, 3)),
         across(c(p_value, p_adj), ~round(.x, 4))) %>%
  head(20), row.names = FALSE)

# Forest plot of top 20 families
top_fams <- family_results %>%
  head(20) %>%
  mutate(
    label = sprintf("%s\n(%.0f%% vs %.0f%%)", family,
                    prev_cases * 100, prev_controls * 100),
    sig = p_adj < 0.20
  ) %>%
  arrange(or)

p3 <- ggplot(top_fams, aes(x = or, y = reorder(family, or),
                             color = sig, shape = sig)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "gray50") +
  geom_pointrange(aes(xmin = ci_lo, xmax = ci_hi), size = 0.5, linewidth = 0.8) +
  scale_color_manual(values = c("TRUE" = "#e15454", "FALSE" = "gray50"),
                     labels = c("TRUE" = "FDR<0.20", "FALSE" = "ns")) +
  scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1),
                     labels = c("TRUE" = "FDR<0.20", "FALSE" = "ns")) +
  labs(x = "OR for expansion (presence of family)", y = NULL,
       color = NULL, shape = NULL,
       title = "Per-family prevalence in expanders vs controls",
       subtitle = "OR < 1 = family less prevalent in expanders (protective)") +
  theme_classic(base_size = 11) +
  theme(legend.position = c(0.85, 0.15))

ggsave("document/plots/per_family_prevalence.pdf", p3, width = 7, height = 7)
cat("\nForest plot saved to: document/plots/per_family_prevalence.pdf\n")

# Save full results
write_csv(family_results,
  "analyses/bacteroides_pul/metagenome_pul_summary/per_family_prevalence_results.csv")
cat("Full results saved to: analyses/bacteroides_pul/metagenome_pul_summary/per_family_prevalence_results.csv\n")
