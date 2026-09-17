#!/usr/bin/env Rscript

# Extract and run the exact analysis code from bacteroides_pul.qmd
# Starting from compiled CGC and SignalP data through to final results
# Uses seed 42 with distinct() fix

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(survival)
})

# Helper functions from QMD
calculate_day_relative_to_nearest_hct <- function(patient_id, timepoint, hct_meta) {
  hct_dates <- hct_meta %>%
    filter(PatientID == patient_id) %>%
    pull(TimepointOfTransplant)
  
  if (length(hct_dates) == 0) return(NA_real_)
  
  nearest_hct <- hct_dates[which.min(abs(timepoint - hct_dates))]
  return(as.numeric(timepoint - nearest_hct))
}

prep_taxa_counts <- function(taxa_level) {
  counts_file <- paste0("data/tblcounts_", taxa_level, "_wide.csv")
  counts <- read_csv(counts_file, show_col_types = FALSE)
  counts_long <- counts %>%
    pivot_longer(cols = -1, names_to = "Sample", values_to = "count")
  taxa_col <- colnames(counts)[1]
  counts_long <- counts_long %>%
    rename(taxa = !!sym(taxa_col))
  totals <- counts_long %>%
    group_by(Sample) %>%
    summarise(total = sum(count))
  counts_rel <- counts_long %>%
    left_join(totals, by = "Sample") %>%
    mutate(abundance = count / total) %>%
    select(Sample, taxa, abundance) %>%
    pivot_wider(names_from = taxa, values_from = abundance, values_fill = 0) %>%
    rename_with(~paste0(., "_abund"), -Sample)
  return(counts_rel)
}

cat("=== GENERATING CGC METRICS FROM COMPILED DATA ===\n\n")

# Load CGC and SignalP data
cat("Loading compiled CGC and SignalP data...\n")
compiled_cgc <- fread("analyses/bacteroides_pul/metagenome_pul_summary/compiled_cgcs.tsv")
compiled_signalp <- fread("analyses/bacteroides_pul/metagenome_pul_summary/compiled_signalp.tsv") %>%
  separate(`# ID`, into = c("temp", "cgc", "protein_id"), sep = "\\|", remove = TRUE, extra = "drop") %>%
  select(sample, cgc, protein_id, Prediction)

# Join CGC and SignalP data, filter for CAZymes with signal peptides
cat("Filtering CAZymes with signal peptides...\n")
cazyme_genes <- compiled_cgc %>%
  filter(`Gene Type` == "CAZyme") %>%
  rename(CGC_ID = `CGC#`) %>%  # Use the original CGC# column
  left_join(
    select(compiled_signalp, sample, protein_id, Prediction),
    by = c("Protein ID" = "protein_id", "sample")
  ) %>%
  filter(Prediction != "OTHER", !is.na(Prediction))

# Filter out CGCs containing any GT (glycosyltransferases)
cat("Filtering out CGCs with glycosyltransferases...\n")
cgcs_with_gt <- cazyme_genes %>%
  filter(str_detect(`Gene Annotation`, "GT\\d+")) %>%
  select(sample, CGC_ID) %>%
  distinct()

cazyme_genes_no_gt <- cazyme_genes %>%
  anti_join(cgcs_with_gt, by = c("sample", "CGC_ID"))

# Extract CAZyme families for diversity metrics
cat("Extracting CAZyme families...\n")
cazyme_genes_with_fams <- cazyme_genes_no_gt %>%
  mutate(
    cazyme_fam = str_extract_all(`Gene Annotation`, "G[HT]\\d+|PL\\d+|CE\\d+|CBM\\d+|AA\\d+")
  ) %>%
  unnest(cazyme_fam) %>%
  filter(!is.na(cazyme_fam), cazyme_fam != "")

# Filter to catabolic families only (GH, PL, CE) for diversity calculations
cat("Filtering to catabolic families (GH, PL, CE)...\n")
catabolic_fams <- cazyme_genes_with_fams %>%
  filter(str_detect(cazyme_fam, "^(GH|PL|CE)"))

# Calculate Shannon diversity per sample (catabolic families only)
cat("Calculating Shannon diversity...\n")
shannon_diversity <- catabolic_fams %>%
  group_by(sample, cazyme_fam) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(sample) %>%
  mutate(
    prop = count / sum(count),
    shannon_term = -prop * log(prop)
  ) %>%
  summarise(
    cazyme_shannon = sum(shannon_term),
    distinct_cazyme_families = n_distinct(cazyme_fam)
  )

# Count specific catabolic CAZyme classes
cat("Counting CAZyme family classes...\n")
gh_counts <- catabolic_fams %>%
  filter(str_detect(cazyme_fam, "^GH")) %>%
  group_by(sample) %>%
  summarise(gh_families = n_distinct(cazyme_fam))

pl_counts <- catabolic_fams %>%
  filter(str_detect(cazyme_fam, "^PL")) %>%
  group_by(sample) %>%
  summarise(pl_families = n_distinct(cazyme_fam))

ce_counts <- catabolic_fams %>%
  filter(str_detect(cazyme_fam, "^CE")) %>%
  group_by(sample) %>%
  summarise(ce_families = n_distinct(cazyme_fam))

# Get total CGCs per sample
cat("Counting total CGCs per sample...\n")
total_cgcs_per_sample <- cazyme_genes_no_gt %>%
  group_by(sample) %>%
  summarise(total_cgcs = n_distinct(CGC_ID))

# Compute Hurlbert rarefied distinct families at target depth
# E(S_n) = sum_i [ 1 - C(N - n_i, n) / C(N, n) ]
# where N = total CGCs, n_i = CGC count per family, n = rarefaction depth
# Using log-scale to avoid integer overflow in combinatorics
cat("Computing Hurlbert rarefied distinct families...\n")

# Build per-sample CGC counts per catabolic family
cgc_per_family <- catabolic_fams %>%
  group_by(sample) %>%
  mutate(N = n_distinct(CGC_ID)) %>%
  group_by(sample, cazyme_fam, N) %>%
  summarise(n_i = n_distinct(CGC_ID), .groups = "drop")

hurlbert_rarefied <- function(N, n_i_vec, n) {
  if (N < n) return(NA_real_)
  # log C(N - n_i, n) - log C(N, n) for each family
  log_denom <- lchoose(N, n)
  terms <- sapply(n_i_vec, function(ni) {
    if (N - ni < n) return(1.0)   # all draws must include this family
    1 - exp(lchoose(N - ni, n) - log_denom)
  })
  sum(terms)
}

rarefaction_depth <- as.integer(median(total_cgcs_per_sample$total_cgcs[
  total_cgcs_per_sample$sample %in% (total_cgcs_per_sample %>%
    filter(total_cgcs == min(total_cgcs)) %>% pull(sample))
]))
# Use the median CGC count of the lower half as a stable rarefaction depth
rarefaction_depth <- as.integer(quantile(total_cgcs_per_sample$total_cgcs, 0.25))
cat(sprintf("Rarefaction depth (25th percentile of all samples): %d CGCs\n", rarefaction_depth))

rarefied_families <- cgc_per_family %>%
  group_by(sample) %>%
  summarise(
    N = first(N),
    rarefied_distinct_families = hurlbert_rarefied(first(N), n_i, rarefaction_depth),
    .groups = "drop"
  ) %>%
  select(sample, rarefied_distinct_families)

# Load Bacteroidetes abundance
cat("Loading phylum abundance data...\n")
tblrel_phylum <- prep_taxa_counts("phylum")

bacteroides_abund <- tblrel_phylum %>%
  select(Sample, Bacteroidetes_abund) %>%
  rename(sample = Sample)

# Combine all metrics
cat("Combining all metrics...\n")
all_metrics <- total_cgcs_per_sample %>%
  left_join(shannon_diversity, by = "sample") %>%
  left_join(gh_counts, by = "sample") %>%
  left_join(pl_counts, by = "sample") %>%
  left_join(ce_counts, by = "sample") %>%
  left_join(bacteroides_abund, by = "sample") %>%
  mutate(
    gh_families = replace_na(gh_families, 0),
    pl_families = replace_na(pl_families, 0),
    ce_families = replace_na(ce_families, 0),
    functional_diversity = distinct_cazyme_families / total_cgcs,
    cgcs_per_bacteroides = total_cgcs / (Bacteroidetes_abund + 0.01)
  ) %>%
  left_join(rarefied_families, by = "sample")

cat("Metrics generated for", nrow(all_metrics), "samples\n\n")

cat("=== RUNNING MATCHED CASE-CONTROL ANALYSIS (seed 42, with distinct()) ===\n\n")

# Load clinical data
load("analyses/processed_data/tblpatientday_clinical.RData")
tblpatientday_clinical$DayRelativeToNearestHCT <- as.numeric(as.character(tblpatientday_clinical$DayRelativeToNearestHCT))

tblhctmeta <- suppressMessages(read_csv("data/tblhctmeta.csv"))
tblASVsamples <- suppressMessages(read_csv("data/tblASVsamples.csv"))

# Load additional WBC data source
tblwbc <- suppressMessages(read_csv("data/tblwbc.csv")) %>%
  filter(BloodCellType == "WBCtotal") %>%
  mutate(
    # Convert "<0.1" strings to numeric 0.1
    WBCtotal_wbc = case_when(
      str_detect(Value, "^<") ~ 0.1,
      Value == "0" ~ 0,
      TRUE ~ as.numeric(Value)
    )
  ) %>%
  group_by(PatientID, DayRelativeToNearestHCT) %>%
  summarise(WBCtotal_wbc = min(WBCtotal_wbc, na.rm = TRUE), .groups = "drop")  # Take min if duplicates

# Join CGC metrics with metadata
samples_with_data <- all_metrics %>%
  rename(SampleID = sample) %>%
  inner_join(tblASVsamples %>% select(SampleID, PatientID, Timepoint) %>% distinct(), by = "SampleID") %>%
  rowwise() %>%
  mutate(DayRelativeToNearestHCT = calculate_day_relative_to_nearest_hct(PatientID, Timepoint, tblhctmeta)) %>%
  ungroup() %>%
  left_join(tblrel_phylum %>% select(Sample, Proteobacteria_abund), by = c("SampleID" = "Sample"))

# FIRST: Filter to peri-HCT window (-20 to +30 days) before clinical phase assignment
samples_in_window <- samples_with_data %>%
  filter(DayRelativeToNearestHCT >= -20,
         DayRelativeToNearestHCT <= 30)

cat("Samples in peri-HCT window (-20 to +30):", nrow(samples_in_window), "\n")

# Join with clinical data to get Status and WBCtotal
samples_with_clinical <- samples_in_window %>%
  left_join(
    tblpatientday_clinical %>% 
      select(PatientID, DayRelativeToNearestHCT, Status, WBCtotal) %>%
      distinct(),
    by = c("PatientID", "DayRelativeToNearestHCT")
  ) %>%
  # Supplement WBCtotal from tblwbc.csv if missing
  left_join(tblwbc, by = c("PatientID", "DayRelativeToNearestHCT")) %>%
  mutate(WBCtotal = coalesce(WBCtotal, WBCtotal_wbc)) %>%
  select(-WBCtotal_wbc) %>%
  mutate(
    # Recode clinical_phase based on Status and WBCtotal
    clinical_phase = case_when(
      # Recode specific Status values
      Status == "NeutropeniaStart" ~ "Neutropenia",
      Status == "Engraftment" ~ "PostEngraftment",
      Status == "TransitionToEngraftment" ~ "Neutropenia",
      # NA Status but WBCtotal < 0.5 → Neutropenia
      is.na(Status) & !is.na(WBCtotal) & WBCtotal < 0.5 ~ "Neutropenia",
      # NA Status but WBCtotal >= 0.5 and day < 0 → PreNeutropenia
      is.na(Status) & !is.na(WBCtotal) & WBCtotal >= 0.5 & DayRelativeToNearestHCT < 0 ~ "PreNeutropenia",
      # Use Status as clinical_phase for other cases
      !is.na(Status) ~ Status,
      # Fallback for remaining NAs: only pre-HCT samples
      is.na(Status) & DayRelativeToNearestHCT < 0 ~ "PreNeutropenia",
      # All other NAs will be excluded
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(clinical_phase))  # Exclude samples with unresolvable clinical phase

cat("Samples after clinical phase assignment:", nrow(samples_with_clinical), "\n")

# Define expansion cases using FULL timeline (to detect expansions occurring any time)
# but select only pre-expansion samples that fall within the peri-HCT window
expansion_patients_full <- samples_with_data %>%
  group_by(PatientID) %>%
  arrange(DayRelativeToNearestHCT) %>%
  mutate(
    very_low_proteo = Proteobacteria_abund < 0.01,
    high_proteo = Proteobacteria_abund > 0.10,
    ever_very_low = any(very_low_proteo),
    ever_high = any(high_proteo)
  ) %>%
  filter(ever_very_low & ever_high) %>%
  mutate(expansion_occurred = cumsum(high_proteo) > 0 & cummax(very_low_proteo) == 1) %>%
  filter(!expansion_occurred, very_low_proteo) %>%
  slice_max(DayRelativeToNearestHCT, n = 1) %>%
  ungroup()

# Filter to pre-expansion samples that: 1) fall in window, AND 2) have valid clinical phase
patient_expansions <- expansion_patients_full %>%
  filter(SampleID %in% samples_with_clinical$SampleID) %>%
  left_join(
    samples_with_clinical %>% 
      select(SampleID, clinical_phase) %>%
      distinct(SampleID, .keep_all = TRUE),
    by = "SampleID"
  )

cat("Total expansion patients (across all time):", n_distinct(expansion_patients_full$PatientID), "\n")
cat("Cases with valid clinical phase:", nrow(patient_expansions), "\n")

# Controls: never expanded (across ALL timepoints), with ≥2 samples in window
never_expanded_patients <- samples_with_data %>%
  group_by(PatientID) %>%
  summarise(
    max_proteo = max(Proteobacteria_abund, na.rm = TRUE),
    n_samples_in_window = sum(DayRelativeToNearestHCT >= -20 & DayRelativeToNearestHCT <= 30)
  ) %>%
  filter(max_proteo <= 0.10, 
         n_samples_in_window >= 2,
         !PatientID %in% patient_expansions$PatientID) %>%
  pull(PatientID)

cat("Never-expanded control patients available:", length(never_expanded_patients), "\n\n")

# MATCHED CASE-CONTROL: Match on clinical_phase and days_from_hct (±7 days)
# Prevent both sample duplication (globally) AND patient duplication (within each stratum)
set.seed(42)
matched_pairs <- list()
used_controls <- character(0)  # Track used control SampleIDs globally to prevent sample reuse

for (i in 1:nrow(patient_expansions)) {
  case <- patient_expansions[i, ]
  
  # Find potential matches
  potential_matches <- samples_with_clinical %>%
    filter(
      PatientID %in% never_expanded_patients,
      Proteobacteria_abund < 0.01,
      clinical_phase == case$clinical_phase,
      abs(DayRelativeToNearestHCT - case$DayRelativeToNearestHCT) <= 7,
      !(SampleID %in% used_controls)  # Exclude already-used samples globally
    )
  
  # Select controls ensuring no patient appears twice within THIS stratum
  if (nrow(potential_matches) > 0) {
    selected_controls <- data.frame()
    patients_in_stratum <- case$PatientID  # Track patients within this stratum (includes case)
    
    # Try to select up to 4 unique patients as controls
    attempts <- 0
    while (nrow(selected_controls) < 4 && nrow(potential_matches) > 0 && attempts < 100) {
      # Filter out patients already in this stratum
      available <- potential_matches %>%
        filter(!(PatientID %in% patients_in_stratum))
      
      if (nrow(available) == 0) break
      
      # Pick one random control
      new_control <- available %>% slice_sample(n = 1)
      selected_controls <- bind_rows(selected_controls, new_control)
      patients_in_stratum <- c(patients_in_stratum, new_control$PatientID)
      
      # Remove this sample from potential matches
      potential_matches <- potential_matches %>% filter(SampleID != new_control$SampleID)
      attempts <- attempts + 1
    }
    
    if (nrow(selected_controls) > 0) {
      # Track used samples globally
      used_controls <- c(used_controls, selected_controls$SampleID)
      
      # Add match_id and is_case indicator
      matched_pairs[[i]] <- bind_rows(
        case %>% mutate(match_id = i, is_case = TRUE),
        selected_controls %>% mutate(match_id = i, is_case = FALSE)
      )
    }
  }
}

# Create matched dataset with strata
matched_data <- bind_rows(matched_pairs) %>%
  mutate(will_expand = is_case)

cat("=== MATCHED CASE-CONTROL RESULTS ===\n")
cat("Matched cases:", length(unique(matched_data$match_id[matched_data$is_case])), "\n")
cat("Total controls:", sum(!matched_data$is_case), "\n")
cat("Unique control samples:", length(unique(matched_data$SampleID[!matched_data$is_case])), "\n")
cat("Unique control patients:", length(unique(matched_data$PatientID[!matched_data$is_case])), "\n\n")

# Test metrics on MATCHED data using conditional logistic regression
metrics_to_test <- c("total_cgcs", "distinct_cazyme_families", "cazyme_shannon", 
                     "gh_families", "pl_families", "ce_families", "functional_diversity",
                     "rarefied_distinct_families")

cat("=== CONDITIONAL LOGISTIC REGRESSION RESULTS ===\n\n")

results_matched <- data.frame()

for (metric in metrics_to_test) {
  if (!(metric %in% names(matched_data))) next
  
  # Conditional logistic regression with strata by match_id
  formula_str <- paste0("is_case ~ ", metric, " + strata(match_id)")
  model <- clogit(as.formula(formula_str), data = matched_data)
  
  coef_val <- coef(model)[1]
  se_val <- sqrt(vcov(model)[1,1])
  p_val <- summary(model)$coefficients[1, "Pr(>|z|)"]
  
  # OR per IQR
  metric_iqr <- IQR(matched_data[[metric]], na.rm = TRUE)
  or_per_iqr <- exp(coef_val * metric_iqr)
  ci_lower_iqr <- exp((coef_val - 1.96 * se_val) * metric_iqr)
  ci_upper_iqr <- exp((coef_val + 1.96 * se_val) * metric_iqr)
  
  cat(sprintf("%-25s: OR=%.3f (%.3f-%.3f), p=%.4f %s\n",
              metric, or_per_iqr, ci_lower_iqr, ci_upper_iqr, p_val,
              ifelse(p_val < 0.05, "**", "")))
  
  results_matched <- rbind(results_matched, data.frame(
    metric = metric,
    p_value = p_val,
    or_per_iqr = or_per_iqr,
    ci_lower_iqr = ci_lower_iqr,
    ci_upper_iqr = ci_upper_iqr
  ))
}

cat("\n=== SUMMARY ===\n")
cat("Significant metrics (p<0.05):", sum(results_matched$p_value < 0.05), "of", nrow(results_matched), "\n")
cat("Protective (OR<1):", sum(results_matched$or_per_iqr < 1), "\n")
cat("Risk factors (OR>1):", sum(results_matched$or_per_iqr > 1), "\n")

# Save results as CSV
output_csv <- "analyses/bacteroides_pul/metagenome_pul_summary/cgc_expansion_results.csv"
write_csv(results_matched, output_csv)
cat("\nResults saved to:", output_csv, "\n")

# Save RData including catabolic_fams for downstream null test
save(matched_data, results_matched, patient_expansions, catabolic_fams,
     file = "analyses/bacteroides_pul/metagenome_pul_summary/metrics_corrected_analysis.RData")

# Create plot for selected metrics
cat("\n=== CREATING PLOT ===\n")

plot_data <- results_matched %>%
  filter(metric %in% c("total_cgcs", "distinct_cazyme_families", "functional_diversity")) %>%
  mutate(
    metric_label = case_when(
      metric == "total_cgcs" ~ "CGCs per metagenome",
      metric == "distinct_cazyme_families" ~ "No. of catabolic CAZyme families\nper metagenome",
      metric == "functional_diversity" ~ "Catabolic CAZyme families per CGC"
    ),
    metric_label = factor(metric_label, levels = c(
      "CGCs per metagenome",
      "No. of catabolic CAZyme families\nper metagenome",
      "Catabolic CAZyme families per CGC"
    ))
  )

library(ggplot2)

p <- ggplot(plot_data, aes(x = metric_label, y = or_per_iqr)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "gray50") +
  geom_pointrange(
    aes(ymin = ci_lower_iqr, ymax = ci_upper_iqr),
    size = 0.8,
    linewidth = 1,
    color = "steelblue"
  ) +
  labs(
    x = NULL,
    y = "Effect on Pseudomonadota expansion (OR)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(size = 10),
    axis.text.y = element_text(size = 10),
    axis.title.y = element_text(size = 11, face = "bold"),
    panel.grid.major.y = element_line(color = "gray90", linewidth = 0.3)
  ) +
  coord_flip()

output_pdf <- "document/plots/cgc_expansion_or_plot.pdf"
ggsave(output_pdf, p, width = 7, height = 4)

cat("Plot saved to:", output_pdf, "\n")
cat("\nScript location: verify_qmd_seed42.R\n")

# =============================================================================
# NULL DISTRIBUTION TEST: Is the functional_diversity increase in expanders
# a trivial consequence of lower CGC counts, or non-random?
#
# Approach: for each non-expander control sample, randomly subsample CGCs
# down to the median CGC count observed in expanders, compute functional_diversity,
# repeat 1000x. Compare observed expander values to this null distribution.
# =============================================================================

cat("\n=== NULL DISTRIBUTION TEST FOR FUNCTIONAL DIVERSITY ===\n\n")

# Build per-sample CGC → catabolic family mapping from raw data
# (one row per CGC × family combination; a CGC can have multiple families)
cgc_family_map <- catabolic_fams %>%
  select(sample, CGC_ID, cazyme_fam) %>%
  distinct()

# Control samples from matched analysis (non-expanders with CGC data)
control_samples <- matched_data %>%
  filter(!is_case) %>%
  pull(SampleID) %>%
  unique()

# Case samples
case_samples <- matched_data %>%
  filter(is_case) %>%
  pull(SampleID) %>%
  unique()

# Target CGC count: median of expander samples
target_n_cgcs <- median(matched_data$total_cgcs[matched_data$is_case], na.rm = TRUE)
cat(sprintf("Median total_cgcs in expanders (subsampling target): %.0f\n", target_n_cgcs))
cat(sprintf("Median total_cgcs in controls: %.0f\n",
    median(matched_data$total_cgcs[!matched_data$is_case], na.rm = TRUE)))
cat(sprintf("Observed median functional_diversity in expanders: %.4f\n",
    median(matched_data$functional_diversity[matched_data$is_case], na.rm = TRUE)))
cat(sprintf("Observed median functional_diversity in controls:  %.4f\n",
    median(matched_data$functional_diversity[!matched_data$is_case], na.rm = TRUE)))

# Identify controls that have enough CGCs to subsample
control_cgc_counts <- cgc_family_map %>%
  filter(sample %in% control_samples) %>%
  group_by(sample) %>%
  summarise(n_cgcs = n_distinct(CGC_ID), .groups = "drop") %>%
  filter(n_cgcs >= target_n_cgcs)

cat(sprintf("\nControl samples with >= %.0f CGCs (eligible for subsampling): %d of %d\n",
    target_n_cgcs, nrow(control_cgc_counts), length(control_samples)))

# For each eligible control sample, subsample CGCs 1000 times and compute functional_diversity
n_permutations <- 1000
set.seed(42)

null_fd_values <- numeric(0)

for (samp in control_cgc_counts$sample) {
  sample_cgcs <- cgc_family_map %>%
    filter(sample == samp)
  
  all_cgc_ids <- unique(sample_cgcs$CGC_ID)
  
  fd_iter <- replicate(n_permutations, {
    sampled_cgcs <- sample(all_cgc_ids, size = as.integer(target_n_cgcs), replace = FALSE)
    n_distinct_fams <- sample_cgcs %>%
      filter(CGC_ID %in% sampled_cgcs) %>%
      pull(cazyme_fam) %>%
      n_distinct()
    n_distinct_fams / target_n_cgcs
  })
  
  null_fd_values <- c(null_fd_values, fd_iter)
}

# Observed functional_diversity in expanders
observed_fd_expanders <- matched_data$functional_diversity[matched_data$is_case]
observed_fd_expanders <- observed_fd_expanders[!is.na(observed_fd_expanders)]

# Summary statistics
cat("\n=== NULL VS OBSERVED ===\n")
cat(sprintf("Null distribution (downsampled controls): mean=%.4f, median=%.4f, 95%% CI=[%.4f, %.4f]\n",
    mean(null_fd_values), median(null_fd_values),
    quantile(null_fd_values, 0.025), quantile(null_fd_values, 0.975)))
cat(sprintf("Observed expanders:                       mean=%.4f, median=%.4f\n",
    mean(observed_fd_expanders), median(observed_fd_expanders)))

# Empirical p-value: fraction of null values >= observed median
empirical_p <- mean(null_fd_values >= median(observed_fd_expanders))
cat(sprintf("\nEmpirical p-value (fraction of null >= observed median): %.4f\n", empirical_p))
if (empirical_p < 0.05) {
  cat("-> Observed functional_diversity in expanders exceeds null expectation (non-trivial)\n")
} else {
  cat("-> Observed functional_diversity in expanders is within null expectation (may be CGC-count driven)\n")
}

# Plot: null distribution vs observed expanders
null_plot_data <- data.frame(fd = null_fd_values, group = "Null\n(downsampled controls)")
obs_plot_data  <- data.frame(fd = observed_fd_expanders, group = "Observed\nexpanders")

fd_null_plot <- ggplot() +
  geom_density(data = null_plot_data, aes(x = fd), fill = "steelblue", alpha = 0.5, color = NA) +
  geom_vline(xintercept = median(observed_fd_expanders), color = "#e15454", linewidth = 1, linetype = "solid") +
  geom_vline(xintercept = quantile(null_fd_values, 0.975), color = "steelblue", linewidth = 0.8, linetype = "dashed") +
  annotate("text", x = median(observed_fd_expanders), y = Inf,
           label = sprintf("Observed\nmedian = %.3f", median(observed_fd_expanders)),
           color = "#e15454", vjust = 1.5, hjust = -0.05, size = 3.5) +
  annotate("text", x = quantile(null_fd_values, 0.975), y = Inf,
           label = sprintf("Null 97.5%%\n= %.3f", quantile(null_fd_values, 0.975)),
           color = "steelblue", vjust = 3.5, hjust = -0.05, size = 3.5) +
  labs(
    x = "Functional diversity (distinct catabolic families / CGCs)",
    y = "Density",
    title = "Null distribution of functional diversity under random CGC subsampling",
    subtitle = sprintf("Controls downsampled to median expander CGC count (N=%.0f); p=%.4f",
                       target_n_cgcs, empirical_p)
  ) +
  theme_classic(base_size = 12)

null_pdf <- "document/plots/functional_diversity_null_test.pdf"
ggsave(null_pdf, fd_null_plot, width = 7, height = 5)
cat(sprintf("\nNull test plot saved to: %s\n", null_pdf))
