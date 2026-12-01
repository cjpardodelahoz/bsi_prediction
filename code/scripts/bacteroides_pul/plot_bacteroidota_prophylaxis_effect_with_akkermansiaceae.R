#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
  library(lme4)
  library(broom.mixed)
})

source("code/rfunctions/data_helpers.r")

load("analyses/processed_data/tblpatientday_clinical.RData")
tblpatientday_clinical$DayRelativeToNearestHCT <- as.numeric(as.character(tblpatientday_clinical$DayRelativeToNearestHCT))

tblrel_family_meta <- prep_taxa_counts("family")

family_order_with_akkermansiaceae <- c(
  "Prevotellaceae", "Bacteroidaceae", "Tannerellaceae", "Rikenellaceae",
  "Barnesiellaceae", "Marinifilaceae", "Dysgonomonadaceae", "Akkermansiaceae"
)
abund_cols <- paste0(family_order_with_akkermansiaceae, "_abund")
missing_cols <- setdiff(abund_cols, names(tblrel_family_meta))
if (length(missing_cols) > 0) {
  stop("Missing abundance columns: ", paste(missing_cols, collapse = ", "))
}

quin_start <- tblpatientday_clinical %>%
  filter(quinolones == 1 & between(DayRelativeToNearestHCT, -10, 0)) %>%
  group_by(PatientID) %>%
  summarise(first_quin_day = min(DayRelativeToNearestHCT, na.rm = TRUE), .groups = "drop")

tbl_prevalence <- tblrel_family_meta %>%
  filter(DayRelativeToNearestHCT <= 30) %>%
  left_join(
    tblpatientday_clinical %>% select(PatientID, DayRelativeToNearestHCT, quinolones),
    by = c("PatientID", "DayRelativeToNearestHCT")
  ) %>%
  left_join(quin_start, by = "PatientID") %>%
  mutate(
    prophylaxis_status = case_when(
      is.na(first_quin_day) ~ "pre",
      DayRelativeToNearestHCT < first_quin_day ~ "pre",
      DayRelativeToNearestHCT >= (first_quin_day + 1) ~ "post",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(prophylaxis_status) & prophylaxis_status %in% c("pre", "post"))
tbl_prevalence$prophylaxis_status <- factor(tbl_prevalence$prophylaxis_status, levels = c("pre", "post"))

for (family_name in family_order_with_akkermansiaceae) {
  abundance_col <- paste0(family_name, "_abund")
  prevalence_col <- paste0(family_name, "_prev")
  tbl_prevalence[[prevalence_col]] <- as.integer(tbl_prevalence[[abundance_col]] >= 0.001)
}

prevalence_results <- lapply(family_order_with_akkermansiaceae, function(family_name) {
  prevalence_col <- paste0(family_name, "_prev")
  model_data <- tbl_prevalence %>%
    filter(!is.na(.data[[prevalence_col]]), !is.na(prophylaxis_status))
  model <- glmer(
    formula = as.formula(paste(prevalence_col, "~ prophylaxis_status + (1|PatientID)")),
    data = model_data,
    family = binomial
  )
  broom.mixed::tidy(model, effects = "fixed", conf.int = TRUE) %>%
    filter(term == "prophylaxis_statuspost") %>%
    mutate(family = family_name)
})
prevalence_effects <- bind_rows(prevalence_results)

plot_obj <- ggplot(prevalence_effects,
                   aes(x = factor(family, levels = family_order_with_akkermansiaceae),
                       y = estimate, ymin = conf.low, ymax = conf.high)) +
  geom_pointrange(size = 0.3) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  labs(
    x = "Family",
    y = "Effect of prophylaxis on detection (>0.1%)"
  ) +
  custom_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

dir.create("document/plots", showWarnings = FALSE, recursive = TRUE)
ggsave("document/plots/bacteroidota_prophylaxis_effect_with_akkermansiaceae.pdf",
       plot_obj, width = 4.5, height = 5)

patient_medians <- tbl_prevalence %>%
  filter(prophylaxis_status == "post") %>%
  select(PatientID, Bacteroidaceae_abund, Akkermansiaceae_abund) %>%
  group_by(PatientID) %>%
  summarise(
    Bacteroidaceae = median(Bacteroidaceae_abund, na.rm = TRUE),
    Akkermansiaceae = median(Akkermansiaceae_abund, na.rm = TRUE),
    .groups = "drop"
  )

wilcox_result <- wilcox.test(
  patient_medians$Bacteroidaceae,
  patient_medians$Akkermansiaceae,
  paired = TRUE,
  alternative = "greater",
  exact = FALSE
)

wilcox_summary <- tibble(
  comparison = "Bacteroidaceae > Akkermansiaceae",
  alternative = "paired one-sided Wilcoxon signed-rank",
  n_patients = nrow(patient_medians),
  median_bacteroidaceae = median(patient_medians$Bacteroidaceae),
  median_akkermansiaceae = median(patient_medians$Akkermansiaceae),
  positive_bacteroidaceae = sum(patient_medians$Bacteroidaceae > 0),
  positive_akkermansiaceae = sum(patient_medians$Akkermansiaceae > 0),
  statistic = unname(wilcox_result$statistic),
  p_value = wilcox_result$p.value
)

dir.create("analyses/bacteroides_pul", showWarnings = FALSE, recursive = TRUE)
write_csv(wilcox_summary, "analyses/bacteroides_pul/bacteroidaceae_vs_akkermansiaceae_post_quinolone_wilcox.csv")

cat("Wrote document/plots/bacteroidota_prophylaxis_effect_with_akkermansiaceae.pdf\n")
cat("Wrote analyses/bacteroides_pul/bacteroidaceae_vs_akkermansiaceae_post_quinolone_wilcox.csv\n")
print(prevalence_effects %>% select(family, estimate, conf.low, conf.high, p.value))
print(wilcox_summary)