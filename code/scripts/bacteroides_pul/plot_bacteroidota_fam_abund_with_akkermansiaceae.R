#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
})

source("code/rfunctions/data_helpers.r")

load("analyses/processed_data/tblpatientday_clinical.RData")
tblpatientday_clinical$DayRelativeToNearestHCT <- as.numeric(as.character(tblpatientday_clinical$DayRelativeToNearestHCT))

tblrel_family_meta <- prep_taxa_counts("family")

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

family_order_with_akkermansiaceae <- c(
  "Bacteroidaceae", "Tannerellaceae", "Prevotellaceae", "Rikenellaceae",
  "Barnesiellaceae", "Marinifilaceae", "Dysgonomonadaceae", "Akkermansiaceae"
)
abund_cols <- paste0(family_order_with_akkermansiaceae, "_abund")
missing_cols <- setdiff(abund_cols, names(tbl_prevalence))
if (length(missing_cols) > 0) {
  stop("Missing abundance columns: ", paste(missing_cols, collapse = ", "))
}

patient_medians_with_akkermansiaceae <- tbl_prevalence %>%
  filter(prophylaxis_status == "post") %>%
  select(PatientID, all_of(abund_cols)) %>%
  pivot_longer(
    cols = ends_with("_abund"),
    names_to = "family",
    values_to = "abundance"
  ) %>%
  mutate(family = str_remove(family, "_abund$")) %>%
  group_by(PatientID, family) %>%
  summarise(median_abundance = median(abundance, na.rm = TRUE), .groups = "drop")

family_order_descending <- patient_medians_with_akkermansiaceae %>%
  group_by(family) %>%
  summarise(
    med = median(median_abundance, na.rm = TRUE),
    p75 = quantile(median_abundance, 0.75, na.rm = TRUE),
    mean_val = mean(median_abundance, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(med), desc(p75), desc(mean_val)) %>%
  pull(family)

plot_obj <- ggplot(patient_medians_with_akkermansiaceae,
  aes(x = factor(family, levels = family_order_descending),
      y = log10(median_abundance + 1e-5))) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, fill = "gray75") +
  geom_jitter(width = 0.2, alpha = 0.2, color = "gray20") +
  labs(
    x = "Family",
    y = "log10(median relative abundance per patient)"
  ) +
  custom_theme +
  theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))

dir.create("document/plots", showWarnings = FALSE, recursive = TRUE)
ggsave("document/plots/bacteroidota_fam_abund_with_akkermansiaceae.pdf", plot_obj, width = 10, height = 5)
ggsave("document/plots/bacteroidota_fam_abund_with_akkermansiaceae.png", plot_obj, width = 10, height = 5, dpi = 200)

summary_tbl <- patient_medians_with_akkermansiaceae %>%
  group_by(family) %>%
  summarise(n_patients = n(), median_of_patient_medians = median(median_abundance), .groups = "drop")

cat("Wrote document/plots/bacteroidota_fam_abund_with_akkermansiaceae.pdf\n")
cat(sprintf("Patient-family rows: %d | Patients: %d\n",
            nrow(patient_medians_with_akkermansiaceae),
            n_distinct(patient_medians_with_akkermansiaceae$PatientID)))
print(summary_tbl)