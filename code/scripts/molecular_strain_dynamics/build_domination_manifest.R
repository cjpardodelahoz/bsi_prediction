#!/usr/bin/env Rscript
# Phase A: Build Enterococcus domination manifest and metagenome sample list
# Output:
#   analyses/molecular_strain_dynamics/domination_manifest.csv
#   analyses/molecular_strain_dynamics/metagenome_samples_gtpro.tsv

suppressMessages(library(tidyverse))
source("code/rfunctions/data_helpers.r")

# ── 1. 16S data ──────────────────────────────────────────────────────────────
cat("Loading 16S genus-level data...\n")
tblrel_genus_meta <- prep_taxa_counts("genus")
cat("  Loaded:", nrow(tblrel_genus_meta), "sample-rows,", 
    length(unique(tblrel_genus_meta$PatientID)), "patients\n")

# ── 2. Single-HCT patients ────────────────────────────────────────────────────
tblhctmeta <- suppressMessages(read_csv("data/tblhctmeta.csv"))
single_hct_patients <- tblhctmeta %>%
    group_by(PatientID) %>%
    filter(n() == 1) %>%
    pull(PatientID)
cat("  Single-HCT patients:", length(single_hct_patients), "\n")

# ── 3. Clinical neutropenia status per sample ────────────────────────────────
load("analyses/processed_data/tblpatientday_clinical.RData")
neutropenia_days <- tblpatientday_clinical %>%
    filter(Status %in% c("NeutropeniaStart", "Neutropenia",
                         "TransitionToEngraftment", "Engraftment")) %>%
    select(PatientID, DayRelativeToNearestHCT) %>%
    mutate(DayRelativeToNearestHCT = as.numeric(as.character(DayRelativeToNearestHCT)),
           in_neutropenia = TRUE)

# ── 4. Domination episodes ────────────────────────────────────────────────────
# Threshold: Enterococcus_abund >= 0.30 during day -2 to +30
dominated_samples <- tblrel_genus_meta %>%
    filter(
        PatientID %in% single_hct_patients,
        Enterococcus_abund >= 0.30,
        DayRelativeToNearestHCT >= -2,
        DayRelativeToNearestHCT <= 30
    ) %>%
    left_join(neutropenia_days, by = c("PatientID", "DayRelativeToNearestHCT")) %>%
    mutate(in_neutropenia = replace_na(in_neutropenia, FALSE))

cat("Dominated samples (>=30% Enterococcus, day -2 to +30):", nrow(dominated_samples), "\n")
cat("Dominated patients:", length(unique(dominated_samples$PatientID)), "\n")
cat("  ...of which in neutropenia window:",
    dominated_samples %>% filter(in_neutropenia) %>% pull(PatientID) %>% n_distinct(), "\n")

# ── 5. Save domination manifest ───────────────────────────────────────────────
domination_manifest <- dominated_samples %>%
    select(Sample, PatientID, DayRelativeToNearestHCT, Enterococcus_abund,
           Enterococcus_infection, in_neutropenia) %>%
    arrange(PatientID, DayRelativeToNearestHCT)

write_csv(domination_manifest,
          "analyses/molecular_strain_dynamics/domination_manifest.csv")
cat("Saved domination_manifest.csv\n")

# ── 6. Metagenome samples for GT-Pro ─────────────────────────────────────────
# For each dominated patient, get ALL their metagenome samples (broad window,
# day -30 to +60) for strain-dynamics tracking
dominated_patients <- unique(dominated_samples$PatientID)

# Load FASTQ path cross-reference (all 2077 samples)
# sample_id column uses ['SampleID'] bracket notation — strip to plain ID
all_paths <- read_tsv(
    "misc_files/enterococcus_diversity/all_target_samples_paths.txt",
    show_col_types = FALSE
) %>%
    rename(sample_id = `targets.sample.identifier`, fq1 = results.fq1, fq2 = results.fq2) %>%
    mutate(sample_id = str_replace_all(sample_id, "\\[['\"](.*)['\"]\\]", "\\1"))
cat("FASTQ path catalog:", nrow(all_paths), "samples\n")

# Get 16S metadata to know DayRelativeToNearestHCT for each metagenome sample
# (all 16S samples from dominated patients, broad window)
patient_timeseries <- tblrel_genus_meta %>%
    filter(PatientID %in% dominated_patients,
           DayRelativeToNearestHCT >= -30,
           DayRelativeToNearestHCT <= 60) %>%
    select(Sample, PatientID, DayRelativeToNearestHCT, Enterococcus_abund) %>%
    left_join(neutropenia_days, by = c("PatientID", "DayRelativeToNearestHCT")) %>%
    mutate(in_neutropenia = replace_na(in_neutropenia, FALSE),
           dominated = Enterococcus_abund >= 0.30) %>%
    arrange(PatientID, DayRelativeToNearestHCT)

# Cross-reference with metagenome paths
gtpro_samples <- patient_timeseries %>%
    inner_join(all_paths, by = c("Sample" = "sample_id")) %>%
    select(PatientID, Sample, DayRelativeToNearestHCT, Enterococcus_abund,
           dominated, in_neutropenia, fq1, fq2) %>%
    arrange(PatientID, DayRelativeToNearestHCT)

cat("Metagenome samples with paths for GT-Pro:", nrow(gtpro_samples), "\n")
cat("  Patients with >=1 metagenome sample:", n_distinct(gtpro_samples$PatientID), "\n")
cat("  Patients with >=2 metagenome samples:",
    gtpro_samples %>% count(PatientID) %>% filter(n >= 2) %>% nrow(), "\n")

write_tsv(gtpro_samples,
          "analyses/molecular_strain_dynamics/metagenome_samples_gtpro.tsv")
cat("Saved metagenome_samples_gtpro.tsv\n")

# ── 7. Summary table ──────────────────────────────────────────────────────────
summary_tbl <- gtpro_samples %>%
    group_by(PatientID) %>%
    summarise(
        n_metagenomes    = n(),
        n_dominated      = sum(dominated),
        n_in_neutropenia = sum(in_neutropenia),
        day_first        = min(DayRelativeToNearestHCT),
        day_last         = max(DayRelativeToNearestHCT),
        max_efaecalis    = max(Enterococcus_abund)
    ) %>%
    arrange(desc(n_dominated))

cat("\nTop patients by number of dominated metagenome samples:\n")
print(head(summary_tbl, 20), n = 20)

write_csv(summary_tbl,
          "analyses/molecular_strain_dynamics/patient_summary.csv")
cat("Saved patient_summary.csv\n")
