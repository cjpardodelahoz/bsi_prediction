#!/usr/bin/env Rscript
# Collect StrainFacts results, join to 16S metadata, and produce final tables
# Output:
#   analyses/molecular_strain_dynamics/strain_dynamics_combined.csv

suppressMessages(library(tidyverse))

PROJ <- "/data1/xavierj/carlos/bsi_prediction"
SFACTS_DIR <- file.path(PROJ, "analyses/molecular_strain_dynamics/strainfacts/results")
MGEN_TSV <- file.path(PROJ, "analyses/molecular_strain_dynamics/metagenome_samples_gtpro.tsv")
ST_INV <- file.path(PROJ, "analyses/molecular_strain_dynamics/patient_st_inventory.csv")
PATIENTS_TSV <- file.path(PROJ, "analyses/molecular_strain_dynamics/strainfacts/patients_for_sfacts.tsv")

# ── 1. Load metadata ──────────────────────────────────────────────────────────
mgen_meta <- read_tsv(MGEN_TSV, show_col_types = FALSE)
st_inv <- read_csv(ST_INV, show_col_types = FALSE)
patients_sfacts <- read_tsv(PATIENTS_TSV, show_col_types = FALSE)

cat("Patients processed by StrainFacts:", nrow(patients_sfacts), "\n")

# ── 2. Load community (strain proportions) results ────────────────────────────
comm_files <- list.files(SFACTS_DIR, pattern = "\\.comm\\.tsv$", full.names = TRUE)
cat("Community result files found:", length(comm_files), "\n")

if (length(comm_files) == 0) {
    stop("No StrainFacts community files found. Check that StrainFacts jobs completed.")
}

all_comm <- map_dfr(comm_files, function(f) {
    patient_id <- str_remove(basename(f), "\\.comm\\.tsv$")
    df <- read_tsv(f, show_col_types = FALSE)
    # Expected cols: sample_id, strain, communities (proportion)
    df %>% mutate(PatientID = patient_id)
})

cat("Total community rows:", nrow(all_comm), "\n")

# ── 3. Join to metadata (DayRelativeToNearestHCT, dominated, in_neutropenia) ──
# The 'sample_id' in community files is the numeric index from StrainFacts
# We need to map back to actual sample names using the metagenotype matrix order
# Use patients_sfacts 'samples' column which has comma-separated sample IDs in order

sample_idx_map <- patients_sfacts %>%
    select(patient_id, samples) %>%
    mutate(samples = str_split(samples, ",")) %>%
    unnest(samples) %>%
    group_by(patient_id) %>%
    mutate(sample_idx = row_number() - 1) %>%   # 0-indexed to match StrainFacts
    ungroup() %>%
    rename(PatientID = patient_id, Sample = samples)

# Join community results to sample metadata
all_comm_meta <- all_comm %>%
    # 'sample' column in comm.tsv is 0-indexed integer
    rename(sample_idx = sample) %>%
    mutate(sample_idx = as.integer(sample_idx)) %>%
    left_join(sample_idx_map, by = c("PatientID", "sample_idx")) %>%
    left_join(mgen_meta %>% select(Sample, DayRelativeToNearestHCT,
                                    Enterococcus_abund, dominated, in_neutropenia),
              by = "Sample") %>%
    rename(strain_proportion = communities)

# ── 4. Save combined results ──────────────────────────────────────────────────
out <- all_comm_meta %>%
    select(PatientID, Sample, DayRelativeToNearestHCT,
           Enterococcus_abund, dominated, in_neutropenia,
           strain, strain_proportion) %>%
    arrange(PatientID, DayRelativeToNearestHCT, strain)

write_csv(out,
    file.path(PROJ, "analyses/molecular_strain_dynamics/strain_dynamics_combined.csv"))
cat("Saved strain_dynamics_combined.csv\n")

# ── 5. Summary: patients with strain switching ────────────────────────────────
strain_switch_summary <- all_comm_meta %>%
    filter(!is.na(DayRelativeToNearestHCT), strain_proportion > 0.1) %>%
    group_by(PatientID, DayRelativeToNearestHCT) %>%
    summarise(dominant_strain = strain[which.max(strain_proportion)],
              .groups = "drop") %>%
    group_by(PatientID) %>%
    summarise(
        n_timepoints = n(),
        n_dominant_strains = n_distinct(dominant_strain),
        strain_switch = n_distinct(dominant_strain) > 1,
        .groups = "drop"
    )

cat("\nPatients with strain switching:\n")
print(filter(strain_switch_summary, strain_switch), n = 20)

write_csv(strain_switch_summary,
    file.path(PROJ, "analyses/molecular_strain_dynamics/strain_switch_summary.csv"))
cat("Saved strain_switch_summary.csv\n")
