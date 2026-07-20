#!/usr/bin/env Rscript
# Phase B: Build MAG strain table for dominated patients
# Output:
#   analyses/molecular_strain_dynamics/mag_strain_table.csv
#   analyses/molecular_strain_dynamics/patient_st_inventory.csv

suppressMessages(library(tidyverse))

# ── 1. Load domination manifest ───────────────────────────────────────────────
dominated_patients <- read_csv(
    "analyses/molecular_strain_dynamics/domination_manifest.csv",
    show_col_types = FALSE
) %>% pull(PatientID) %>% unique()
cat("Dominated patients:", length(dominated_patients), "\n")

# ── 2. Load & filter CheckM2 quality reports ──────────────────────────────────

# enterococcus_diversity (VAMB multi/single bins): Name col has no path/extension
qc1 <- read_tsv(
    "analyses/enterococcus_diversity/genomes/checkm2/quality_report.tsv",
    show_col_types = FALSE
) %>%
    select(Name, Completeness, Contamination) %>%
    filter(Completeness > 50, Contamination < 5) %>%
    mutate(source = "diversity1")

# enterococcus_diversity_II (ISABL1 bins)
qc2 <- read_tsv(
    "analyses/enterococcus_diversity_II/genomes/checkm2/isabl1/quality_report.tsv",
    show_col_types = FALSE
) %>%
    select(Name, Completeness, Contamination) %>%
    filter(Completeness > 50, Contamination < 5) %>%
    mutate(source = "diversity2")

cat("QC-passing bins — diversity1:", nrow(qc1), "diversity2:", nrow(qc2), "\n")

# ── 3. Load MLST data ─────────────────────────────────────────────────────────

# diversity1: no header, 3+ columns (path, species, ST, [alleles...])
mlst1 <- read_csv(
    "analyses/enterococcus_diversity/genomes/mlst/mlst_2002.csv",
    col_names = c("filepath", "species", "ST"),
    col_select = 1:3,
    show_col_types = FALSE
) %>%
    mutate(
        Name = tools::file_path_sans_ext(basename(filepath)),
        source = "diversity1"
    ) %>%
    select(Name, species, ST, source)

# diversity2: no header
mlst2 <- read_csv(
    "analyses/enterococcus_diversity_II/genomes/mlst/mlst_2002_isabl1.csv",
    col_names = c("filepath", "species", "ST"),
    col_select = 1:3,
    show_col_types = FALSE
) %>%
    mutate(
        Name = tools::file_path_sans_ext(basename(filepath)),
        source = "diversity2"
    ) %>%
    select(Name, species, ST, source)

cat("MLST entries — diversity1:", nrow(mlst1), "diversity2:", nrow(mlst2), "\n")

# ── 4. Join QC + MLST ─────────────────────────────────────────────────────────
mag_strain <- bind_rows(
    inner_join(qc1, mlst1, by = c("Name", "source")),
    inner_join(qc2, mlst2, by = c("Name", "source"))
)
cat("QC-passing bins with MLST:", nrow(mag_strain), "\n")
cat("  E. faecium:", sum(mag_strain$species == "efaecium", na.rm = TRUE), "\n")
cat("  E. faecalis:", sum(mag_strain$species == "efaecalis", na.rm = TRUE), "\n")

# ── 5. Parse PatientID and SampleID from bin names ────────────────────────────
# diversity1 format: s_1042AA_39_meta_vamb_multi  → PatientID=1042, SampleID=1042AA
# diversity2 format: 1002_1002D_C_17              → PatientID=1002, SampleID=1002D

mag_strain <- mag_strain %>%
    mutate(
        PatientID = case_when(
            source == "diversity1" ~ str_extract(Name, "(?<=s_)(\\d+)(?=[A-Z])"),
            source == "diversity2" ~ str_extract(Name, "^(\\d+)(?=_)")
        ),
        SampleID = case_when(
            source == "diversity1" ~ str_extract(Name, "(?<=s_)(\\d+[A-Z]+)(?=_)"),
            source == "diversity2" ~ str_extract(Name, "(?<=_)(\\d+[A-Z]+)(?=_)")
        )
    )

cat("PatientIDs parsed:", n_distinct(mag_strain$PatientID), "\n")

write_csv(mag_strain,
          "analyses/molecular_strain_dynamics/mag_strain_table.csv")
cat("Saved mag_strain_table.csv\n")

# ── 6. Per-patient ST inventory (E. faecium only) for dominated patients ──────
efaecium_mags <- mag_strain %>%
    filter(species == "efaecium", !is.na(ST), ST != "-",
           str_detect(ST, "^\\d+$"),   # Only fully resolved numeric STs
           PatientID %in% dominated_patients)

cat("E. faecium MAGs in dominated patients:", nrow(efaecium_mags), "\n")
cat("Dominated patients with ≥1 E. faecium MAG:",
    n_distinct(efaecium_mags$PatientID), "\n")

# Per-patient ST inventory
patient_sts <- efaecium_mags %>%
    group_by(PatientID) %>%
    summarise(
        n_mags        = n(),
        n_samples     = n_distinct(SampleID),
        STs           = paste(sort(unique(ST)), collapse = "|"),
        n_STs         = n_distinct(ST),
        multi_strain  = n_distinct(ST) > 1
    ) %>%
    arrange(desc(n_STs), desc(n_mags))

cat("\nPer-patient ST inventory (dominated patients, E. faecium):\n")
print(patient_sts, n = 30)

cat("\nPatients with multiple E. faecium STs:", sum(patient_sts$multi_strain), "\n")

write_csv(patient_sts,
          "analyses/molecular_strain_dynamics/patient_st_inventory.csv")
cat("Saved patient_st_inventory.csv\n")
