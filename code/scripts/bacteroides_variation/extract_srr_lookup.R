#!/usr/bin/env Rscript
# extract_srr_lookup.R
# Reads reads_used_in_metabiosis_paper_with_shotgun_accessions_by_bioproject.csv,
# pivots BioProject columns to long format, drops Accession16S_Yan2022 and
# Shotgun_PRJNA1464738, and writes three output files:
#   misc_files/bacteroides_variation/sra_accession_lookup.tsv   (SampleID, BioProject, SRR)
#   misc_files/bacteroides_variation/all_srr_to_query.txt        (unique SRRs, one per line)
#   misc_files/bacteroides_variation/paths_for_local_count.tsv   (SampleID, Path)

library(tidyverse)

csv <- read_csv(
  "document/manuscript/ncbi/reads_used_in_metabiosis_paper_with_shotgun_accessions_by_bioproject.csv",
  show_col_types = FALSE
)

# Columns to skip
skip_cols <- c("PatientID", "Path", "Accession16S_Yan2022", "Shotgun_PRJNA1464738")

lookup <- csv %>%
  pivot_longer(
    cols = -all_of(c("PatientID", "SampleID", "Path")),
    names_to  = "BioProject",
    values_to = "SRR"
  ) %>%
  filter(
    !BioProject %in% c("Accession16S_Yan2022", "Shotgun_PRJNA1464738"),
    !is.na(SRR),
    SRR != ""
  ) %>%
  # Strip "Shotgun_" prefix from BioProject column for readability
  mutate(BioProject = str_remove(BioProject, "^Shotgun_")) %>%
  # Some cells contain multiple SRRs joined by ";" (same sample split across
  # multiple SRA runs). Split each into individual rows.
  separate_rows(SRR, sep = ";") %>%
  filter(SRR != "") %>%
  select(SampleID, BioProject, SRR)

# Paths table: one row per unique SampleID (some samples may appear in multiple
# BioProjects — the Path is the same for all of them)
paths <- csv %>%
  select(SampleID, Path) %>%
  semi_join(lookup, by = "SampleID") %>%
  distinct()

cat("Samples with at least one SRR to check:", nrow(paths), "\n")
cat("Total SRR accessions to query:         ", nrow(lookup), "\n")
cat("Unique SRR accessions:                 ", n_distinct(lookup$SRR), "\n")

write_tsv(lookup, "misc_files/bacteroides_variation/sra_accession_lookup.tsv")
write_lines(unique(lookup$SRR), "misc_files/bacteroides_variation/all_srr_to_query.txt")
write_tsv(paths, "misc_files/bacteroides_variation/paths_for_local_count.tsv")

cat("Done.\n")
