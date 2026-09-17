#!/usr/bin/env Rscript
# compare_spots.R
# Joins local read counts with NCBI SRA spot counts and reports mismatches.
#
# Inputs:
#   misc_files/bacteroides_variation/sra_accession_lookup.tsv  (SampleID, BioProject, SRR)
#   misc_files/bacteroides_variation/sra_spot_counts.tsv       (SRR, spots, bases)
#   misc_files/bacteroides_variation/local_spot_counts.tsv     (SampleID, local_spots)
#
# Output:
#   misc_files/bacteroides_variation/spot_check_results.tsv
#   Columns: SampleID, BioProject, SRR, local_spots, sra_spots,
#            delta, pct_diff, status
#
# Submit as minimal SLURM job after Steps 2 and 3 both complete:
#   sbatch --mem=2G -c 1 --time=0:15:00 --partition=cpu \
#     --output=log/bacteroides_variation/compare_spots_%j.out \
#     --error=log/bacteroides_variation/compare_spots_%j.err \
#     --chdir=/data1/xavierj/carlos/bsi_prediction \
#     --wrap="Rscript code/scripts/bacteroides_variation/compare_spots.R"

library(tidyverse)

lookup <- read_tsv(
  "misc_files/bacteroides_variation/sra_accession_lookup.tsv",
  show_col_types = FALSE
)

sra <- read_tsv(
  "misc_files/bacteroides_variation/sra_spot_counts.tsv",
  show_col_types = FALSE
) %>%
  mutate(sra_spots = as.integer(spots)) %>%
  select(SRR, sra_spots)

local <- read_tsv(
  "misc_files/bacteroides_variation/local_spot_counts.tsv",
  show_col_types = FALSE
)

# Warn about any SRRs in lookup that are missing from sra_spot_counts
missing_sra <- anti_join(lookup, sra, by = "SRR")
if (nrow(missing_sra) > 0) {
  cat("WARNING: SRR accessions in lookup but missing from NCBI query output:\n")
  print(missing_sra)
}

# Warn about any samples in lookup that are missing from local counts
missing_local <- anti_join(lookup %>% distinct(SampleID), local, by = "SampleID")
if (nrow(missing_local) > 0) {
  cat("WARNING: SampleIDs in lookup but missing from local count output:\n")
  print(missing_local)
}

# For samples where a BioProject has multiple SRRs (same library split across
# runs), sum SRA spots per (SampleID, BioProject) before comparing to the
# single local FASTQ. Individual SRR rows are preserved in the join below;
# the per-BioProject sum is used for the PASS/MISMATCH verdict.
sra_per_bioproject <- lookup %>%
  left_join(sra, by = "SRR") %>%
  group_by(SampleID, BioProject) %>%
  summarise(
    SRRs      = paste(SRR, collapse = ";"),
    sra_spots = sum(sra_spots, na.rm = FALSE),  # NA if any SRR missing
    .groups   = "drop"
  )

result <- sra_per_bioproject %>%
  left_join(local, by = "SampleID") %>%
  mutate(
    delta    = local_spots - sra_spots,
    pct_diff = round(100 * delta / sra_spots, 4),
    status   = case_when(
      is.na(sra_spots)   ~ "MISSING_SRA",
      is.na(local_spots) ~ "MISSING_LOCAL",
      delta == 0         ~ "PASS",
      TRUE               ~ "MISMATCH"
    )
  ) %>%
  arrange(status != "PASS", desc(abs(delta)))

# Summary
cat("\n--- Spot check summary ---\n")
result %>%
  count(status) %>%
  print()

n_mismatch <- sum(result$status == "MISMATCH", na.rm = TRUE)
if (n_mismatch > 0) {
  cat(sprintf("\n%d MISMATCH(ES) found:\n", n_mismatch))
  result %>%
    filter(status == "MISMATCH") %>%
    select(SampleID, BioProject, SRRs, local_spots, sra_spots, delta, pct_diff) %>%
    print(n = Inf)
} else {
  cat("\nAll samples PASS -- local read counts match SRA spot counts.\n")
}

write_tsv(result, "misc_files/bacteroides_variation/spot_check_results.tsv")
cat("\nWritten to misc_files/bacteroides_variation/spot_check_results.tsv\n")
