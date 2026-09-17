library(tidyverse)

# --- Paths ---
SRC_CSV  <- "document/manuscript/ncbi/reads_used_in_metabiosis_paper_with_shotgun_accessions_by_bioproject.csv"
SPOT_TSV <- "misc_files/bacteroides_variation/spot_check_results.tsv"
OUT_CSV  <- "document/manuscript/ncbi/reads_used_in_metabiosis_paper_with_shotgun_accessions_by_bioproject_CP.csv"

# --- Load data ---
src  <- read_csv(SRC_CSV,  show_col_types = FALSE)
spot <- read_tsv(SPOT_TSV, show_col_types = FALSE)

# BioProject columns included in the spot check (excludes PRJNA1464738 and Accession16S_Yan2022)
SPOT_BPS <- c("PRJNA394877","PRJNA491657","PRJNA545312","PRJNA810891","PRJNA878528","PRJNA885489","PRJNA972747")

# pct_diff < -30 in PRJNA394877 = R1+R2 concatenated at SRA upload (content-identical, format difference)
CONCAT_THRESHOLD <- -30

# --- Build per-sample best-accession table ---
# Pivot all shotgun columns (including PRJNA1464738) to long form
bp_cols <- c("Shotgun_PRJNA1464738",
             paste0("Shotgun_", SPOT_BPS))

long <- src %>%
  select(SampleID, all_of(bp_cols)) %>%
  pivot_longer(cols = all_of(bp_cols),
               names_to  = "col",
               values_to = "raw_accession") %>%
  filter(!is.na(raw_accession), raw_accession != "") %>%
  mutate(BioProject = str_remove(col, "^Shotgun_"))

# Count shotgun accessions per sample
n_acc <- long %>% count(SampleID, name = "n_bp")

# Spot check rows indexed by (SampleID, BioProject)
spot_idx <- spot %>%
  select(SampleID, BioProject, pct_diff, delta, status)

# Join accession options with spot check results
#   PRJNA1464738 is not in spot_idx — treat as PASS (delta=0, pct_diff=0)
options <- long %>%
  left_join(spot_idx, by = c("SampleID", "BioProject")) %>%
  mutate(
    # PRJNA1464738 was uploaded directly from Isabl — identical by construction
    status   = if_else(BioProject == "PRJNA1464738" & is.na(status), "PASS", status),
    delta    = if_else(BioProject == "PRJNA1464738" & is.na(delta),  0,     delta),
    pct_diff = if_else(BioProject == "PRJNA1464738" & is.na(pct_diff), 0,  pct_diff)
  ) %>%
  # Mark R1+R2 concatenation cases: PRJNA394877 with pct_diff < -30
  mutate(
    is_concat = BioProject == "PRJNA394877" & !is.na(pct_diff) & pct_diff < CONCAT_THRESHOLD
  )

# Picking rule:
#   1. Single accession → use it
#   2. Multiple accessions:
#      a. Any PASS? Use the PASS (prefer PRJNA1464738 > PRJNA878528 as tiebreaker)
#      b. No PASS: use lowest |delta| (prefer PRJNA1464738 if tied at 0)
best <- options %>%
  left_join(n_acc, by = "SampleID") %>%
  group_by(SampleID) %>%
  arrange(
    # PASS first, then lowest |delta|, then prefer PRJNA1464738
    desc(status == "PASS"),
    abs(delta),
    desc(BioProject == "PRJNA1464738")
  ) %>%
  slice(1) %>%
  ungroup()

# --- Build output columns ---
# Accession for metabiosis = raw_accession cell value from source CSV
# Percent difference:
#   - PRJNA1464738 → 0
#   - concat PRJNA394877 → 0
#   - otherwise → pct_diff from spot check (NA → note; shouldn't happen)
result <- best %>%
  mutate(
    `Accession for metabiosis` = raw_accession,
    `Percent difference` = case_when(
      BioProject == "PRJNA1464738" ~ 0,
      is_concat ~ 0,
      TRUE ~ pct_diff
    )
  ) %>%
  select(SampleID, `Accession for metabiosis`, `Percent difference`)

# Quick sanity checks
cat("Samples in source CSV:     ", nrow(src), "\n")
cat("Samples with best accession:", nrow(result), "\n")
cat("Samples with no accession:  ",
    nrow(src) - n_distinct(result$SampleID), "\n")

cat("\nAccession for metabiosis — BioProject breakdown:\n")
best %>% count(BioProject) %>% arrange(desc(n)) %>% print()

cat("\nPercent difference = 0 (exact match or PRJNA1464738 or concat):",
    sum(result[["Percent difference"]] == 0, na.rm=TRUE), "\n")
cat("Percent difference NA (no spot check result):",
    sum(is.na(result[["Percent difference"]])), "\n")
cat("Percent difference != 0:",
    sum(result[["Percent difference"]] != 0, na.rm=TRUE), "\n")

# --- Join back to source and write ---
out <- src %>%
  left_join(result, by = "SampleID")

write_csv(out, OUT_CSV)
cat("\nWrote", nrow(out), "rows to", OUT_CSV, "\n")
