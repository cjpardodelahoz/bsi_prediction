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

# E. faecium MLST loci order (MLST 2002 scheme)
EFM_LOCI <- c("atpA", "ddl", "gdh", "purK", "gyd", "pstS", "adk")

# Parse allele call string like "atpA(9)" → 9, "gdh(~1)" → 1, "gyd(12?)" → 12,
# "pstS(-)" → NA.  Returns NA if input is NA or "-" or lacks parentheses.
parse_allele <- function(x) {
    if (is.na(x) || x == "-") return(NA_integer_)
    m <- regmatches(x, regexpr("\\((~?)(\\d+)\\??", x, perl = TRUE))
    if (length(m) == 0 || m == "") return(NA_integer_)
    as.integer(gsub("[^0-9]", "", m))
}

# Build a NOVEL:atpA.ddl.gdh.purK.gyd.pstS.adk identifier for an E. faecium MAG
# whose ST could not be resolved. Returns NA when >1 locus is missing.
make_novel_st <- function(allele_cols) {
    # allele_cols: named character vector of raw allele strings (length 7)
    nums <- vapply(allele_cols, parse_allele, integer(1))
    n_missing <- sum(is.na(nums))
    if (n_missing > 1) return(NA_character_)
    nums_str <- ifelse(is.na(nums), "?", as.character(nums))
    paste0("NOVEL:", paste(nums_str, collapse = "."))
}

# Read MLST — the CSV has variable-width rows (3 fields when no MLST hit,
# 10 fields when resolved/novel), so read_csv guesses 3 cols from the first row.
# We parse with readLines + strsplit to handle this correctly.
read_mlst <- function(path, src) {
    lines <- readLines(path, warn = FALSE)
    rows  <- lapply(lines, function(l) {
        f <- strsplit(l, ",", fixed = TRUE)[[1]]
        filepath <- f[1]
        species  <- if (length(f) >= 2) f[2] else NA_character_
        st_raw   <- if (length(f) >= 3) f[3] else NA_character_
        # Allele fields 4..10 (7 loci); pad with NA if absent
        alleles  <- f[seq(4, 10, by = 1)]         # NAs beyond length(f)
        # For efaecium novel rows (ST == "-"), build a NOVEL: identifier
        final_st <- if (!is.na(species) && species == "efaecium" &&
                        !is.na(st_raw)  && st_raw  == "-") {
            make_novel_st(alleles)   # returns NA when >1 locus missing
        } else {
            st_raw
        }
        list(filepath = filepath, species = species, ST = final_st)
    })
    tibble(
        filepath = vapply(rows, `[[`, "", "filepath"),
        species  = vapply(rows, `[[`, "", "species"),
        ST       = vapply(rows, `[[`, "", "ST")
    ) %>%
        mutate(
            Name   = tools::file_path_sans_ext(basename(filepath)),
            source = src
        ) %>%
        select(Name, species, ST, source)
}

mlst1 <- read_mlst(
    "analyses/enterococcus_diversity/genomes/mlst/mlst_2002.csv", "diversity1")
mlst2 <- read_mlst(
    "analyses/enterococcus_diversity_II/genomes/mlst/mlst_2002_isabl1.csv", "diversity2")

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

# ── 5b. Reconcile NOVEL: calls against the registered PubMLST profile table ──
# Audit (Jul 2026, see analyses/molecular_strain_dynamics/) found two classes
# of MLST-calling artifact among "NOVEL:" profiles, not genuine new STs:
#   (a) All 7 loci resolved but mlst still returned "-" (likely an inexact
#       BLAST hit at one locus), even though the allele numbers exactly match
#       a single registered ST profile. Fix: reassign that real ST number.
#   (b) Exactly 1 locus unresolved ("?"), and the set of ST profiles
#       consistent with the 6 known loci includes an ST the SAME patient
#       already carries confidently (from another MAG). Fix: treat as that
#       existing ST (a dropout in a lower-completeness assembly), not a
#       second organism.
# Ambiguous/unmatched profiles that don't meet either criterion are left as
# NOVEL: identifiers (unresolved, still counted as distinct).
efm_profiles <- read_tsv(
    "misc_files/molecular_strain_dynamics/efaecium_mlst_profiles.tsv",
    show_col_types = FALSE
) %>%
    select(ST, all_of(EFM_LOCI))

parse_novel_profile <- function(st_str) {
    vals <- str_split(str_remove(st_str, "^NOVEL:"), "\\.")[[1]]
    vals <- suppressWarnings(as.integer(ifelse(vals == "?", NA, vals)))
    setNames(vals, EFM_LOCI)
}

match_profile_candidates <- function(novel_vec) {
    known_loci <- EFM_LOCI[!is.na(novel_vec)]
    cand <- efm_profiles
    for (l in known_loci) cand <- cand[cand[[l]] == novel_vec[[l]], ]
    as.character(cand$ST)
}

# Pass 1 — artifact (a): 0 missing loci, exactly 1 candidate ST in the DB.
# This doesn't depend on what else the patient carries, so it's resolved first.
is_novel <- mag_strain$species == "efaecium" & !is.na(mag_strain$ST) &
    str_starts(mag_strain$ST, "NOVEL:")
resolve_exact <- function(st_str) {
    nvec  <- parse_novel_profile(st_str)
    cands <- match_profile_candidates(nvec)
    if (sum(is.na(nvec)) == 0 && length(cands) == 1) return(cands)
    st_str
}
mag_strain$ST[is_novel] <- map_chr(mag_strain$ST[is_novel], resolve_exact)
cat("NOVEL: calls before reconciliation:", sum(is_novel), "\n")
cat("NOVEL: calls resolved by exact-match (pass 1):",
    sum(is_novel) - sum(str_starts(mag_strain$ST[is_novel], "NOVEL:")), "\n")

# Pass 2 — artifact (b): 1 missing locus, candidate ST(s) overlap with an ST
# the same patient already carries (now including STs resolved in pass 1).
patient_known_sts <- mag_strain %>%
    filter(species == "efaecium", str_detect(ST, "^\\d+$")) %>%
    group_by(PatientID) %>%
    summarise(known_STs = list(unique(ST)), .groups = "drop")

resolve_dropout <- function(pid, st_str) {
    if (!str_starts(st_str, "NOVEL:")) return(st_str)
    nvec      <- parse_novel_profile(st_str)
    if (sum(is.na(nvec)) != 1) return(st_str)
    cands     <- match_profile_candidates(nvec)
    known_idx <- match(pid, patient_known_sts$PatientID)
    known     <- if (is.na(known_idx)) character(0) else patient_known_sts$known_STs[[known_idx]]
    overlap   <- intersect(cands, known)
    if (length(overlap) == 1) return(overlap)
    st_str
}
still_novel <- mag_strain$species == "efaecium" & !is.na(mag_strain$ST) &
    str_starts(mag_strain$ST, "NOVEL:")
mag_strain$ST[still_novel] <- map2_chr(
    mag_strain$PatientID[still_novel], mag_strain$ST[still_novel], resolve_dropout
)
cat("NOVEL: calls remaining after pass 2:",
    sum(str_starts(mag_strain$ST, "NOVEL:"), na.rm = TRUE), "\n")

# Pass 3 — artifact (c): "0 missing loci" NOVEL calls whose single divergent
# locus was flagged uncertain/inexact by mlst itself (raw call like "gyd(94?)"
# or "atpA(~44)"), not a clean confident allele — i.e. an apparent single-locus
# variant (SLV) that's actually just a low-confidence call, not a real allelic
# difference. If masking that one uncertain locus makes the profile overlap
# with an ST the same patient already carries, treat it as that existing ST
# rather than a distinct (even closely related) lineage.
parse_uncertain_locus <- function(path, src) {
    lines <- readLines(path, warn = FALSE)
    fields <- str_split(lines, ",", n = 11)
    tibble(
        Name = tools::file_path_sans_ext(basename(map_chr(fields, 1))),
        source = src,
        n_fields = lengths(fields),
        alleles = map(fields, ~ if (length(.x) >= 10) .x[4:10] else rep(NA_character_, 7))
    ) %>%
        filter(n_fields >= 10) %>%
        mutate(uncertain_loci = map(alleles, ~ EFM_LOCI[grepl("~", .x) | grepl("\\?\\)$", .x)])) %>%
        transmute(Name, source,
                  uncertain_locus = map_chr(uncertain_loci, ~ if (length(.x) == 1) .x else NA_character_))
}
uncertain_calls <- bind_rows(
    parse_uncertain_locus("analyses/enterococcus_diversity/genomes/mlst/mlst_2002.csv", "diversity1"),
    parse_uncertain_locus("analyses/enterococcus_diversity_II/genomes/mlst/mlst_2002_isabl1.csv", "diversity2")
) %>%
    filter(!is.na(uncertain_locus))

patient_known_sts <- mag_strain %>%
    filter(species == "efaecium", str_detect(ST, "^\\d+$")) %>%
    group_by(PatientID) %>%
    summarise(known_STs = list(unique(ST)), .groups = "drop")

resolve_slv <- function(pid, st_str, name, source) {
    if (!str_starts(st_str, "NOVEL:")) return(st_str)
    nvec <- parse_novel_profile(st_str)
    if (sum(is.na(nvec)) != 0) return(st_str)
    idx <- which(uncertain_calls$Name == name & uncertain_calls$source == source)
    if (length(idx) != 1) return(st_str)
    uloc <- uncertain_calls$uncertain_locus[idx]
    nvec[uloc] <- NA
    cands     <- match_profile_candidates(nvec)
    known_idx <- match(pid, patient_known_sts$PatientID)
    known     <- if (is.na(known_idx)) character(0) else patient_known_sts$known_STs[[known_idx]]
    overlap   <- intersect(cands, known)
    if (length(overlap) == 1) return(overlap)
    st_str
}
still_novel2 <- mag_strain$species == "efaecium" & !is.na(mag_strain$ST) &
    str_starts(mag_strain$ST, "NOVEL:")
mag_strain$ST[still_novel2] <- pmap_chr(
    list(mag_strain$PatientID[still_novel2], mag_strain$ST[still_novel2],
         mag_strain$Name[still_novel2], mag_strain$source[still_novel2]),
    resolve_slv
)
cat("NOVEL: calls remaining after reconciliation (all 3 passes):",
    sum(str_starts(mag_strain$ST, "NOVEL:"), na.rm = TRUE), "\n")

write_csv(mag_strain,
          "analyses/molecular_strain_dynamics/mag_strain_table.csv")
cat("Saved mag_strain_table.csv\n")

# ── 6. Per-patient ST inventory (E. faecium only) for dominated patients ──────
efaecium_mags <- mag_strain %>%
    filter(
        species == "efaecium",
        !is.na(ST),
        ST != "-",
        # Accept fully resolved numeric STs and NOVEL:<profile> identifiers
        # (NOVEL identifiers with >1 missing locus are already NA from make_novel_st)
        str_detect(ST, "^\\d+$") | str_starts(ST, "NOVEL:"),
        PatientID %in% dominated_patients
    )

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
