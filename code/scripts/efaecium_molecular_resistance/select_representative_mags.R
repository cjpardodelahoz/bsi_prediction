#!/usr/bin/env Rscript
# select_representative_mags.R
#
# Phase II of efaecium_molecular_resistance.qmd — select one representative
# E. faecium MAG per (PatientID, ST) combination, to reduce the ~1,110
# QC-passing MAG collection down to a manageable, non-redundant set before
# running Prodigal + HMM-based pbp1B genotyping.
#
# Rationale: many MAGs are repeated observations of the same strain across
# multiple samples/timepoints from the same patient (e.g. 12 MAGs of ST412
# from one patient's serial stool samples). Genotyping every one of those is
# redundant for the lineage-allele survey; we keep only the single
# highest-quality MAG per patient x ST.
#
# Quality ranking (best first): Completeness (desc) -> Contamination (asc) ->
# Contig_N50 (desc, as a contiguity tie-break).
#
# Inputs:
#   analyses/molecular_strain_dynamics/mag_strain_table.csv
#   analyses/enterococcus_diversity/genomes/checkm2/quality_report.tsv
#   analyses/enterococcus_diversity_II/genomes/checkm2/isabl1/quality_report.tsv
#
# Output:
#   analyses/efaecium_molecular_resistance/mag_survey/representative_mags.csv
#   (Name, source, PatientID, SampleID, ST, Completeness, Contamination,
#    Contig_N50, Total_Contigs, Max_Contig_Length, fasta_path)
#
# Usage:
#   Rscript code/scripts/efaecium_molecular_resistance/select_representative_mags.R

suppressMessages(library(tidyverse))

OUT_DIR <- "analyses/efaecium_molecular_resistance/mag_survey"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# Fasta directory roots, matching tblastn_pbp1b_mags.sh's source_dirs mapping,
# relative to the HPC project root (used to build fasta_path for Prodigal).
FASTA_ROOT <- list(
    diversity1 = "analyses/enterococcus_diversity/genomes/mags",
    diversity2 = "analyses/enterococcus_diversity_II/genomes/mags/isabl1"
)

mag_strain <- read_csv(
    "analyses/molecular_strain_dynamics/mag_strain_table.csv",
    show_col_types = FALSE
)

# ── Contiguity metrics from CheckM2 (Contig_N50, Total_Contigs, Max_Contig_Length) ──
qc1 <- read_tsv(
    "analyses/enterococcus_diversity/genomes/checkm2/quality_report.tsv",
    show_col_types = FALSE
) %>%
    select(Name, Contig_N50, Total_Contigs, Max_Contig_Length) %>%
    mutate(source = "diversity1")

qc2 <- read_tsv(
    "analyses/enterococcus_diversity_II/genomes/checkm2/isabl1/quality_report.tsv",
    show_col_types = FALSE
) %>%
    select(Name, Contig_N50, Total_Contigs, Max_Contig_Length) %>%
    mutate(source = "diversity2")

contiguity <- bind_rows(qc1, qc2)

mag_strain <- mag_strain %>%
    left_join(contiguity, by = c("Name", "source"))

cat("Total QC-passing MAGs:", nrow(mag_strain), "\n")

# ── Restrict to E. faecium MAGs with a resolved ST (numeric or NOVEL:...) ────
efm_typed <- mag_strain %>%
    filter(species == "efaecium",
           !is.na(ST), ST != "-",
           str_detect(ST, "^\\d+$") | str_starts(ST, "NOVEL:"),
           !is.na(PatientID))

n_untyped <- sum(mag_strain$species == "efaecium") - nrow(efm_typed)
cat("E. faecium MAGs with a resolved ST:", nrow(efm_typed),
    "(excluded", n_untyped, "unresolved/untyped E. faecium MAGs)\n")

# ── Rank within each PatientID x ST group and keep the top MAG ───────────────
representative <- efm_typed %>%
    group_by(PatientID, ST) %>%
    arrange(desc(Completeness), Contamination, desc(Contig_N50), .by_group = TRUE) %>%
    slice(1) %>%
    ungroup() %>%
    mutate(
        fasta_path = file.path(unlist(FASTA_ROOT[source]), paste0(Name, ".fna"))
    ) %>%
    select(Name, source, PatientID, SampleID, ST, Completeness, Contamination,
           Contig_N50, Total_Contigs, Max_Contig_Length, fasta_path)

cat("Patient x ST groups:", n_distinct(paste(efm_typed$PatientID, efm_typed$ST)), "\n")
cat("Representative MAGs selected:", nrow(representative), "\n")

write_csv(representative, file.path(OUT_DIR, "representative_mags.csv"))
cat("Saved", file.path(OUT_DIR, "representative_mags.csv"), "\n")
