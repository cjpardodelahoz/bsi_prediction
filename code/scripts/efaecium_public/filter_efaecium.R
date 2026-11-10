#!/usr/bin/env Rscript
# Filter E. faecium public genomes: human-associated + NCBI CheckM v1 QC pass
# Writes:
#   analyses/efaecium_public/final_genome_metadata.csv
#   analyses/efaecium_public/qc_pass_accessions.txt
#   analyses/efaecium_public/genomes/fastas/{acc}.fna  (symlinks)

suppressPackageStartupMessages(library(tidyverse))

PROJECT <- "/data1/xavierj/carlos/bsi_prediction"
ANA     <- file.path(PROJECT, "analyses/efaecium_public")
META    <- file.path(ANA, "ncbi/assembly_metadata.csv")
FASTA_BASE <- file.path(ANA, "ncbi/ncbi_dataset/data")
FLAT_DIR   <- file.path(ANA, "genomes/fastas")

dir.create(FLAT_DIR, recursive = TRUE, showWarnings = FALSE)

meta <- read_csv(META, show_col_types = FALSE)
cat("Total genomes:", nrow(meta), "\n")

# ── Step 3: exclude non-human hosts and MAGs ─────────────────────────────────
# NOTE: NCBI assembly metadata does not carry BioSample isolation_source.
# host_taxid is populated for only ~55 genomes; the rest are NA.
# RefSeq E. faecium is predominantly clinical/human-associated, so we
# exclude only explicitly non-human isolates (e.g. bovine taxid 9913).
human_meta <- meta |>
  filter(
    assembly_level != "Metagenome-Assembled Genome" | is.na(assembly_level),
    is.na(host_taxid) | host_taxid == 9606
  )
cat("After host filter (excl. non-human):", nrow(human_meta), "\n")

write_csv(human_meta, file.path(ANA, "human_genome_metadata.csv"))

# ── Step 4: QC filter (NCBI CheckM v1 fields) ────────────────────────────────
final_meta <- human_meta |>
  filter(
    !is.na(checkm_completeness),
    checkm_completeness >= 90,
    checkm_contamination <= 5
  )
cat("After QC filter:", nrow(final_meta), "genomes\n")

write_csv(final_meta, file.path(ANA, "final_genome_metadata.csv"))
writeLines(final_meta$accession, file.path(ANA, "qc_pass_accessions.txt"))

# ── Build flat symlink structure for downstream scripts ───────────────────────
n_linked <- 0L
for (acc in final_meta$accession) {
  acc_dir  <- file.path(FASTA_BASE, acc)
  fna_files <- list.files(acc_dir, pattern = "\\.fna$", full.names = TRUE)
  if (length(fna_files) == 0) {
    warning("No .fna found for ", acc)
    next
  }
  dest <- file.path(FLAT_DIR, paste0(acc, ".fna"))
  if (!file.exists(dest)) {
    file.symlink(fna_files[[1]], dest)
  }
  n_linked <- n_linked + 1L
}
cat("Symlinks created in", FLAT_DIR, ":", n_linked, "\n")
cat("Done.\n")
