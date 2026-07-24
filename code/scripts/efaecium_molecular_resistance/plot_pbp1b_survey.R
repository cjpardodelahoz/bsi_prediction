#!/usr/bin/env Rscript
# plot_pbp1b_survey.R
#
# Bar chart: counts of genomes/MAGs by pbp1B lineage-allele classification
# (fast_type / slow_type / intermediate / insufficient_coverage), grouped by
# the genome's own MLST ST call.
#
# Usage:
#   Rscript plot_pbp1b_survey.R <genotype_tsv> <metadata_csv> <id_col> <st_col> <out_png> [min_st_n]
#
# min_st_n (optional, default 3): STs with fewer than this many genomes are
# collapsed into "other ST" to keep the plot legible. Use a higher value
# (e.g. 10) for collections with many distinct STs.
#
# Examples:
#   Rscript plot_pbp1b_survey.R \
#     analyses/efaecium_molecular_resistance/mag_survey/mag_pbp1b_genotypes.tsv \
#     analyses/molecular_strain_dynamics/mag_strain_table.csv \
#     Name ST \
#     document/plots/pbp1b_mag_survey.png
#
#   Rscript plot_pbp1b_survey.R \
#     analyses/efaecium_molecular_resistance/public_survey/public_pbp1b_genotypes.tsv \
#     analyses/efaecium_public/final_genome_metadata.csv \
#     accession st \
#     document/plots/pbp1b_public_survey.png \
#     10

suppressMessages(library(tidyverse))

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(5, 6)) {
    stop("Usage: plot_pbp1b_survey.R <genotype_tsv> <metadata_csv> <id_col> <st_col> <out_png> [min_st_n]")
}
genotype_tsv <- args[1]
metadata_csv <- args[2]
id_col       <- args[3]
st_col       <- args[4]
out_png      <- args[5]
min_st_n     <- if (length(args) == 6) as.integer(args[6]) else 3

genotypes <- read_tsv(genotype_tsv, show_col_types = FALSE) %>%
    mutate(classification = factor(
        classification,
        levels = c("fast_type", "slow_type", "intermediate", "insufficient_coverage")
    ))

metadata <- read_csv(metadata_csv, show_col_types = FALSE) %>%
    rename(genome_id = !!id_col, ST = !!st_col) %>%
    select(genome_id, ST) %>%
    mutate(genome_id = as.character(genome_id))

merged <- genotypes %>%
    mutate(genome_id = as.character(genome_id)) %>%
    left_join(metadata, by = "genome_id") %>%
    mutate(ST = replace_na(as.character(ST), "unresolved/NA"))

cat("Total genomes/MAGs classified:", nrow(merged), "\n")
print(count(merged, classification))

# Collapse rare STs (< min_st_n genomes) into "other ST" so the plot stays legible
st_counts <- count(merged, ST, sort = TRUE)
top_sts <- st_counts %>% filter(n >= min_st_n) %>% pull(ST)

merged <- merged %>%
    mutate(ST_group = if_else(ST %in% top_sts, ST, "other ST"))

summary_tbl <- merged %>%
    count(ST_group, classification)

custom_theme <- theme_minimal(base_size = 12) +
    theme(
        panel.grid.minor = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1)
    )

p <- ggplot(summary_tbl, aes(x = ST_group, y = n, fill = classification)) +
    geom_col(position = "stack") +
    scale_fill_manual(
        # fast/slow colors match the strain dynamics figures (Wong 2011
        # colorblind-safe palette: warm vermillion = fast, cool blue = slow)
        values = c(
            "fast_type"              = "#D55E00",
            "slow_type"              = "#0072B2",
            "intermediate"           = "#D4AC0D",
            "insufficient_coverage"  = "grey70"
        ),
        na.value = "grey70"
    ) +
    labs(
        title = "pbp1B lineage-allele classification by MLST ST",
        x = "MLST ST", y = "Number of genomes/MAGs", fill = "pbp1B allele type"
    ) +
    custom_theme

ggsave(out_png, p, width = 9, height = 6, dpi = 300)
cat("Saved plot to", out_png, "\n")
